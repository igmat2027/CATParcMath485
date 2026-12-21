"""Read-only Section 5.1 reanalysis. Run from the repository root."""
from time import perf_counter
start = perf_counter()
import hashlib
import json
import platform
import sqlite3
import subprocess
from contextlib import closing
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata
import sklearn
from sklearn.metrics import roc_curve, roc_auc_score

OUT = Path(__file__).resolve().parent
AUDIT, TAB = OUT/"audit", OUT/"tables"
FOLDS = {"PF01037":"Mixed","PF01430":"Mixed","PF13560":"Alpha","PF00502":"Alpha",
         "PF02115":"Beta","PF02823":"Beta"}
BINS = ["Local","Short","Medium","Long"]
METHODS = ["CATParc","L2","SUP","MI","PSICOV","ESM2_oracle","ESM2_first"]
VIEWS = ["Common","Available"]
saved = Path("outputs/final/tables")
sources = {}
errors = []
recovery = []
maps = []
rocs = []


def check(condition, msg):
    if not condition:
        raise ValueError(msg)


def digest(path):
    with open(path,"rb") as stream:
        result = hashlib.file_digest(stream,"sha256").hexdigest()
    sources[str(path)] = result
    return result


def bin_id(d):
    d = np.asarray(d)
    masks = np.array([(d>=1)&(d<=5),(d>=6)&(d<=11),(d>=12)&(d<=23),d>=24])
    check((masks.sum(axis=0)==1).all(),"Non-exhaustive or overlapping bins")
    idx = np.searchsorted([5,11,23],d,side="left")
    check(np.array_equal(idx,masks.argmax(axis=0)),"Boundary mismatch")
    return np.asarray(BINS)[idx]


def area(y,score,plot=None):
    p = int(y.sum())
    q = len(y)-p
    if not p or not q:
        return np.nan
    rank_auc = (rankdata(score,method="average")[y].sum()-p*(p+1)/2)/(p*q)
    x,t,_ = roc_curve(y,score)
    auc = roc_auc_score(y,score)
    err = max(abs(auc-rank_auc),abs(auc-np.trapezoid(t,x)))
    check(err<1e-12,"ROC and rank-sum disagreement")
    errors.append(err)
    if plot:
        rocs.append(pd.DataFrame(dict(family=plot[0],method=plot[1],fpr=x,tpr=t)))
    return auc


def load(f,reference,esm):
    base = Path("outputs/contact")/f/"full"
    cache = Path("outputs/extended/full/contact")/f
    export = Path("outputs/extended/interim/contact")/f
    seq = Path(f"data/{f}.txt")
    dist = Path(f"data/distance_{f}.csv")
    for lane in ["cpu","gpu"]:
        manifest = cache/lane/"manifest.json"
        digest(manifest)
        hashes = json.loads(manifest.read_text())["sha256"]
        for path in [seq,dist]:
            check(digest(path)==hashes[str(path)],"Input changed "+str(path))
    for path in [base/"positions.csv",base/"pairs.csv",export/"pairs.csv",cache/"mi.npz",cache/"psicov.npz"]:
        digest(path)
    pos = pd.read_csv(base/"positions.csv")
    cols = pos.packaged_i.to_numpy()
    n = len(cols)
    check((np.diff(cols)>0).all() and np.array_equal(pos.i,np.arange(1,n+1)),f+" mapping")
    d = pd.read_csv(dist,header=None,names=["i","j","distance"])
    d[["i","j"]] += 1
    i,j = d.i.to_numpy()-1,d.j.to_numpy()-1
    check(len(d)==n*(n-1)//2 and ((i>=0)&(j>i)&(j<n)).all() and
          not d.duplicated(["i","j"]).any() and d.distance.ge(0).all() and np.isfinite(d.distance).all(),f+" triangle")
    d["contact"] = d.distance<=4.5
    p = pd.read_csv(export/"pairs.csv",converters={"score_"+m:float for m in METHODS[:5]})
    r = pd.read_csv(base/"pairs.csv").set_index(["i","j"])
    check(len(r)==len(p)==len(d) and r.index.is_unique and
          np.array_equal(p[["i","j"]],d[["i","j"]]),f+" cache order")
    r = r.loc[pd.MultiIndex.from_frame(d[["i","j"]])].reset_index()
    for a in [p,r]:
        check(np.array_equal(a.contact,d.contact) and np.array_equal(a.distance,d.distance),f+" labels")
    for m in METHODS[:5]:
        if m in METHODS[:3]:
            score = r["score_"+m].to_numpy()
            formula = r.T_SUP if m=="SUP" else (r["T_"+m]-r.df)/np.sqrt(2*r.df)
            np.testing.assert_allclose(score,formula,rtol=1e-10,atol=1e-10)
        else:
            with np.load(cache/(m.lower()+".npz")) as data:
                score = data["scores"]
        np.testing.assert_allclose(score,p["score_"+m],rtol=1e-13,atol=1e-14)
        check(np.isfinite(score).all(),m)
        d[m] = p["score_"+m]
    lines = seq.read_text().splitlines()
    eligible = [k for k,s in enumerate(lines,1) if s.count("-")/n<=.01]
    with closing(sqlite3.connect(f"file:{cache}/esm.sqlite?mode=ro",uri=True)) as db:
        full = pd.read_sql("SELECT row_id,auc FROM results ORDER BY row_id",db)
        check(eligible==full.row_id.tolist() and len(full)==esm.at[f,"eligible"],f+" eligible rows")
        for m,key in zip(METHODS[-2:],["oracle","first"]):
            row = int(esm.at[f,key+"_row"])
            confirmed = int(full.loc[full.auc.idxmax(),"row_id"]) if key=="oracle" else eligible[0]
            check(row==confirmed,f+" ESM selection")
            blob, = db.execute("SELECT scores FROM results WHERE row_id=?",(row,)).fetchone()
            scores = np.frombuffer(blob,dtype="<f4")
            sources[f"{cache}/esm.sqlite#row={row}"] = hashlib.sha256(blob).hexdigest()
            keep = np.array(list(lines[row-1]))!="-"
            check(np.array_equal(scores,p["score_"+m].to_numpy(np.float32),equal_nan=True) and
                  np.array_equal(np.isfinite(scores),keep[i]&keep[j]),f+" ESM score alignment")
            d[m] = scores.astype(float)
    d["family"],d["fold"] = f,FOLDS[f]
    d["packaged_i"],d["packaged_j"] = cols[i],cols[j]
    d["separation"] = np.abs(cols[j]-cols[i])
    d["category"] = bin_id(d.separation)
    d["compressed"] = bin_id(j-i)
    d["common"] = np.isfinite(d[METHODS]).all(axis=1)
    check(d.common.sum()==esm.at[f,"shared_pairs"] and d.loc[d.common,"contact"].sum()==esm.at[f,"shared_contacts"],f+" common")
    maps.append(dict(family=f,positions=n,omitted=" ".join(str(x) for x in sorted(set(range(1,max(cols)+1))-set(cols))) or "None",
                     moved=(d.category!=d.compressed).sum(),moved_contacts=((d.category!=d.compressed)&d.contact).sum(),
                     oracle_row=esm.at[f,"oracle_row"],first_row=esm.at[f,"first_row"]))
    for m in METHODS:
        ok = d[m].notna()
        ref = reference.loc[f,m] if m!="ESM2_first" else None
        expected = ref.auc if ref is not None else esm.at[f,"first"]
        count = ref.pairs if ref is not None else esm.at[f,"first_pairs"]
        auc = area(d.contact[ok].to_numpy(),d[m][ok].to_numpy())
        check(ok.sum()==count and abs(auc-expected)<1e-12,f+" "+m+" original AUC/count")
        if ref is not None:
            check(d.contact[ok].sum()==ref.positives,f+" positives")
        recovery.append(dict(family=f,method=m,pairs=int(ok.sum()),contacts=int(d.contact[ok].sum()),
                             auc=auc,original=expected,error=abs(auc-expected)))
    return d


def evaluate(d,category,view,family,fold,draw=False):
    if view=="Common":
        d = d[d.common]
    cat = d.CATParc.to_numpy()
    y = d.contact.to_numpy()
    baseline = area(y,cat)
    results = []
    for m in METHODS:
        full = d[m].to_numpy()
        ok = np.isfinite(full)
        target = y[ok]
        n = len(target)
        p = int(target.sum())
        stat = area(target,full[ok],(family,m) if draw else None)
        same = baseline if ok.all() else area(target,cat[ok])
        flag = "undefined" if min(p,n-p)==0 else ("sparse" if min(p,n-p)<10 else "ok")
        results.append(dict(view=view,family=family,fold=fold,category=category,method=m,
                            pairs=n,contacts=p,noncontacts=n-p,auc=stat,cat_same=same,
                            delta=same-stat,flag=flag))
    return results


def family_rows(d,coord):
    rows = []
    for f,fold in FOLDS.items():
        z = d[d.family==f]
        for b in BINS:
            for v in VIEWS:
                rows.extend(evaluate(z[z[coord]==b],b,v,f,fold,
                            draw=coord=="category" and v=="Common" and b=="Long"))
    return pd.DataFrame(rows)


def summarize(detail,d):
    means = []
    for label,fold in [("Macro","All"),("Pooled","All"),("Fold","Alpha"),("Fold","Beta"),("Fold","Mixed"),
                       ("Excluding sparse","All")]:
        for v in VIEWS:
            for b in BINS:
                g = detail[(detail.view==v)&(detail.category==b)]
                if fold!="All":
                    g = g[g.fold==fold]
                if label=="Excluding sparse":
                    g = g[~g.family.isin(g[g.flag!="ok"].family)]
                pooled = evaluate(d[d.category==b],b,v,"All","All") if label=="Pooled" else None
                for k,m in enumerate(METHODS):
                    a = g[g.method==m]
                    valid = a[a.auc.notna()]
                    row = dict(aggregation=label,fold=fold,view=v,category=b,method=m,
                               families=len(valid),sparse=int((a.flag=="sparse").sum()))
                    for col in ["pairs","contacts","noncontacts"]:
                        row[col] = int(a[col].sum())
                    for col in ["auc","cat_same","delta"]:
                        row[col] = pooled[k][col] if pooled else valid[col].mean()
                    means.append(row)
    return pd.DataFrame(means)


def decompose(d,detail):
    # An all-pair AUC compares every contact against every noncontact,
    # including comparisons that span two different separation bins.
    rows = []
    for f in FOLDS:
        a = d[(d.family==f)&d.common]
        y = a.contact.to_numpy()
        b = a.category.to_numpy()
        total = int(y.sum())*int((~y).sum())
        for m in METHODS:
            x = a[m].to_numpy()
            overall = area(y,x)
            same = across = n_same = n_across = 0
            for left in BINS:
                pos = x[y&(b==left)]
                for right in BINS:
                    neg = np.sort(x[~y&(b==right)])
                    weight = len(pos)*len(neg)
                    wins = .5*sum(np.searchsorted(neg,pos,side=s).sum() for s in ("left","right"))
                    if left==right:
                        same += wins
                        n_same += weight
                    else:
                        across += wins
                        n_across += weight
            g = detail[(detail.family==f)&(detail.method==m)&(detail.view=="Common")]
            check(n_same+n_across==total and abs((same+across)/total-overall)<1e-12 and
                  abs(same/n_same-(g.auc*g.contacts*g.noncontacts).sum()/n_same)<1e-12,"AUC decomposition")
            rows.append(dict(family=f,method=m,overall=overall,within=same/n_same,between=across/n_across,
                             between_weight=n_across/total,within_comparisons=n_same,between_comparisons=n_across))
    return pd.DataFrame(rows)


def main():
    from publication import publish
    for folder in [AUDIT,TAB,OUT/"figures"]:
        folder.mkdir(exist_ok=True)
    subprocess.run(["sha256sum","--quiet","-c","SHA256SUMS"],cwd=saved.parent,check=True)
    for p in [saved/"section51_metrics.csv",saved/"esm2_extension.csv",Path("data/SixProteinFamilies.rda")]:
        digest(p)
    mapping = subprocess.check_output(["Rscript",OUT/"mapping.R",*FOLDS],text=True)
    (AUDIT/"mapping.txt").write_text(mapping)
    ref = pd.read_csv(saved/"section51_metrics.csv").set_index(["family","method"])
    esm = pd.read_csv(saved/"esm2_extension.csv").set_index("family")
    d = pd.concat([load(f,ref,esm) for f in FOLDS],ignore_index=True)
    check(len(d)==65620 and d.contact.sum()==3479,"Section 5.1 totals")
    detail = family_rows(d,"category")
    sensitivity = family_rows(d,"compressed")
    audit = pd.DataFrame(recovery)
    for frame in (detail,sensitivity):
        check(len(frame)==336 and not frame.duplicated(["family","method","category","view"]).any(),"Grid")
        for row in audit.itertuples():
            z = frame[(frame.family==row.family)&(frame.method==row.method)]
            for v in VIEWS:
                g = z[z.view==v]
                subset = d[d.family==row.family]
                valid = subset.common if v=="Common" else subset[row.method].notna()
                check(g.pairs.sum()==valid.sum() and g.contacts.sum()==subset.contact[valid].sum() and
                      g.noncontacts.sum()==(~subset.contact[valid]).sum(),row.family+" partition")
        check(frame[frame.view=="Common"].groupby(["family","category"]).pairs.nunique().eq(1).all(),"Common support")
    summary = summarize(detail,d)
    d.drop(columns=METHODS).to_csv(AUDIT/"pairs.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    pd.concat(rocs).to_csv(AUDIT/"roc_points.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    audit.to_csv(AUDIT/"recovery.csv",index=False)
    (AUDIT/"inputs.json").write_text(json.dumps(sources,indent=2,sort_keys=True)+"\n")
    publish(OUT,detail,summary,sensitivity,pd.DataFrame(maps),pd.concat(rocs),METHODS,BINS,FOLDS,
            decompose(d,detail))
    import matplotlib
    log = dict(estimate_seconds="under 120",elapsed_seconds=round(perf_counter()-start,3),
        python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__,
        sklearn=sklearn.__version__,scipy=scipy.__version__,R=subprocess.check_output(["Rscript","--version"],text=True).strip(),
        views=VIEWS,boundary_tests=bin_id([1,5,6,11,12,23,24]).tolist(),
        families=len(FOLDS),pairs=len(d),contacts=int(d.contact.sum()),common_pairs=int(d.common.sum()),
        common_contacts=int(d.contact[d.common].sum()),recovered=len(audit),max_original_auc_error=audit.error.max(),
        auc_checks=len(errors),max_auc_disagreement=max(errors),status="PASS")
    (AUDIT/"run.json").write_text(json.dumps(log,indent=2)+"\n")
    print(json.dumps(log,indent=2))


if __name__=="__main__":
    main()
