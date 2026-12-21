"""Section 4 and 5.1 runners. Run from the repository root."""
import argparse
import hashlib
import json
import importlib.metadata
from pathlib import Path
import re
import shutil
import sqlite3
import subprocess
from time import perf_counter, sleep

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import auc, roc_auc_score, roc_curve

CFG = json.loads(Path("configs/extended.json").read_text())
PAPER = pd.read_csv("configs/table1.csv", index_col=0)
BASE = ["CATParc", "L2", "SUP"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def file_hash(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda:stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def manifest(out, files):
    out.mkdir(parents=True, exist_ok=True)
    hashes = {str(p): file_hash(p) for p in files}
    packages = {name:importlib.metadata.version(name) for name in
                ("numpy","pandas","scikit-learn","torch","fair-esm","scipy","matplotlib")}
    r_versions = subprocess.check_output(["Rscript","-e",
        'cat(R.version.string,sapply(c("CATParc","coop","MSGLasso","pracma"),function(p)as.character(packageVersion(p))))'],
        text=True)
    content = json.dumps(dict(config=CFG, sha256=hashes, packages=packages,
                              R_CATParc_coop_MSGLasso_pracma=r_versions),sort_keys=True,indent=2)
    path = out / "manifest.json"
    if path.exists():
        require(path.read_text() == content, f"Inputs changed, use a new --root for {out}")
    else:
        path.write_text(content)


def save_npz(path, **data):
    tmp = path.with_suffix(".tmp")
    with tmp.open("wb") as stream:
        np.savez(stream, **data)
    tmp.replace(path)


def psicov(msa, pairs, path):
    # v2.4 omits exactly zero off-diagonal block scores in raw, unfiltered mode.
    if not path.exists():
        start = perf_counter()
        output = subprocess.check_output(["psicov", *CFG["psicov"], msa], text=True)
        seconds = perf_counter() - start
        scores = {}
        for line in output.splitlines():
            i, j, _, _, value = line.split()
            key = int(i), int(j)
            require(key not in scores and np.isfinite(float(value)) and float(value) >= 0,
                    "Invalid raw PSICOV score")
            scores[key] = float(value)
        keys = list(zip(pairs.i, pairs.j))
        require(scores and len(set(keys))==len(keys) and scores.keys() <= set(keys), "Empty or misindexed PSICOV output")
        save_npz(path, scores=[scores.get(k, 0.) for k in keys], seconds=seconds)
    with np.load(path) as saved:
        return saved["scores"], saved["seconds"].item()


def plot(out, curves, title):
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.plot([0, 1], [0, 1], ":", color="grey")
    for name, g in curves.groupby("method", sort=False):
        ax.plot(g.fpr, g.tpr, label=f"{name}  {auc(g.fpr,g.tpr):.3f}")
    ax.set(title=title, xlabel="False positive rate", ylabel="True positive rate")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "roc.pdf")
    plt.close(fig)
    curves.to_csv(out / "roc.csv", index=False)


def median_roc(labels, scores, extra=()):
    # One threshold per distinct score across ALL replicates. Include ties together.
    thresholds = np.r_[np.inf, np.unique(np.r_[scores.ravel(), extra])[::-1]]
    def rate(mask):
        values = scores[:, mask]
        counts = [np.searchsorted(np.sort(-v), -thresholds, side="right") for v in values]
        return np.median(counts, axis=0) / mask.sum()
    return pd.DataFrame(dict(min_score=thresholds, fpr=rate(~labels), tpr=rate(labels)))


def simulate(args, out, files):
    family, case = args.family, args.case
    legacy = case in ("pilot", "larger")
    if legacy:
        require(family == "PF00502", "Historical runs are PF00502 only")
        files.extend(Path("outputs/simulation", case).glob("*.rds"))
    manifest(out, files + ["configs/windows.csv", "scripts/extended_sim.R",
                           "experiments/simulation.R", "data/SixProteinFamilies.rda"])
    planned = 1 if args.mode=="smoke" else (12 if case=="pilot" else CFG["replications"])
    if (out/"summary.csv").exists() and (out/"roc.pdf").exists():
        summary = pd.read_csv(out/"summary.csv")
        if (set(summary.method)==set(BASE+["PSICOV"]) and (summary.status=="COMPLETE").all()
                and (summary.replications==planned).all()
                and all((out/f"rep_{r:04}.{ext}").exists() for r in range(1,planned+1)
                        for ext in ("ready","csv","npz"))):
            print(f"REUSED {family} {case} ({planned} matched replicates)")
            return
    cmd = ["Rscript","scripts/extended_sim.R",family,case,out,args.mode,
           str(CFG["seed"]),str(CFG["replications"])]
    failures = []
    with subprocess.Popen(cmd) as worker:
        for r in range(1, planned+1):
            prefix = out/f"rep_{r:04}"
            while not prefix.with_suffix(".ready").exists() and worker.poll() is None:
                sleep(1)
            if not prefix.with_suffix(".ready").exists():
                break
            try:
                if not prefix.with_suffix(".npz").exists():
                    pairs = pd.read_csv(prefix.with_suffix(".csv"),usecols=["i","j"])
                    psicov(prefix.with_suffix(".txt"),pairs,prefix.with_suffix(".npz"))
                print(f"Matched replicate {r}/{planned}",flush=True)
            except Exception as error:
                print(f"FAILED PSICOV replicate {r}: {error}",flush=True)
                failures.append(r)
        rc = worker.wait()
    count = simulation_report(out,out,planned,f"{family} {case} ({args.mode})",True)
    require(rc==0 and not failures and count==planned,
            f"R exit {rc}, PSICOV failures {failures}, matched {count}/{planned}")


def simulation_report(source, out, planned, title, export=False):
    """Read immutable completed checkpoints only. Never fit from the reporter."""
    out.mkdir(parents=True,exist_ok=True)
    paths = [path.with_suffix(".csv") for path in sorted(source.glob("rep_*.ready"))
             if path.with_suffix(".npz").exists()]
    if not paths:
        return 0
    methods = BASE + ["PSICOV"]
    scores = {name: [] for name in methods}
    metrics, curves = [], []
    for index,path in enumerate(paths):
        r = int(path.stem.split("_")[1])
        p = pd.read_csv(path, converters={k: float for k in ("weighted_p_CATParc", "weighted_p_L2", "gumbel_p_SUP")})
        if index == 0:
            reference = p[["i", "j", "within_group"]]
            y = p.within_group.to_numpy()
        require(reference.equals(p[reference.columns]), "Pair design changed")
        with np.load(path.with_suffix(".npz")) as data:
            ps,seconds = data["scores"],data["seconds"].item()
        rep_roc = []
        for method, s in zip(methods, [-p.weighted_p_CATParc, -p.weighted_p_L2,
                                      -p.gumbel_p_SUP, ps]):
            s = np.asarray(s)
            scores[method].append(s)
            if export:
                fpr,tpr,cutoff = roc_curve(y,s,drop_intermediate=False)
                rep_roc.append(pd.DataFrame(dict(method=method,fpr=fpr,tpr=tpr,min_score=cutoff)))
            is_p = method != "PSICOV"
            reject = s > -CFG["alpha"] if is_p else None
            metrics.append(dict(replication=r, seed=p.seed.iloc[0], method=method,
                                null_pairs=sum(~y), nominal_alternative_pairs=sum(y),
                                auc=roc_auc_score(y, s),
                                type_i_error=reject[~y].mean() if is_p else np.nan,
                                power=reject[y].mean() if is_p else np.nan,
                                runtime_seconds=p.seconds.iloc[0] if is_p else seconds))
        if export:
            pd.concat(rep_roc).to_csv(out / f"roc_{r:04}.csv",index=False)
            p["PSICOV"] = ps
            p.to_csv(out / f"pairs_{r:04}.csv", index=False)
    metrics = pd.DataFrame(metrics)
    metrics.to_csv(out / "per_replication.csv", index=False)
    summary = metrics.groupby("method")[["auc","type_i_error","power","runtime_seconds"]].agg(
        ["mean", "median", "std"])
    summary.columns = ["_".join(col) for col in summary.columns]
    for method in methods:
        g = median_roc(y, np.array(scores[method]), [] if method=="PSICOV" else [-CFG["alpha"]])
        curves.append(g.assign(method=method))
        summary.loc[method,"median_roc_auc"] = auc(g.fpr,g.tpr)
    status = "COMPLETE" if len(paths)==planned else "INCOMPLETE"
    summary["replications"] = len(paths)
    summary["planned"] = planned
    summary["status"] = status
    summary.to_csv(out / "summary.csv")
    plot(out, pd.concat(curves), f"{title} · median ROC · {status} {len(paths)}/{planned}")
    return len(paths)


def mutual_information(lines, i, j):
    # Empirical joint frequencies including gap as a distinct state, in nats.
    seq = np.frombuffer("".join(lines).encode(), dtype=np.uint8).reshape(len(lines), -1)
    _, codes = np.unique(seq, return_inverse=True)
    x = codes.reshape(seq.shape).T.copy()
    k = x.max()+1
    def entropy(a):
        p = np.bincount(a)
        p = p[p>0]/len(a)
        return -p @ np.log(p)
    h = np.array([entropy(a) for a in x])
    return h[i]+h[j]-[entropy(k*x[a]+x[b]) for a,b in zip(i,j)]


def map_contacts(seq, matrix, i, j):
    keep = np.array(list(seq)) != "-"
    require(matrix.shape == (keep.sum(),)*2 and np.isfinite(matrix).all(), "ESM shape/values")
    index = keep.cumsum()-1
    mask = keep[i] & keep[j]
    result = np.full(len(i), np.nan)
    result[mask] = matrix[index[i[mask]],index[j[mask]]]
    return result


def load_esm(smoke):
    import torch
    import esm
    checkpoint = CFG["smoke_checkpoint" if smoke else "contact_checkpoint"]
    if smoke:
        device = "cuda" if torch.cuda.is_available() else "cpu"
        model,alphabet = esm.pretrained.load_model_and_alphabet(checkpoint)
    else:
        require(torch.cuda.is_available(),"CUDA required for full ESM2. Aborting inference.")
        device = "cuda"
        directory = Path(torch.hub.get_dir())/"checkpoints"
        # Construct parameters on CUDA to avoid a second host copy of the 650M model.
        with torch.serialization.safe_globals([argparse.Namespace]):
            data = torch.load(directory/(checkpoint+".pt"),map_location="cpu",weights_only=True)
        head = torch.load(directory/(checkpoint+"-contact-regression.pt"),map_location="cpu",weights_only=True)
        with torch.device(device):
            model,alphabet = esm.pretrained.load_model_and_alphabet_core(checkpoint,data,head)
    model.eval().to(device)
    return model,alphabet.get_batch_converter(),device


def esm_contacts(out, lines, i, j, y, smoke):
    import torch
    checkpoint = CFG["smoke_checkpoint" if smoke else "contact_checkpoint"]
    eligible = [(r,s) for r,s in enumerate(lines,1)
                if s.count("-")/len(s) <= CFG["max_gap_fraction"]]
    require(eligible, "No eligible ESM sequences")
    if smoke:
        eligible = eligible[:2]
    db = sqlite3.connect(out / "esm.sqlite")
    db.execute("CREATE TABLE IF NOT EXISTS results(row_id INTEGER PRIMARY KEY, "
               "auc REAL, pairs INTEGER, seconds REAL, scores BLOB)")
    model = None
    for number,(r,seq) in enumerate(eligible,1):
        if db.execute("SELECT 1 FROM results WHERE row_id=?", (r,)).fetchone():
            continue
        if model is None:
            model,convert,device = load_esm(smoke)
            print(checkpoint, device, len(eligible), "eligible rows in run", flush=True)
        start = perf_counter()
        tokens = convert([(str(r),seq.replace("-",""))])[2]
        with torch.inference_mode():
            matrix = model.predict_contacts(tokens.to(device))[0].cpu().numpy()
        scores = map_contacts(seq,matrix,i,j).astype("<f4")
        mask = np.isfinite(scores)
        value = roc_auc_score(y[mask],scores[mask])
        with db:
            db.execute("INSERT INTO results VALUES(?,?,?,?,?)",
                       (r,value,int(mask.sum()),perf_counter()-start,scores.tobytes()))
        if number%100==0 or number==len(eligible):
            print(f"ESM2 saved {number}/{len(eligible)}",flush=True)
    return read_esm(db,lines,out)


def read_esm(db,lines,out):
    results = pd.read_sql("SELECT row_id,auc,pairs,seconds FROM results ORDER BY row_id", db)
    results["gaps"] = [lines[r-1].count("-") for r in results.row_id]
    results["oracle"] = results.index==results.auc.idxmax()
    results["first"] = results.index==0
    results.to_csv(out / "esm_sequences.csv",index=False)
    def read(r):
        blob = db.execute("SELECT scores FROM results WHERE row_id=?", (int(r),)).fetchone()[0]
        return np.frombuffer(blob,dtype="<f4")
    best = results.row_id[results.auc.idxmax()]
    predictions = {"ESM2_oracle":read(best), "ESM2_first":read(results.row_id.iloc[0])}
    db.close()
    return results, predictions


def contact(args, out, files):
    f = args.family
    smoke = args.mode == "smoke"
    msa = Path(f"data/{f}.txt")
    dist = Path(f"data/distance_{f}.csv")
    saved = Path("outputs/contact", f, "full")
    import torch
    checkpoint = CFG["smoke_checkpoint" if smoke else "contact_checkpoint"]
    directory = Path(torch.hub.get_dir())/"checkpoints"
    weights = [directory/(checkpoint+suffix) for suffix in (".pt","-contact-regression.pt")]
    require(all(p.exists() for p in weights), f"Missing cached ESM weights for {checkpoint}. See notes/extended.md")
    files.extend(weights)
    if not (saved/"pairs.csv").exists():
        require(not smoke, "Use PF00502 for smoke, which has a completed baseline")
        subprocess.run(["Rscript","scripts/contact.R",f,"full"],check=True)
    manifest(out, files+[msa,dist,saved/"pairs.csv",saved/"positions.csv","configs/table1.csv"])
    lines = msa.read_text().splitlines()
    width = len(lines[0])
    require(all(len(s)==width for s in lines), "Nonrectangular MSA")
    p = pd.read_csv(dist, names=["i","j","distance"])
    p[["i","j"]] += 1
    require(len(p)==width*(width-1)//2 and ((1<=p.i)&(p.i<p.j)&(p.j<=width)).all(),
            "Incomplete reference triangle")
    p = p.merge(pd.read_csv(saved/"pairs.csv"),on=["i","j"],validate="1:1",how="left")
    require(np.allclose(p.distance_x,p.distance_y) and (p.contact==(p.distance_x<=4.5)).all(),
            "Baseline mapping/labels do not match distances")
    p = p.rename(columns={"distance_x":"distance"}).drop(columns="distance_y")
    if smoke:
        width = 25
        p = p[p.j<=width].copy()
        lines = [s[:width] for s in lines]
        msa = out/"smoke.txt"
        msa.write_text("\n".join(lines)+"\n")
    i,j = p.i.to_numpy()-1,p.j.to_numpy()-1
    y = p.contact.to_numpy()
    scores = {m:p["score_"+m].to_numpy() for m in BASE}
    log = (saved/"run.log").read_text()
    timing = re.search(r"\[([\d.]+)s\] complete",log)
    times = dict.fromkeys(BASE,float(timing[1]) if timing and not smoke else np.nan)
    for m in ("MI","PSICOV"):
        if "score_"+m in p:
            scores[m],times[m] = p["score_"+m].to_numpy(),np.nan
        elif m=="PSICOV":
            scores[m],times[m] = psicov(msa,p,out/"psicov.npz")
        else:
            cache = out/"mi.npz"
            if not cache.exists():
                start = perf_counter()
                mi = mutual_information(lines,i,j)
                save_npz(cache,scores=mi,seconds=perf_counter()-start)
            with np.load(cache) as data:
                scores[m],times[m] = data["scores"],data["seconds"].item()
    results, predictions = esm_contacts(out,lines,i,j,y,smoke)
    contact_report(out,f,p,scores,times,results,predictions,smoke,args.mode)


def contact_report(out,f,p,scores,times,results,predictions,smoke,label):
    y = p.contact.to_numpy()
    scores.update(predictions)
    if predictions:
        times.update(ESM2_oracle=results.seconds.sum(),ESM2_first=results.seconds.iloc[0])
    curves, rows = [], []
    for method, s in scores.items():
        p["score_"+method] = s
        valid = np.isfinite(s)
        require(valid.all() or method in predictions, "Missing baseline scores")
        fpr,tpr,threshold = roc_curve(y[valid],s[valid])
        value = auc(fpr,tpr)
        curves.append(pd.DataFrame(dict(method=method,fpr=fpr,tpr=tpr,min_score=threshold)))
        ref = PAPER.at[method.split("_")[0],f] if method!="ESM2_first" and not smoke else np.nan
        row = dict(family=f,method=method,pairs=valid.sum(),coverage=valid.mean(),
                   positives=y[valid].sum(),auc=value,paper_auc=ref,difference=value-ref,
                   seconds=times[method])
        for name,pred in predictions.items():
            mask = np.isfinite(pred)
            if np.isfinite(s[mask]).all():
                row["auc_on_"+name] = roc_auc_score(y[mask],s[mask])
        rows.append(row)
    if predictions:
        rows.append(dict(family=f,method="ESM2_median",auc=results.auc.median(),
                     pairs=results.pairs.median(),coverage=results.pairs.median()/len(y),
                     seconds=results.seconds.sum()))
    p.to_csv(out/"pairs.csv",index=False)
    plot(out,pd.concat(curves),f"{f} contacts ({label})")
    pd.DataFrame(rows).assign(status=label).to_csv(out/"auc.csv",index=False)
    tables = [pd.read_csv(path) for path in out.parent.glob("PF*/auc.csv")]
    pd.concat(tables).pivot(index="method",columns="family",values="auc").to_csv(out.parent/"table1.csv")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("section",choices=["simulation","contact"])
    parser.add_argument("family",choices=PAPER.columns)
    parser.add_argument("--case",choices=["5","6","7","8","pilot","larger"])
    parser.add_argument("--mode",choices=["smoke","full"],default="smoke")
    parser.add_argument("--root",type=Path,default=Path("outputs/extended"))
    args = parser.parse_args()
    require(bool(args.case)==(args.section=="simulation"),"Supply --case for simulations only")
    # The detached shell has already parsed the old list of families. Skip
    # before touching any output or launching a worker, even for that shell.
    if args.section == "simulation" and args.family == "PF13560" and args.mode == "full":
        print(f"SKIPPED PF13560 simulation case {args.case} per revised plan")
        return
    out = args.root/args.mode/args.section/args.family
    files = ["scripts/extended.py","experiments/contact.R","experiments/contact_native/gram.c",
             shutil.which("psicov") or "psicov"]
    if args.case:
        # A queued invocation may arrive after a case was started on a spare
        # core. Serialize writers, validate the manifest, and reuse completed work.
        import fcntl
        target = out/args.case
        target.mkdir(parents=True, exist_ok=True)
        with (target/".writer.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            simulate(args,target,files)
    else:
        contact(args,out,files)


if __name__=="__main__":
    main()
