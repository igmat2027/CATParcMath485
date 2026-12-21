"""Build the paper bundle from validated checkpoints. No training or inference."""
import argparse
import fcntl
import json
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.metrics import roc_auc_score, roc_curve

from extended import CFG, PAPER, BASE, file_hash, require
from interim import REPORT, FULL, SIM

OUT = Path("outputs/final")
FIG = OUT/"figures"
TAB = OUT/"tables"
PAIR = OUT/"section52"
FAMILIES = list(PAPER.columns)
SIM_METHODS = BASE + ["PSICOV"]
CONTACT = ["CATParc","SUP","L2","MI","PSICOV","ESM2_oracle"]
COLORS = dict(CATParc="#006397", L2="#D55E00", SUP="#058468", MI="#9161A5",
              PSICOV="#B33C75", ESM2_oracle="#353445", ESM2_first="#B57611")
STYLE = dict(CATParc="-",L2="--",SUP="-.",PSICOV=(0,(4,1,1,1)),MI=":",ESM2_oracle=(0,(5,2)))
plt.rcParams.update({"font.size":9,"axes.titlesize":10,"axes.titleweight":"bold",
                     "axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"axes.edgecolor":"#65737d","text.color":"#182b38",
                     "axes.labelcolor":"#182b38","xtick.color":"#394c59","ytick.color":"#394c59",
                     "axes.axisbelow":True,"savefig.bbox":"tight","savefig.pad_inches":.09})


def save(fig, name):
    fig.savefig(FIG/(name+".pdf"),metadata={"CreationDate":None})
    fig.savefig(FIG/(name+".png"),dpi=400)
    plt.close(fig)


def table(df,name,head,formats,folder=TAB):
    """Plain tabular fragment, no extra LaTeX packages required."""
    def cell(x,fmt):
        if pd.isna(x):
            return "---"
        return format(x,fmt).replace("_",r"\_")
    lines = [r"\begin{tabular}{l"+"r"*(len(head)-1)+"}",r"\hline",
             " & ".join(head)+r" \\",r"\hline"]
    for row in df.itertuples(index=False,name=None):
        lines.append(" & ".join(cell(v,fmt) for v,fmt in zip(row,formats,strict=True))+r" \\")
    (folder/(name+".tex")).write_text("\n".join(lines+[r"\hline",r"\end{tabular}",""]))


def contact():
    status = pd.read_csv(REPORT/"contact_status.csv").set_index("family")
    require(set(status.index)==set(FAMILIES) and (status.status=="COMPLETE").all(),"Contact runs incomplete")
    fig,axes = plt.subplots(2,3,figsize=(8.6,5.65),sharex=True,sharey=True)
    extension,metrics,points = [],[],[]
    for f,ax in zip(FAMILIES,axes.flat):
        dest = REPORT/"contact"/f
        p = pd.read_csv(dest/"pairs.csv",converters={"score_"+m:float for m in CONTACT if m!="ESM2_oracle"})
        y = p.contact.to_numpy()
        require(np.array_equal(y,p.distance<=4.5) and not p.duplicated(["i","j"]).any(), f)
        auc = pd.read_csv(dest/"auc.csv").set_index("method")
        e = pd.read_csv(dest/"esm_sequences.csv",converters={"auc":float})
        require(len(e)==status.loc[f,"esm_planned"] and e.row_id.is_unique and
                e.row_id.is_monotonic_increasing and e.auc.between(0,1).all(),f)
        first,best = e.iloc[0],e.loc[e.auc.idxmax()]
        require(first["first"] and best.oracle and np.isclose(e.auc.median(),auc.at["ESM2_median","auc"]),f)
        # Use the original float32 vectors to preserve ties on the shared subset.
        db = sqlite3.connect(f"file:{FULL}/contact/{f}/esm.sqlite?mode=ro",uri=True)
        for m,row in [("ESM2_first",first),("ESM2_oracle",best)]:
            blob, = db.execute("SELECT scores FROM results WHERE row_id=?",(int(row.row_id),)).fetchone()
            s = np.frombuffer(blob,dtype="<f4")
            require(np.array_equal(s,p["score_"+m].to_numpy(dtype=np.float32),equal_nan=True),m)
            p["score_"+m] = s
        db.close()
        common = p.score_ESM2_oracle.notna() & p.score_ESM2_first.notna()
        shared = [roc_auc_score(y[common],s[common]) for s in (p.score_ESM2_oracle,p.score_ESM2_first)]
        extension.append(dict(family=f,eligible=len(e),first_row=first.row_id,oracle_row=best.row_id,
            first_pairs=first.pairs,oracle_pairs=best.pairs,first=first.auc,median=e.auc.median(),
            q25=e.auc.quantile(.25),q75=e.auc.quantile(.75),oracle=best.auc,
            oracle_minus_first=best.auc-first.auc,oracle_minus_median=best.auc-e.auc.median(),
            shared_pairs=common.sum(),shared_contacts=y[common].sum(),shared_oracle=shared[0],
            shared_first=shared[1],shared_gap=shared[0]-shared[1]))
        ax.plot([0,1],[0,1],":",lw=.8,color=".58")
        for m in CONTACT[::-1]+["ESM2_first"]:
            s = p["score_"+m]
            valid = np.isfinite(s)
            x,t,_ = roc_curve(y[valid],s[valid])
            require(abs(np.trapezoid(t,x)-auc.at[m,"auc"])<1e-10, f+" "+m)
            if m=="ESM2_first":
                continue
            points.append(pd.DataFrame(dict(family=f,method=m,fpr=x,tpr=t)))
            ax.plot(x,t,lw=1.55 if m=="CATParc" else 1.18,color=COLORS[m],ls=STYLE[m])
        metrics.append(auc.loc[CONTACT].reset_index())
        ax.set(title=f,xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1],xlim=(0,1),ylim=(0,1))
        ax.grid(color="#e3e9ec",lw=.55)
    fig.subplots_adjust(wspace=.20,hspace=.24,left=.095,right=.98,bottom=.19,top=.94)
    labels = ["CATParc","SUP","L2","MI","PSICOV","ESM2 (oracle)"]
    handles = [Line2D([],[],color=COLORS[m],ls=STYLE[m],lw=1.8) for m in CONTACT]
    fig.legend(handles,labels,ncol=6,loc="lower center",frameon=False,columnspacing=1.4)
    fig.supxlabel("False positive rate",y=.075,fontsize=10)
    fig.supylabel("True positive rate",x=.012,fontsize=10)
    save(fig,"section51_roc")
    pd.concat(points).to_csv(TAB/"section51_roc.csv",index=False)
    long = pd.concat(metrics)
    long.to_csv(TAB/"section51_metrics.csv",index=False)
    wide = long.pivot(index="method",columns="family",values="auc").loc[CONTACT,FAMILIES]
    wide.to_csv(TAB/"section51_auc.csv")
    wide.index = labels
    table(wide.reset_index(),"section51_auc",["Method"]+FAMILIES,[""]+[".4f"]*6)
    e = pd.DataFrame(extension)
    e.to_csv(TAB/"esm2_extension.csv",index=False)
    cols = ["family","eligible","first","median","oracle","oracle_minus_first","oracle_minus_median","shared_gap"]
    table(e[cols],"esm2_extension",["Family","Rows","First","Median","Oracle","O--F","O--M","Paired O--F"],
          ["","d"]+[".4f"]*6)
    fig,ax = plt.subplots(figsize=(6.6,3.05))
    y = np.arange(len(e))
    ax.hlines(y,e["first"],e.oracle,color="#9aabb6",lw=1.4)
    for key,label,color,marker in [("first","First eligible","#b55b09","o"),("median","Median","#007f72","D"),
                                  ("oracle","Oracle","#30355f","s")]:
        ax.scatter(e[key],y,label=label,s=54,color=color,marker=marker,edgecolors="white",lw=.8,zorder=3)
    ax.set(yticks=y,yticklabels=e.family,xlabel="Contact AUC",ylim=(len(e)-.55,-.45))
    ax.grid(axis="x",color="#e3e9ec")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1),ncol=3,frameon=False)
    save(fig,"esm2_extension")
    print(e[cols].to_string(index=False))


def residue_figures():
    z = pd.read_csv(PAIR/"self_normalized.csv",index_col=0)
    links = pd.read_csv(PAIR/"groups.csv")
    top = links[links.display]
    a = pd.read_csv(PAIR/"associations.csv")
    require(len(a)==z.size and len(top)==23 and len(links)==64,"Pair dimensions")
    for r in a.itertuples():
        require(abs(z.at[r.aa_i,r.aa_j]-r.z)<1e-10,"Matrix mapping")
    for r in links.itertuples():
        block = z.loc[[x in r.left for x in z.index],[x in r.right for x in z.columns]]
        require((not block.size and np.isnan(r.norm)) or
                abs(np.linalg.norm(block.to_numpy(),2)-r.norm)<1e-9,"Group norm")
    table(a.head(10)[["aa_i","aa_j","n_i","n_j","n_both","rho","z","BH"]],"section52_top",
          ["82","102",r"$n_{82}$",r"$n_{102}$","Both",r"$\hat\rho$","$Z$","BH adj. $p$"],
          ["","","d","d","d","+.3f","+.2f",".2e"])
    fig,ax = plt.subplots(figsize=(7.1,5.55))
    lim = np.ceil(np.abs(z).max().max())
    im = ax.imshow(z,cmap="RdBu_r",vmin=-lim,vmax=lim,interpolation="none")
    ax.set(xticks=np.arange(z.shape[1]),xticklabels=z.columns,yticks=np.arange(z.shape[0]),
           yticklabels=z.index,xlabel="Position 102",ylabel="Position 82")
    ax.set_xticks(np.arange(.5,z.shape[1]),minor=True)
    ax.set_yticks(np.arange(.5,z.shape[0]),minor=True)
    ax.grid(which="minor",color="white",lw=.55)
    ax.tick_params(which="both",length=0)
    for r in a.head(10).itertuples():
        ax.text(z.columns.get_loc(r.aa_j),z.index.get_loc(r.aa_i),f"{r.z:.1f}",ha="center",va="center",
                fontsize=6.4,color="white" if abs(r.z)>9 else "black")
    fig.colorbar(im,ax=ax,shrink=.86,pad=.04,label="Self-normalized statistic, Z")
    save(fig,"section52_heatmap")
    fig,ax = plt.subplots(figsize=(6.55,5.35))
    # Group by neighboring destinations at each end to reduce ribbon crossings.
    left = ["FWY","CIMLV","AG","H","DENQ","ST"]
    right = ["H","AG","CIMLV","P","KR","ST","FWY","DENQ"]
    require(set(left)==set(top.left) and set(right)==set(top.right),"Unexpected top links")
    gap = top.norm.sum()*.027
    height = top.norm.sum()+gap*(len(right)-1)
    cmap = plt.get_cmap("viridis")
    scale = matplotlib.colors.Normalize(0,top.norm.max())
    def endpoints(names,other,side):
        x = int(side=="right")
        pos = (len(right)-len(names))*gap/2
        offsets = {}
        for g in names:
            sub = top[top[side]==g]
            h = sub.norm.sum()
            ax.add_patch(Rectangle((x-.014,pos),.028,h,facecolor="#243e50",zorder=3))
            ax.text(x+(.035 if x else -.035),pos+h/2,g,ha="left" if x else "right",va="center")
            for name in other:
                link = sub[sub["left" if x else "right"]==name]
                if not link.empty:
                    offsets[link.index[0]] = pos
                    pos += link.norm.iloc[0]
            pos += gap
        ax.text(x,-gap*1.35,"Position 102" if x else "Position 82",ha="center",weight="bold")
        return offsets
    l,r = endpoints(left,right,"left"),endpoints(right,left,"right")
    x = np.linspace(0,1,160)
    for k,row in top.iloc[::-1].iterrows():
        y = l[k]+(r[k]-l[k])*x*x*(3-2*x)
        ax.fill_between(x,y,y+row.norm,color=cmap(scale(row.norm)),alpha=.79,lw=0)
    ax.set(xlim=(-.21,1.21),ylim=(height+1,-gap*2.3))
    ax.axis("off")
    fig.colorbar(matplotlib.cm.ScalarMappable(scale,cmap),ax=ax,shrink=.68,pad=.035,label="Spectral norm")
    save(fig,"section52_sankey")


def sim_plot(f, cases, data):
    fig,axes = plt.subplots(len(cases)//2,2,figsize=(7.25,3.1*(len(cases)//2)+.55),squeeze=False)
    for c,ax in zip(cases,axes.flat):
        g,summary = data[f,c]
        title = "Case "+c if c.isnumeric() else c.capitalize()
        ax.set_title(f"{f}   ·   {title}   ·   {int(summary.replications.iloc[0])} replicates",pad=7)
        ax.set(xticks=np.arange(0,1.1,.2),yticks=np.arange(0,1.1,.2),xlim=(-.012,1.01),ylim=(-.014,1.025))
        ax.grid(color="#e3e9ec",lw=.6)
        ax.plot([0,1],[0,1],":",lw=.7,color=".65")
        inset = ax.inset_axes([.35,.155,.61,.49])
        inset.set(xlim=(-.002,.101),ylim=(.79,1.01),xticks=[0,.05,.1],yticks=[.8,.9,1])
        inset.tick_params(labelsize=7,pad=2,length=2)
        inset.patch.set_facecolor("#f2f5f7")
        for axis in [ax,inset]:
            axis.axvline(.05,color="#a3312b",ls=(0,(3,3)),lw=.95)
            for m in SIM_METHODS:
                lines = g[g.method==m]
                axis.plot(lines.fpr,lines.tpr,color=COLORS[m],ls=STYLE[m],lw=1.4)
                if m!="PSICOV":
                    row = summary.loc[m]
                    if axis is inset and (row.type_i_error_median>.1 or row.power_median<.79):
                        continue
                    axis.scatter(row.type_i_error_median,row.power_median,marker=MARKERS[m],
                                 s=29,color=COLORS[m],edgecolor="white",lw=.5,zorder=5,clip_on=False)
    fig.subplots_adjust(wspace=.19,hspace=.3,bottom=.15 if len(cases)==4 else .26,
                        top=.93 if len(cases)==4 else .89,left=.095,right=.98)
    fig.supxlabel("False positive rate",y=.068 if len(cases)==4 else .11,fontsize=10)
    fig.supylabel("True positive rate",x=.007,fontsize=10)
    handles = [Line2D([],[],color=COLORS[m],ls=STYLE[m],lw=1.5,marker=MARKERS.get(m)) for m in SIM_METHODS]
    handles.append(Line2D([],[],color="#a3312b",ls="--",lw=1))
    fig.legend(handles,SIM_METHODS+["FPR = 0.05"],ncol=5,frameon=False,loc="lower center",columnspacing=1.45)
    save(fig,"section4_"+f+"_roc")


MARKERS = dict(CATParc="s",L2="o",SUP="^")


def verify_replicates(root,rep,n):
    """Independent Mann–Whitney AUC and strict test rates from original exports."""
    columns = dict(CATParc="weighted_p_CATParc",L2="weighted_p_L2",SUP="gumbel_p_SUP")
    pos = pd.read_csv(root/"positions.csv")
    i,j = np.triu_indices(len(pos),1)
    group = pos.block.to_numpy()
    y = group[i]==group[j]
    n1,n0 = int(y.sum()),int((~y).sum())
    for r in range(1,n+1):
        prefix = root/f"rep_{r:04}"
        data = pd.read_csv(prefix.with_suffix(".csv"),converters={k:float for k in columns.values()})
        rows = rep[rep.replication==r].set_index("method")
        require(np.array_equal(data.i,i+1) and np.array_equal(data.j,j+1) and
                np.array_equal(data.within_group,y) and (data.seed==rows.seed.iloc[0]).all() and
                (rows.null_pairs==n0).all() and (rows.nominal_alternative_pairs==n1).all(),str(prefix))
        with np.load(prefix.with_suffix(".npz")) as ps:
            raw = ps["scores"]
        for m in SIM_METHODS:
            score = raw if m=="PSICOV" else -data[columns[m]].to_numpy()
            area = (rankdata(score)[y].sum()-n1*(n1+1)/2)/(n1*n0)
            require(abs(area-rows.at[m,"auc"])<1e-11,str(prefix)+" "+m)
            if m!="PSICOV":
                reject = score > -CFG["alpha"]
                require(abs(reject[~y].mean()-rows.at[m,"type_i_error"])<1e-11 and
                        abs(reject[y].mean()-rows.at[m,"power"])<1e-11,str(prefix)+" "+m)


def simulations(partial):
    data,frames,reps = {},[],[]
    for f,c in SIM:
        root = FULL/"simulation"/f/c
        label = f+" "+c
        n = 12 if c=="pilot" else 50
        if partial and not (root/"roc.pdf").is_file():
            print("Withheld pending design",label)
            continue
        manifest = json.loads((root/"manifest.json").read_text())
        require(manifest["config"]==CFG, label)
        for name,digest in manifest["sha256"].items():
            if name=="scripts/extended.py" and digest!=file_hash(name):
                name=OUT/"provenance/extended_before_queue_change.py"
            require(file_hash(name)==digest, str(name))
        for ext in ("ready","npz","csv","txt") + (("rds",) if f!="PF00502" else ()):
            require({p.name for p in root.glob(f"rep_*.{ext}")}==
                    {f"rep_{r:04}.{ext}" for r in range(1,n+1)},label+" missing checkpoint")
        s = pd.read_csv(root/"summary.csv").set_index("method").loc[SIM_METHODS]
        rep = pd.read_csv(root/"per_replication.csv")
        require((s.status=="COMPLETE").all() and (s.replications==n).all() and
                (s.planned==n).all() and len(rep)==n*4 and rep.seed.nunique()==n and
                rep.groupby("replication").seed.nunique().eq(1).all(),label)
        verify_replicates(root,rep,n)
        curve = pd.read_csv(root/"roc.csv",usecols=["method","fpr","tpr"])
        for method in SIM_METHODS:
            a = rep[rep.method==method]
            require(sorted(a.replication)==list(range(1,n+1)) and a.auc.between(0,1).all(),label)
            for key in ("auc","type_i_error","power","runtime_seconds"):
                for stat in ("mean","std","median"):
                    v = a[key].agg(stat)
                    expected = s.at[method,key+"_"+stat]
                    if method=="PSICOV" and key in ("type_i_error","power"):
                        require(a[key].isna().all() and np.isnan(expected),label)
                    else:
                        require(abs(v-expected)<1e-9,label+" "+method+" "+key)
            g = curve[curve.method==method]
            require(g.fpr.is_monotonic_increasing and g.tpr.is_monotonic_increasing and
                    abs(np.trapezoid(g.tpr,g.fpr)-s.at[method,"median_roc_auc"])<1e-10,label)
        data[f,c] = curve,s
        frames.append(s.reset_index().assign(family=f,case=c,null_pairs=rep.null_pairs.iloc[0],
                                             nominal_pairs=rep.nominal_alternative_pairs.iloc[0]))
        reps.append(rep.assign(family=f,case=c))
    metrics = pd.concat(frames,ignore_index=True)
    prefix = "completed_" if partial else ""
    folder = REPORT/"paper_preview" if partial else TAB
    folder.mkdir(parents=True,exist_ok=True)
    metrics.to_csv(folder/(prefix+"section4_metrics.csv"),index=False)
    pd.concat(reps).to_csv(folder/(prefix+"section4_replicates.csv"),index=False)
    main = metrics[metrics.family!="PF00502"]
    for rows,stem in [(main,prefix+"section4_auc"),(metrics[metrics.family=="PF00502"],"section4_historical")]:
        wide = rows.pivot(index=["family","case","replications"],columns="method",values="auc_mean")
        wide = wide[SIM_METHODS].reset_index()
        output = TAB if stem=="section4_historical" else folder
        wide.to_csv(output/(stem+".csv"),index=False)
        table(wide,stem,["Family","Design","Runs"]+SIM_METHODS,["","","d",".7f"]+[".6f"]*3,output)
        print(wide.to_string(index=False))
    cal = main[main.method!="PSICOV"].pivot(index=["family","case"],columns="method",
                                             values=["type_i_error_mean","power_mean"])
    cal = cal.loc[:,[(k,m) for m in BASE for k in ("type_i_error_mean","power_mean")]]
    cal.columns = [m+"_"+k for k,m in cal.columns]
    cal = cal.reset_index()
    cal.to_csv(folder/(prefix+"section4_rates.csv"),index=False)
    table(cal,prefix+"section4_rates",["Family","Case","CAT I","CAT P","L2 I","L2 P","SUP I","SUP P"],
          ["",""]+[".4f"]*6,folder)
    for f in ("PF00502","PF02115","PF01430"):
        cases = [c for family,c in SIM if f==family]
        if all((f,c) in data for c in cases):
            sim_plot(f,cases,data)
    if not partial:
        auc = main.pivot(index=["family","case"],columns="method",values="auc_mean")
        lead = (auc.idxmax(axis=1)=="CATParc").sum()
        cat = main[main.method=="CATParc"]
        text = ["# Section 4.1 · Recovery of permuted blocks","",
                "We adapted Cases 5–8 to PF01430 and PF02115, with 50 matched replicates "
                "per design (400 total). Mean replicate AUC was highest for CATParc in "
                f"{lead} of the eight designs. In PF02115 Case 8, PSICOV achieved "
                f"{auc.loc[('PF02115','8'),'PSICOV']:.4f} compared with "
                f"{auc.loc[('PF02115','8'),'CATParc']:.4f} for CATParc.","",
                "| Family | Case | CATParc | L2 | SUP | PSICOV |",
                "|---|---:|---:|---:|---:|---:|"]
        for (family,case),row in auc.iterrows():
            text.append(f"| {family} | {case} | {row.CATParc:.7f} | "+
                        " | ".join(f"{row[m]:.6f}" for m in SIM_METHODS[1:])+" |")
        text.extend(["","At the nominal 5% threshold, mean empirical Type I error for CATParc "
                     f"ranged from {cat.type_i_error_mean.min():.4f} to {cat.type_i_error_mean.max():.4f}, "
                     f"with nominal power from {cat.power_mean.min():.4f} to {cat.power_mean.max():.4f}. "
                     "High AUC did not guarantee calibration. For example, in PF01430 Case 5, "
                     "L2 achieved a mean AUC of 0.9682 but rejected 77.35% of between-block pairs. "
                     "The within-block labels reflect a permutation design and do not establish "
                     "structural contacts.","","[Rates](tables/section4_rates.csv) · "
                     "[Means and sample SDs](tables/section4_metrics.csv) · "
                     "[PF01430 ROC](figures/section4_PF01430_roc.pdf) · "
                     "[PF02115 ROC](figures/section4_PF02115_roc.pdf)",""])
        (OUT/"section4.md").write_text("\n".join(text))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partial",action="store_true",help="Withhold all unfinished designs and label partial files")
    args = parser.parse_args()
    for folder in [TAB,FIG]:
        folder.mkdir(parents=True,exist_ok=True)
    with open(REPORT/"report.lock") as fd:
        fcntl.flock(fd,fcntl.LOCK_SH)
        contact()
    residue_figures()
    simulations(args.partial)
    if not args.partial:
        files = sorted(p for p in OUT.rglob("*") if p.is_file() and p.name!="SHA256SUMS")
        (OUT/"SHA256SUMS").write_text("".join(f"{file_hash(p)}  {p.relative_to(OUT)}\n" for p in files))


if __name__=="__main__":
    main()
