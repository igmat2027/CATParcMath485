"""Tables and plots for the separation analysis. No model code."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

COLORS = dict(CATParc="#006397", L2="#D55E00", SUP="#058468", MI="#9161A5",
              PSICOV="#B33C75", ESM2_oracle="#353445", ESM2_first="#B57611")
STYLE = dict(CATParc="-",L2="--",SUP="-.",PSICOV=(0,(4,1,1,1)),MI=":",
             ESM2_oracle=(0,(5,2)), ESM2_first=(0,(2,1)))
MARK = dict(zip(COLORS,["s","o","^","v","D","P","X"]))
LABEL = {m:m.replace("_"," ") for m in COLORS}
ABBR = {**LABEL,"ESM2_oracle":"ESM-O","ESM2_first":"ESM-F"}
mpl.rcParams.update({"font.size":9,"axes.titlesize":10,"axes.titleweight":"bold",
                     "axes.spines.top":False,"axes.spines.right":False,
                     "pdf.fonttype":42,"axes.edgecolor":"#65737d","text.color":"#182b38",
                     "axes.labelcolor":"#182b38","xtick.color":"#394c59","ytick.color":"#394c59",
                     "axes.axisbelow":True,"savefig.bbox":"tight","savefig.pad_inches":.10})


def tex(path,headers,rows,align,large=False):
    env = "longtable" if large else "tabular"
    head = " & ".join(headers)+r" \\ \hline"
    lines = [r"\begingroup\small\setlength{\tabcolsep}{3.4pt}",r"\begin{"+env+"}{"+align+r"}\hline",head]
    if large:
        lines += [r"\endfirsthead",r"\hline",head,r"\endhead"]
    for row in rows:
        assert len(row)==len(headers)==len(align)
        lines.append(" & ".join(map(str,row))+r" \\")
    lines.extend([r"\hline\end{"+env+"}",r"\endgroup"])
    path.with_suffix(".tex").write_text("\n".join(lines)+"\n")


def num(value,diff=False):
    if pd.isna(value):
        return "---"
    if diff and 0<abs(value)<0.00005:
        return r"$<0.00005$" if value>0 else r"$>-0.00005$"
    return f"${value:+.4f}$" if diff else f"{value:.4f}"


def flag(text):
    return {"ok":"","sparse":r"$^{\dagger}$","undefined":r"$^{*}$"}[text]


def export(folder,name,frame,headers,rows,align,large=False):
    path = folder/name
    frame.to_csv(path.with_suffix(".csv"),index=False)
    tex(path,headers,rows,align,large)


def wide(folder,name,frame,groups,header,key,methods,large=False):
    rows = []
    for keyvals,g in frame.groupby(groups,sort=False):
        if not isinstance(keyvals,tuple):
            keyvals = (keyvals,)
        warn = g["sparse"].max()>0 if "sparse" in g else g.flag.eq("sparse").any()
        values = g.set_index("method")[key]
        label = list(keyvals)
        label[-1] += flag("sparse" if warn else "ok")
        rows.append(label+[num(values[m],key=="delta" or "_minus_" in key) for m in methods])
    export(folder,name,frame,header+[ABBR[x] for x in methods],rows,
           "l"*len(header)+"r"*len(methods),large)


def figures(folder,summary,detail,roc,methods,bins,folds):
    def save(fig,name):
        fig.savefig(folder/(name+".pdf"),metadata={"CreationDate":None})
        fig.savefig(folder/(name+".png"),dpi=400)
        plt.close(fig)

    def legend(fig,ncol=4):
        handles = [Line2D([],[],label=LABEL[m],ls=STYLE[m],color=COLORS[m],marker=MARK[m],
                          lw=1.6,markersize=5) for m in methods]
        fig.legend(handles=handles,ncol=ncol,loc="lower center",frameon=False,
                   fontsize=8.8,columnspacing=1.35,handlelength=2.55)

    def line(ax,frame,macro=False,sparse=False):
        ax.axhline(.5,ls=(0,(2,3)),lw=.9,color="#8696a2")
        ax.grid(axis="y",color="#e3e9ec",lw=.55)
        if sparse:
            ax.axvspan(1.80,2.20,color="#f8ebd6",zorder=0)
        for m in methods[::-1]:
            vals = frame[frame.method==m].set_index("category").loc[bins].auc
            ax.plot(range(4),vals,color=COLORS[m],ls=STYLE[m],marker=MARK[m],
                    mec="white",mew=.45,ms=6 if macro else 5.2,lw=1.9 if m=="CATParc" else 1.42)
        ticks = ["Local","Short","Medium","Long"]
        if macro:
            ticks = ["Local\n1–5","Short\n6–11","Medium†\n12–23","Long\n≥24"]
        elif sparse:
            ticks[2] += "†"
        ax.set(xticks=range(4),xticklabels=ticks,xlim=(-.10,3.10),
               yticks=np.arange(.4,1.01,.1),ylim=(.39,1.025))
        ax.tick_params(labelsize=9 if macro else 8)

    mean = summary[(summary.aggregation=="Macro")&(summary.view=="Common")]
    fig,ax = plt.subplots(figsize=(6.7,4.25))
    line(ax,mean,macro=True)
    ax.set_ylabel("Mean ROC AUC across six families")
    ax.set_xlabel("Sequence separation (packaged alignment positions)",labelpad=6)
    fig.subplots_adjust(bottom=.32,left=.105,right=.98,top=.97)
    legend(fig)
    save(fig,"mean_auc")

    fig,axes = plt.subplots(2,3,figsize=(9.25,5.9),sharey=True)
    for ax,(f,fold) in zip(axes.flat,folds.items()):
        z = detail[(detail.family==f)&(detail.view=="Common")]
        line(ax,z,sparse=z.flag.eq("sparse").any())
        ax.set_title(f+"   ·   "+{"Mixed":"Mixed","Alpha":"α-helical","Beta":"β-sheet"}[fold],pad=6)
    fig.subplots_adjust(wspace=.13,hspace=.34,left=.084,right=.984,bottom=.21,top=.95)
    fig.supylabel("ROC AUC",x=.013,fontsize=10)
    fig.supxlabel("Sequence separation",y=.105,fontsize=10)
    legend(fig)
    save(fig,"family_auc")

    fig,axes = plt.subplots(2,3,figsize=(9.25,6.05),sharex=True,sharey=True)
    for ax,f in zip(axes.flat,folds):
        sub = roc[roc.family==f]
        counts = detail[(detail.family==f)&(detail.view=="Common")&(detail.category=="Long")].iloc[0]
        ax.set_title(f"{f}   ·   {counts.contacts:,} / {counts.pairs:,} contacts",fontsize=9.4)
        ax.grid(color="#e3e9ec",lw=.55)
        ax.plot([0,1],[0,1],":",color=".58",lw=.9)
        for m in methods[::-1]:
            g = sub[sub.method==m]
            ax.plot(g.fpr,g.tpr,color=COLORS[m],ls=STYLE[m],lw=1.5 if m=="CATParc" else 1.15,
                    marker=MARK[m],markevery=(.055+methods.index(m)*.043,.37),
                    ms=3.5,mew=.25,mec="white")
        ax.set(xticks=[0,.25,.5,.75,1],yticks=[0,.25,.5,.75,1],xlim=(-.008,1.006),ylim=(0,1.015))
        ax.tick_params(labelsize=8)
    fig.subplots_adjust(wspace=.18,hspace=.28,left=.092,right=.98,bottom=.20,top=.95)
    fig.supylabel("True positive rate",x=.012,fontsize=10)
    fig.supxlabel("False positive rate",y=.103,fontsize=10)
    legend(fig)
    save(fig,"long_range_roc")


def publish(out,detail,summary,sensitivity,maps,roc,methods,bins,folds,decomp):
    folder = out/"tables"
    for view,stem in [("Available","available"),("Common","common")]:
        z = detail[detail.view==view].copy()
        rows = ([r.family,r.category+flag(r.flag),LABEL[r.method],r.pairs,r.contacts,r.noncontacts,
                 num(r.auc),num(r.cat_same),num(r.delta,True)] for r in z.itertuples())
        export(folder,"detail_"+stem,z,["Family","Bin","Method","Pairs","Pos.","Neg.","AUC","CAT",r"$\Delta$"],
               rows,"lllrrrrrr",True)
    primary = detail[detail.view=="Common"]
    wide(folder,"family_auc",primary,["family","category"],["Family","Bin"],"auc",methods)
    wide(folder,"family_differences",primary[primary.method!="CATParc"],["family","category"],
         ["Family","Bin"],"delta",methods[1:])
    means = summary[summary.aggregation.isin(["Macro","Pooled"])]
    primary_mean = means[(means.aggregation=="Macro")&(means.view=="Common")]
    paper = primary_mean.pivot(index="category",columns="method",values="auc").loc[bins,methods].copy()
    base = primary_mean[primary_mean.method=="CATParc"].set_index("category")
    paper = base[["contacts","noncontacts","sparse"]].join(paper).reset_index()
    rows = []
    for _,row in paper.iterrows():
        high = max(row[m] for m in methods)
        cells = [r"\textbf{"+num(row[m])+"}" if row[m]==high else num(row[m]) for m in methods]
        rows.append([row.category+flag("sparse" if row["sparse"] else "ok"),
                     row.contacts,row.noncontacts]+cells)
    export(folder,"main",paper,["Bin","Pos.","Neg."]+[ABBR[m] for m in methods],rows,"l"+"r"*9)
    by = ["aggregation","view","category"]
    wide(folder,"mean_auc",means,by,["Basis","Set","Bin"],"auc",methods)
    wide(folder,"catparc_differences",means[means.method!="CATParc"],by,["Basis","Set","Bin"],"delta",methods[1:])
    folddata = summary[(summary.aggregation=="Fold")&(summary.view=="Common")]
    wide(folder,"fold_auc",folddata,["fold","category"],["Fold","Bin"],"auc",methods)
    wide(folder,"fold_differences",folddata[folddata.method!="CATParc"],["fold","category"],
         ["Fold","Bin"],"delta",methods[1:])
    counts = []
    for (f,b),g in detail.groupby(["family","category"],sort=False):
        full = g[(g.method=="CATParc")&(g.view=="Available")].iloc[0]
        match = g[g.view=="Common"].iloc[0]
        counts.append(dict(family=f,category=b,pairs=full.pairs,contacts=full.contacts,noncontacts=full.noncontacts,
                           common_pairs=match.pairs,common_contacts=match.contacts,common_noncontacts=match.noncontacts,
                           common_prevalence=match.contacts/match.pairs,flag=match.flag))
    counts = pd.DataFrame(counts)
    rows = ([r.family,r.category+flag(r.flag),r.pairs,r.contacts,r.noncontacts,r.common_pairs,
             r.common_contacts,r.common_noncontacts,f"{100*r.common_prevalence:.2f}"] for r in counts.itertuples())
    export(folder,"counts",counts,["Family","Bin","All","+","--","Shared","+","--",r"Shared \%+"],rows,"llrrrrrrr")
    sparse = summary[(summary.aggregation=="Excluding sparse")&(summary.view=="Common")]
    wide(folder,"sparse_sensitivity",sparse,["category"],["Bin"],"auc",methods)
    coord = sensitivity[(sensitivity.view=="Common")&(sensitivity.family.isin(maps[maps.moved>0].family))].copy()
    coord["packaged_auc"] = primary.loc[coord.index,"auc"]
    coord["compressed_minus_packaged"] = coord.auc-coord.packaged_auc
    coord = coord.rename(columns={"auc":"compressed_auc","cat_same":"compressed_cat_same",
                                  "delta":"compressed_delta"})
    wide(folder,"coordinate_sensitivity",coord,["family","category"],["Family","Bin"],"compressed_minus_packaged",methods)
    rows = ([r.family,r.positions,r.omitted,r.moved,r.moved_contacts,r.oracle_row,r.first_row] for r in maps.itertuples())
    export(folder,"mapping",maps,["Family","Sites","Omitted columns","Moved","Moved +","Oracle","First"],rows,"lrlrrrr")
    rows = ([r.family,LABEL[r.method],num(r.overall),num(r.within),num(r.between),
             num(r.between_weight)] for r in decomp.itertuples())
    export(folder,"decomposition",decomp,["Family","Method","Overall","Within","Across","Across weight"],
           rows,"llrrrr",True)
    figures(out/"figures",summary,detail,roc,methods,bins,folds)
