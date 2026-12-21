"""Summarize all available full-run checkpoints. No model fitting or inference."""
import fcntl
from datetime import datetime
from pathlib import Path
import re
import sqlite3
import traceback

import numpy as np
import pandas as pd

from extended import BASE, CFG, PAPER, contact_report, read_esm, simulation_report
from contact_scores import inputs

ROOT = Path("outputs/extended")
FULL = ROOT/"full"
REPORT = ROOT/"interim"
LOG = ROOT/"logs"
SIM = [("PF00502","pilot"),("PF00502","larger")] + [
    (f,str(c)) for f in ("PF02115","PF01430") for c in range(5,9)]


def save(frame,path):
    tmp = path.with_suffix(".tmp")
    frame.to_csv(tmp,index=False)
    tmp.replace(path)


def stage(lane,task):
    log = LOG/(lane+".log")
    if not log.exists():
        return "QUEUED",0
    state,seconds = "QUEUED",0
    for line in log.read_text().splitlines():
        parts = line.split()
        if len(parts)<3:
            continue
        if parts[1]=="starting":
            state,seconds = "QUEUED",0
        elif parts[2]==task:
            state = parts[1]
            if state=="START":
                since = datetime.fromisoformat(parts[0])
                seconds = int((datetime.now().astimezone()-since).total_seconds())
                state = "RUNNING"
            elif parts[-1].endswith("s") and parts[-1][:-1].isdigit():
                seconds = int(parts[-1][:-1])
        elif "FAILED GPU smoke" in line:
            state = "BLOCKED"
    if state=="RUNNING":
        with (LOG/(lane+".lock")).open() as handle:
            try:
                fcntl.flock(handle,fcntl.LOCK_SH|fcntl.LOCK_NB)
                state = "INTERRUPTED"
            except BlockingIOError:
                pass
    return state,seconds


def simulation(f,c):
    src = FULL/"simulation"/f/c
    dest = REPORT/"simulation"/f/c
    plan = 12 if c=="pilot" else CFG["replications"]
    ready = sorted(src.glob("rep_*.ready"))
    matched = [p.stem for p in ready if p.with_suffix(".npz").exists()]
    state,elapsed = stage("simulation",f"sim_{f}_{c}")
    if f=="PF01430" and c in ("7","8") and (LOG/f"simulation{c}.log").exists():
        extra = stage(f"simulation{c}",f"sim_{f}_{c}")
        if extra[0] in ("RUNNING","DONE") or state=="QUEUED":
            state,elapsed = extra
    if len(matched)==plan:
        state = "COMPLETE"
    metrics = None
    if matched:
        signature = dest/"included.txt"
        ids = "\n".join(matched)
        if not signature.exists() or signature.read_text()!=ids or not (dest/"summary.csv").exists():
            n = simulation_report(src,dest,plan,f"{f} {c}")
            if n==len(matched):
                signature.write_text(ids)
        metrics = pd.read_csv(dest/"summary.csv").assign(family=f,case=c)
    # The paired report above uses every common checkpoint. Identify any unpaired
    # R exports explicitly so delays and failed PSICOV calls are visible.
    unmatched = [p.stem for p in ready if p.stem not in matched]
    remaining = round((plan-len(matched))*elapsed/len(matched)) if matched and state=="RUNNING" else None
    return dict(family=f,case=c,state=state,R_ready=len(ready),matched=len(matched),
                planned=plan,wall_s=elapsed,projected_remaining_s=remaining,
                waiting_for_psicov=" ".join(unmatched)),metrics


def contact(f):
    src = FULL/"contact"/f
    saved = Path("outputs/contact")/f/"full"
    dest = REPORT/"contact"/f
    dest.mkdir(parents=True,exist_ok=True)
    lines,p,i,j = inputs(f)
    planned = sum(s.count("-")/len(s)<=CFG["max_gap_fraction"] for s in lines)
    status = dict(family=f)
    for key,lane in [("base","baseline"),("cpu","contact"),("esm","gpu")]:
        status[key],status[key+"_s"] = stage(lane,f"{key}_{f}")
    scores,times,predictions = {},{},{}
    results = None
    log = saved/"run.log"
    done = re.search(r"\[([\d.]+)s\] complete",log.read_text()) if log.exists() else None
    if done and (saved/"pairs.csv").exists():
        base = pd.read_csv(saved/"pairs.csv")
        data = p.merge(base,on=["i","j"],how="left",validate="1:1")
        if len(p)!=len(base) or not np.allclose(data.distance_x,data.distance_y) or not (data.contact_x==data.contact_y).all():
            raise ValueError("Contact alignment or label mismatch")
        for m in BASE:
            scores[m],times[m] = data["score_"+m].to_numpy(),float(done[1])
        status["base"] = "COMPLETE"
    status["rows_saved"] = len(list((saved/"checkpoints").glob("row_*.rds")))
    status["rows_planned"] = len(lines[0])-1
    for m in ["MI","PSICOV"]:
        path = src/(m.lower()+".npz")
        if path.exists():
            with np.load(path) as d:
                scores[m],times[m] = d["scores"],float(d["seconds"])
    if "PSICOV" in scores and "MI" in scores:
        status["cpu"] = "COMPLETE"
    count = 0
    if (src/"esm.sqlite").exists():
        db = sqlite3.connect(f"file:{src}/esm.sqlite?mode=ro",uri=True,timeout=15)
        if db.execute("SELECT 1 FROM sqlite_master WHERE name='results'").fetchone():
            count = db.execute("SELECT COUNT(*) FROM results").fetchone()[0]
        if count==planned:
            results,predictions = read_esm(db,lines,dest)
            status["esm"] = "COMPLETE"
        else:
            db.close()
    status.update(esm_rows=count,esm_planned=planned)
    complete = len(scores)==5 and count==planned
    label = "COMPLETE" if complete else "INCOMPLETE"
    status["status"] = label
    if scores or predictions:
        contact_report(dest,f,p,scores,times,results,predictions,False,label)
        return status,pd.read_csv(dest/"auc.csv")
    return status,None


def main():
    REPORT.mkdir(parents=True,exist_ok=True)
    lock = (REPORT/"report.lock").open("w")
    fcntl.flock(lock,fcntl.LOCK_EX)
    for name,jobs,fn in [("simulation",SIM,simulation),("contact",[(f,) for f in PAPER.columns],contact)]:
        rows,frames = [],[]
        for job in jobs:
            try:
                status,metrics = fn(*job)
                rows.append(status)
                if metrics is not None:
                    frames.append(metrics)
            except Exception:
                traceback.print_exc()
                rows.append(dict(family=job[0],case=job[-1],state="REPORT_ERROR"))
        table = pd.DataFrame(rows)
        save(table,REPORT/f"{name}_status.csv")
        print(table.to_string(index=False))
        if frames:
            metrics = pd.concat(frames)
            save(metrics,REPORT/f"{name}_metrics.csv")
            if name=="simulation":
                wide = metrics.pivot(index=["family","case","status","replications","planned"],
                                     columns="method",values="auc_mean")
                save(wide.reset_index(),REPORT/"simulation_auc.csv")
            if name=="contact":
                wide = metrics.pivot(index="method",columns="family",values="auc").reindex(columns=PAPER.columns).astype(object)
                wide.loc["status"] = table.set_index("family").status
                save(wide.reindex(columns=PAPER.columns).reset_index(),REPORT/"table1.csv")
    now = datetime.now().astimezone().isoformat(timespec="seconds")
    (REPORT/"updated.txt").write_text(now+"\n")
    print("Updated",REPORT,now)


if __name__=="__main__":
    main()
    # Publish once, after the producers have exported its final summaries.
    # A matched last replicate can precede the producer's aggregated files.
    bundle = Path("outputs/final")
    if ((bundle/"section52/audit.csv").exists() and not (bundle/"SHA256SUMS").exists()
            and all((FULL/"simulation"/f/c/"roc.pdf").exists() for f,c in SIM)
            and (pd.read_csv(REPORT/"simulation_status.csv").state=="COMPLETE").all()
            and (pd.read_csv(REPORT/"contact_status.csv").status=="COMPLETE").all()):
        import subprocess
        import sys
        subprocess.run([sys.executable,"scripts/finalize.py"],check=True)
