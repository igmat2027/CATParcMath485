"""Independent Section 5.1 cache producers. Run using queue.sh."""
import argparse
from pathlib import Path
import shutil
from time import perf_counter
import numpy as np
import pandas as pd
from extended import (CFG, PAPER, manifest, save_npz, psicov, mutual_information,
                      load_esm, esm_contacts, map_contacts, require)


def inputs(f):
    lines = Path(f"data/{f}.txt").read_text().splitlines()
    n = len(lines[0])
    require(all(len(s)==n for s in lines),"Nonrectangular alignment")
    pairs = pd.read_csv(f"data/distance_{f}.csv",names=["i","j","distance"])
    pairs[["i","j"]] += 1
    require(len(pairs)==n*(n-1)//2 and not pairs.duplicated(["i","j"]).any()
            and ((pairs.i>=1)&(pairs.j>pairs.i)&(pairs.j<=n)).all(),"Pair mapping")
    pairs["contact"] = pairs.distance<=4.5
    return lines,pairs,pairs.i.to_numpy()-1,pairs.j.to_numpy()-1


def smoke_gpu():
    import torch
    require(torch.cuda.is_available(),"No GPU, refusing full ESM inference")
    print(torch.cuda.get_device_name(),torch.cuda.mem_get_info(),flush=True)
    start = perf_counter()
    with torch.serialization.safe_globals([argparse.Namespace]):
        model,convert,device = load_esm(False)
    require(device=="cuda" and next(model.parameters()).is_cuda,"CUDA model required")
    # Exercise the longest evaluated alignment before starting the GPU queue.
    lines,p,i,j = inputs("PF01430")
    s = min(lines,key=lambda line:line.count("-"))
    seq = s.replace("-","")
    tokens = convert([("smoke",seq)])[2].to(device)
    with torch.inference_mode():
        matrix = model.predict_contacts(tokens)[0]
    require(matrix.is_cuda and matrix.shape==(len(seq),len(seq)),"GPU contact prediction failed")
    scores = map_contacts(s,matrix.cpu().numpy(),i,j)
    require(np.isfinite(scores).sum()==len(seq)*(len(seq)-1)//2 and
            np.nanmin(scores)>=0 and np.nanmax(scores)<=1 and np.nanstd(scores)>0,"Bad smoke scores")
    print("PASS",CFG["contact_checkpoint"],device,tuple(matrix.shape),
          "peak allocated MiB",round(torch.cuda.max_memory_allocated()/2**20),
          "seconds",round(perf_counter()-start,2))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stage",choices=["cpu","gpu","smoke-gpu"])
    parser.add_argument("family",nargs="?",choices=PAPER.columns)
    args = parser.parse_args()
    if args.stage=="smoke-gpu":
        return smoke_gpu()
    f = args.family
    lines,p,i,j = inputs(f)
    msa = Path(f"data/{f}.txt")
    files = [msa,f"data/distance_{f}.csv","scripts/extended.py"]
    out = Path("outputs/extended/full/contact",f)
    if args.stage=="cpu":
        manifest(out/"cpu",files+[shutil.which("psicov")])
        cache = out/"mi.npz"
        if not cache.exists():
            start = perf_counter()
            values = mutual_information(lines,i,j)
            save_npz(cache,scores=values,seconds=perf_counter()-start)
        print("MI ready. Starting PSICOV",f,len(p),"pairs")
        scores,seconds = psicov(msa,p,out/"psicov.npz")
        print("PSICOV",len(scores),"pairs",seconds,"seconds")
    else:
        import torch
        require(torch.cuda.is_available(),"No CUDA, aborting")
        directory = Path(torch.hub.get_dir())/"checkpoints"
        files.extend(directory/(CFG["contact_checkpoint"]+suffix)
                     for suffix in (".pt","-contact-regression.pt"))
        manifest(out/"gpu",files)
        with torch.serialization.safe_globals([argparse.Namespace]):
            esm_contacts(out,lines,i,j,p.contact.to_numpy(),False)


if __name__=="__main__":
    main()
