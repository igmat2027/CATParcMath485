"""Numerical audit of PSICOV v2.4 raw contact output on a small fixture."""
from pathlib import Path
import json
import os
import subprocess
import tempfile
import numpy as np

source = Path(os.environ.get("PSICOV_SOURCE", "~/software/psicov/src/psicov2.c")).expanduser()
args = json.loads(Path("configs/extended.json").read_text())["psicov"]
marker = "/* Calculate background corrected scores using average product correction */"
code = source.read_text()
if code.count(marker) != 1:
    raise RuntimeError("Expected PSICOV v2.4 scoring point")
# Observe the converged matrix before PSICOV collapses each block to a scalar.
probe = """
FILE *audit = fopen("check.bin","wb");
if (!audit) return 2;
for (int row=0; row<ndim; ++row)
    if (fwrite(wwi[row],sizeof(double),ndim,audit) != ndim) return 3;
if (fclose(audit)) return 4;
"""
with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    weighting = "if (wtsum < MINEFSEQS"
    if code.count(weighting)!=1:
        raise RuntimeError("Expected PSICOV weight check")
    code = code.replace(weighting, 'if (wtsum != nseqs) return 11;\n    '+weighting)
    (root/"probe.c").write_text(code.replace(marker,probe+marker))
    subprocess.run(["gcc","-m64","-Ofast","-march=native","-fopenmp","probe.c","-lm","-o","probe"],
                   cwd=root, check=True)
    lines = Path("data/PF00502.txt").read_text().splitlines()
    n = 10
    (root/"demo.txt").write_text("".join(line[:n]+"\n" for line in lines[:500]))
    def run(binary):
        return subprocess.check_output([binary,*args,"demo.txt"],cwd=root,text=True)
    output = run("./probe")
    if output != run("psicov"):
        raise RuntimeError("Probe differs from installed PSICOV")
    precision = np.fromfile(root/"check.bin",dtype=np.float64).reshape(n*21,n*21)
    np.testing.assert_allclose(precision,precision.T,rtol=0,atol=1e-10)
    np.linalg.cholesky(precision)
    blocks = precision.reshape(n,21,n,21)[:,:20,:,:20]
    values = np.abs(blocks).sum(axis=(1,3))
    observed = np.zeros((n,n))
    for line in output.splitlines():
        i,j,_,_,score = line.split()
        observed[int(i)-1,int(j)-1] = float(score)
    np.testing.assert_allclose(observed,np.triu(values,1),rtol=0,atol=5.01e-7)
    print(precision.shape, "max raw contact error",abs(observed-np.triu(values,1)).max())
