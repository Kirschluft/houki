"""Corrections for the recombination rate, second part (research.md 3.15): iHH12 on a
genome with the pedigree map's rate variation (the null on any deCODE
segment), judged for every map including the synthetic cold stretch and
hotspot. Methods: none; the density law of research.md 3.13; density x sqrt(rate within
150 kb) (recomb_cov.py); and a rate-matched null: iHH12 x sqrt(density)
standardised within 20 quantile bins of the local rate (within 150 kb,
500 kb, 1 Mb), fitted on the genome's null.

    python -I prototype/evaluation/recomb_bins.py [ROOT]   (default bench/results/p3)
"""
import pathlib
import sys

import numpy as np

sys.argv = sys.argv[:2]  # recomb_cov reads its root from argv[1]
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
import recomb_cov as C  # noqa: E402
from evaluation import scenarios as S, metrics as M
from concurrent.futures import ProcessPoolExecutor
NB=20
METH=[("none",None),("dens",None),("dens*r150k^0.5",None),("bins150k",150_000),("bins500k",500_000),("bins1000k",1_000_000)]
def fit(name,w,v):
    if w is None:
        x=v[name]; return ("g",x.mean(),x.std(ddof=1))
    r=v[f"rate{w}"]; x=v["dens"]
    edges=np.quantile(r,np.linspace(0,1,NB+1))[1:-1]
    k=np.searchsorted(edges,r,"right")
    mu=np.array([x[k==b].mean() for b in range(NB)]); sd=np.array([x[k==b].std(ddof=1) for b in range(NB)])
    return ("b",edges,mu,sd,w)
def z(f,name,v):
    if f[0]=="g": return (v[name]-f[1])/f[2]
    _,edges,mu,sd,w=f; k=np.searchsorted(edges,v[f"rate{w}"],"right")
    return (v["dens"]-mu[k])/sd[k]
def reg(d,zz): return M.replicate_scores("ihh12",d,zz)["frac2@250kb"]
def one(n):
    scs=[sc for sc in S.rmap_grid() if sc.n_hap==n and sc.rmap!="u"]
    nulls={sc.rmap:C.load(sc) for sc in scs if sc.is_neutral}
    for v,_ in nulls.values(): v["none"]=v["ihh12"]
    fits={}; res={}
    for name,w in METH:
        v,d=nulls["d"]; f=fit(name,w,v); t=np.quantile(reg(d,z(f,name,v)),0.99); fits[name]=(f,t)
        for m,(v,d) in nulls.items(): res[(name,m)]=np.mean(reg(d,z(f,name,v))>t)
    pw={}
    for sc in scs:
        if sc.is_neutral: continue
        v,d=C.load(sc); v["none"]=v["ihh12"]
        for name,w in METH:
            f,t=fits[name]; pw.setdefault((name,sc.rmap),[]).append(np.mean(reg(d,z(f,name,v))>t))
    return n,res,pw
if __name__=="__main__":
    ms=("cold","hot","dlo","dmid","dhi")
    with ProcessPoolExecutor(2) as ex:
        for n,res,pw in ex.map(one,(100,1000)):
            print(f"== n {n}, genome = deCODE any segment: FPR | power (mean of 7)")
            print("method".ljust(18)+"  ".join(f"{m:>6}" for m in ms)+"   |  "+"  ".join(f"{m:>5}" for m in ms))
            for name,_ in METH:
                print(name.ljust(18)+"  ".join(f"{res[(name,m)]:6.3f}" for m in ms)+"   |  "+"  ".join(f"{np.mean(pw[(name,m)]):5.2f}" for m in ms))
