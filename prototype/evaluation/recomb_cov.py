"""iHH12 standardised with the local recombination rate as a covariate
(research.md 3.15), on the stored runs of `make eval-rmaps` (houki without a
map). Python only.

The score of a locus is iHH12 x [sqrt(marker density)] x rate_w^a, the rate
being the mean of the replicate's true map within w bp on each side (floored
at 0.05 cM/Mb), standardised over all loci of the genome's null; a = 1 is
integration over genetic distance with the map smoothed over the window,
a = 0.5 with the density factor is the square-root law of research.md 3.13 in genetic
units. Printed per sample size: the share of each map's neutral regions
above the genome's 1% threshold, and the power of its sweeps (mean of
seven), as recomb.py's "genome" reference.

    python -I prototype/evaluation/recomb_cov.py [bench/results/p3]
"""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

from evaluation import metrics as M  # noqa: E402
from evaluation import recomb as RC  # noqa: E402
from evaluation import scenarios as S  # noqa: E402

root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "bench/results/p3")
VARS=[("ihh12",0,0,0),("dens",1,0,0)]+[(f"dens*r{w//1000}k^{a}",1,w,a) for w in (150_000,500_000,1_000_000) for a in (0.5,1.0)]+[("r500k^1",0,500_000,1.0),("r500k^0.5",0,500_000,0.5)]
FLOOR=0.05e-8
def variants(sc, d, reps):
    off=d["offsets"]; pos=d["pos"].astype(np.int64); base=d["score"].astype(np.float64)
    dens=RC.with_density(d)["score"]/np.where(base>0,base,1)
    L=S.LENGTH+2*sc.flank
    rates={}
    for w in (150_000,500_000,1_000_000):
        r=np.empty(len(pos))
        for i,rep in enumerate(reps):
            sl=slice(off[i],off[i+1]); x=pos[sl]-1+sc.flank
            rm=S.rate_map(sc,int(rep))
            if rm is None: r[sl]=S.RECOMBINATION
            else:
                hi=np.clip(x+w,0,L); lo=np.clip(x-w,0,L)
                r[sl]=(rm.get_cumulative_mass(hi)-rm.get_cumulative_mass(lo))/(hi-lo)
        rates[w]=np.maximum(r,FLOOR)
    out={}
    for name,usedens,w,a in VARS:
        v=base.copy()
        if usedens: v*=dens
        if w: v*=rates[w]**a
        out[name]=v
    for w in rates: out[f"rate{w}"]=rates[w]
    return out
def load(sc):
    data=M.load(root, sc.name, stats=("ihh12",))
    return variants(sc, data["ihh12"], data["reps"]), data["ihh12"]
def region(d, v, mu, sd):
    z=(v-mu)/sd
    return M.replicate_scores("ihh12", d, z)["frac2@250kb"]
def one(n):
    scs=[sc for sc in S.rmap_grid() if sc.n_hap==n]
    nulls={sc.rmap:load(sc) for sc in scs if sc.is_neutral}
    res={}
    for name,*_ in VARS:
        ref={}
        for g in ("u","d"):
            v,d=nulls[g]; mu,sd=v[name].mean(),v[name].std(ddof=1)
            rs=region(d,v[name],mu,sd); ref[g]=(mu,sd,np.quantile(rs,0.99))
        for m,(v,d) in nulls.items():
            mu,sd,t=ref[RC.GENOME[m]]
            res[(name,m,"fpr")]=np.mean(region(d,v[name],mu,sd)>t)
        res[(name,"ref")]=ref
    pw={}
    for sc in scs:
        if sc.is_neutral: continue
        v,d=load(sc)
        for name,*_ in VARS:
            mu,sd,t=res[(name,"ref")][RC.GENOME[sc.rmap]]
            pw.setdefault((name,sc.rmap),[]).append(np.mean(region(d,v[name],mu,sd)>t))
    return n,res,pw
if __name__=="__main__":
    with ProcessPoolExecutor(2) as ex:
        for n,res,pw in ex.map(one,(100,1000)):
            print(f"== n {n}: FPR at genome 1% | power (genome null, mean of 7)")
            print("variant".ljust(18)+"  ".join(f"{m:>6}" for m in ("cold","hot","dlo","dmid","dhi"))+"   |  "+"  ".join(f"{m:>5}" for m in ("u","cold","hot","dlo","dmid","dhi")))
            for name,*_ in VARS:
                print(name.ljust(18)+"  ".join(f"{res[(name,m,'fpr')]:6.3f}" for m in ("cold","hot","dlo","dmid","dhi"))+"   |  "+"  ".join(f"{np.mean(pw[(name,m)]):5.2f}" for m in ("u","cold","hot","dlo","dmid","dhi")))
