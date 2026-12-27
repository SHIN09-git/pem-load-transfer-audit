"""Find small primal/dual gaps. All scientific bounds are recomputed by proof.py."""
import argparse
from functools import lru_cache
import json

import numpy as np
from scipy.optimize import linprog, minimize_scalar

from proof import D, lower, upper
from spectra import C,T,RESULTS,read


def rays(s,r):
    """Rows are G(s), rescaled Debye generators including both endpoint limits."""
    t = 1.-s[:,None]
    x = s[:,None]*r[None,:]
    d = t*t+x*x
    return np.column_stack((t/d,-x/d))


@lru_cache(maxsize=4)
def reference(freq):
    r = np.array(freq)/C
    test = np.linspace(0.,1.,4097)
    return r,test,rays(test,r)


def solve_columns(y,r,grid):
    n = len(y)
    cols = np.column_stack([np.r_[np.zeros(len(r)),r],rays(grid,r).T])
    A = np.column_stack((np.vstack((cols,-cols)),-np.ones(2*n)))
    c = np.zeros(A.shape[1])
    c[-1] = 1.
    for method,tol in [("highs-ds",1.e-9),("highs-ds",1.e-8),("highs-ipm",1.e-9)]:
        result = linprog(c,A,np.r_[y,-y],method=method,
                         options={"dual_feasibility_tolerance":tol,"primal_feasibility_tolerance":tol})
        if result.success:
            break
    if not result.success:
        raise RuntimeError(result.message)
    v = result.ineqlin.marginals
    return result.x,v[:n]-v[n:]


def separate(w,r,test,matrix,all_peaks=False):
    n = len(r)
    def objective(s):
        t = 1.-s
        x = r*s
        return ((w[n:]*x-w[:n]*t)/(t*t+x*x)).sum()
    val = matrix@w
    idx = np.flatnonzero((val[1:-1]>=val[:-2])&(val[1:-1]>val[2:])&(val[1:-1]>-1.e-4))+1
    if all_peaks:
        # A large supporting vector can have sharp interior peaks even if
        # every point of the coarse mesh is far below zero.
        idx = np.flatnonzero((val[1:-1]>=val[:-2])&(val[1:-1]>val[2:]))+1
        idx = np.unique(np.r_[1,idx,len(test)-2])
    peaks = []
    for j in idx:
        res = minimize_scalar(objective,bounds=(test[j-1],test[j+1]),method="bounded",
                              options={"xatol":1.e-13})
        peaks.append((res.x,-res.fun))
    return peaks


def encode(scan,x,grid,w,tol):
    weights = {}
    for s,z in zip(grid,x[1:-1],strict=True):
        v = round(float(max(0.,z))*D)
        if v:
            j = min(D-1,round(float(s)*D))
            weights[j] = weights.get(j,0)+v
    p = [round(float(max(x[0],0.))*D),sorted(weights.items())]
    # An interior perturbation. Its validity is decided by integer checks only.
    k = len(scan.freq)
    a = [round(float(v)*D) for v in w]
    step = max(1,int(np.ceil(D*tol)))
    a[0] -= 2*step
    a[k] += 2*step
    a[-1] -= step
    return dict(**scan.meta(),p=p,w=a)


def find(scan,width=10_000):
    r,test,matrix = reference(scan.freq)
    y = np.array(scan.z)/T
    for size in (81,161,321):
        x = np.geomspace(1.e-4,1.e4,size)
        grid = np.r_[0.,x/(1+x),1.]
        for itr in range(32):
            sol,w = solve_columns(y,r,grid)
            peaks = separate(w,r,test,matrix)
            additions = [s for s,v in peaks if v>8.e-9 and np.min(abs(grid-s))>1.e-11]
            if not additions or itr>=19:
                for eps in (1.2e-8,4.e-8,9.e-8):
                    record = encode(scan,sol,grid,w,eps)
                    try:
                        a,nodes = lower(scan,record["w"])
                    except AssertionError:
                        continue
                    b = upper(scan,record["p"])
                    if 0<=b-a<=width:
                        return record, (itr+1,a,b,nodes)
            if not additions:
                additions = [s for s,v in peaks if v>-1.e-7 and np.min(abs(grid-s))>1.e-11]
            if not additions:
                break
            grid = np.unique(np.r_[grid,additions])
    raise ValueError("could not certify",scan.meta())


def main(count):
    items = read()
    if count:
        items = [items[i] for i in np.linspace(0,len(items)-1,min(count,len(items)),dtype=int)]
    records = []
    sizes = []
    for j,scan in enumerate(items,1):
        witness,stats = find(scan)
        records.append(json.dumps(witness,separators=(",",":")))
        sizes.append(stats)
        if count or j%50==0:
            print(j,scan.mea,scan.phase,scan.cycle,*stats,flush=True)
    arr = np.asarray(sizes)
    print("Max width, iterations and sign-test nodes",np.max(arr[:,2]-arr[:,1]),
          arr[:,0].max(),arr[:,3].max())
    if not count:
        RESULTS.mkdir(exist_ok=True)
        (RESULTS/"witnesses.jsonl").write_bytes(("\n".join(records)+"\n").encode("utf8"))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--sample",type=int,default=0)
    main(p.parse_args().sample)
