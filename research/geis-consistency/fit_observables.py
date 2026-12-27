"""Search for endpoint certificates. Recheck with observables.py without SciPy."""
import argparse
from functools import lru_cache
import json
import math

import numpy as np
from scipy.optimize import linprog

from bands import interval
from fit import encode, rays, separate
from observables import DELTA, TARGETS, allowed, check_entry, check_endpoint
from proof import D
from spectra import C, T, RESULTS, read


@lru_cache(None)
def meshes(freq,target):
    r = np.array(freq)/C
    t = interval(freq,"no_slow")[1]
    a = interval(freq,"no_fast")[0]
    regions = {"series":[(0.,1.,False)],"series_cut":[(float(a),1.,False)],
               "slow":[(0.,float(t),False),(float(t),1.,True)]}[target]
    sets = []
    for lo,hi,adjust in regions:
        grid = np.linspace(lo,hi,4097)
        sets.append((grid,rays(grid,r),adjust))
    return r,t,a,sets


def program(y,r,s,metric,sign,edge,slack):
    n = len(y)
    A = np.column_stack([np.r_[np.zeros(len(r)),r],rays(s,r).T])
    cost = np.zeros(A.shape[1])
    if metric=="slow":
        cost[1:] = np.where(s>float(edge),-A[len(r),1:],0.)
    else:
        assert s[0]==0.
        cost[1] = 1.
    rhs = np.r_[y,-y]+DELTA/T-slack
    for solver,tol in [("highs-ds",1.e-9),("highs-ds",1.e-8),("highs-ipm",1.e-9)]:
        result = linprog(sign*cost,np.vstack((A,-A)),rhs,method=solver,
                         options={"dual_feasibility_tolerance":tol,"primal_feasibility_tolerance":tol})
        if result.success:
            d = result.ineqlin.marginals
            return result.x,d[:n]-d[n:]
    return None


def endpoint(scan,target,sign):
    r,t,a,sets = meshes(scan.freq,target)
    y = np.array(scan.z)/T
    for size,slack in [(96,2.e-8),(220,1.e-7),(600,2.e-9),(1000,2.5e-9)]:
        s = np.linspace(float(a) if target=="series_cut" else 0.,1.,size)
        if target=="slow":
            s = np.r_[s,math.floor(t*D)/D,math.ceil(t*D)/D]
        grid = np.unique(np.r_[0.,s])
        for _ in range(28):
            result = program(y,r,grid,target,sign,t,slack)
            if result is None:
                break
            x,w = result
            peaks = []
            for points,matrix,adjust in sets:
                u = w.copy()
                if adjust:
                    u[len(r)] += sign
                peaks.extend(separate(u,r,points,matrix,all_peaks=np.linalg.norm(u,1)>10))
            extra = [z for z,v in peaks if v>1.5e-8 and np.min(abs(grid-z))>1.e-11]
            if not extra:
                for eps in (3.e-8,1.e-7,4.e-7):
                    item = encode(scan,np.r_[x,0],grid,w,eps)
                    if target=="series_cut":
                        item["p"][1] = [[max(j,math.ceil(a*D)) if j else 0,m] for j,m in item["p"][1]]
                    copy = dict(p=item["p"],w=item["w"])
                    try:
                        check_endpoint(scan,target,sign,copy)
                        return copy
                    except AssertionError:
                        pass
                extra = [z for z,v in peaks if v>=-1.e-7 and np.min(abs(grid-z))>1.e-11]
            if not extra:
                break
            grid = np.unique(np.r_[grid,extra])
    raise ValueError("could not certify endpoint",scan.meta(),target,sign)


def main(targets,limit):
    scans = read()
    free = [json.loads(line) for line in (RESULTS/"witnesses.jsonl").read_text("utf8").splitlines()]
    original = {(w["mea"],w["segment"]):w["p"] for w in free}
    for target in targets:
        items = allowed(scans,target)
        if limit:
            items = [items[i] for i in np.linspace(0,len(items)-1,min(limit,len(items)),dtype=int)]
        lines = []
        for i,scan in enumerate(items,1):
            record = scan.meta()
            if target=="series":
                ell,atoms = original[scan.mea,scan.segment]
                record["zero"] = [ell,[[max(s,1),m] for s,m in atoms]]
            else:
                record["min"] = endpoint(scan,target,1)
            record["max"] = endpoint(scan,target,-1)
            stats = check_entry(scan,target,record)
            lines.append(json.dumps(record,separators=(",",":")))
            if i%100==0 or i==len(items):
                print(target,i,stats,flush=True)
        if not limit:
            (RESULTS/("observable_"+target+".jsonl")).write_bytes(("\n".join(lines)+"\n").encode("utf8"))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--sample",type=int,default=0)
    p.add_argument("--only",choices=TARGETS)
    args = p.parse_args()
    main([args.only] if args.only else TARGETS,args.sample)
