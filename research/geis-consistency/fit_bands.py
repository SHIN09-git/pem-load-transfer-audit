"""Generate candidate spectra on specified support intervals, certified by bands.py."""
import argparse
from functools import lru_cache
import json
import math
import numpy as np

from bands import NAMES, D, confirm, interval
from fit import encode, rays, reference, separate, solve_columns
from spectra import T, RESULTS, read


@lru_cache(maxsize=16)
def mesh(freq,name):
    r = reference(freq)[0]
    a,b = interval(freq,name)
    start,stop = math.ceil(a*D),min(math.floor(b*D),D-1)
    points = np.linspace(float(a),float(b),4097)
    return r,points,rays(points,r),start,stop


def find(scan,name):
    r,test,matrix,start,stop = mesh(scan.freq,name)
    y = np.array(scan.z)/T
    for size in (60,120,240):
        grid = np.unique(np.r_[0.,test[0],np.linspace(test[0],test[-1],size),test[-1]])
        for itr in range(24):
            sol,w = solve_columns(y,r,grid)
            peaks = separate(w,r,test,matrix)
            new = [s for s,v in peaks if v>8.e-9 and np.min(abs(grid-s))>1.e-11]
            if not new or itr>=19:
                for eps in (1.2e-8,4.e-8,9.e-8):
                    record = encode(scan,sol,grid,w,eps)
                    record["p"][1] = [(min(max(s,start),stop) if s else 0,m)
                                       for s,m in record["p"][1]]
                    try:
                        confirm(scan,name,record)
                    except AssertionError:
                        continue
                    return record
            if not new:
                new = [s for s,v in peaks if v>-1.e-7 and np.min(abs(grid-s))>1.e-11]
            if not new:
                break
            grid = np.unique(np.r_[grid,new])
    raise ValueError("no narrow certificate",scan.meta(),name)


def main(names,limit):
    scans = read()
    if limit:
        scans = [scans[i] for i in np.linspace(0,len(scans)-1,min(limit,len(scans)),dtype=int)]
    for name in names:
        records = []
        for j,scan in enumerate(scans,1):
            record = find(scan,name)
            records.append(json.dumps(record,separators=(",",":")))
            if j%200==0 or j==len(scans):
                print(name,j,flush=True)
        if not limit:
            (RESULTS/("support_"+name+".jsonl")).write_bytes(("\n".join(records)+"\n").encode("utf8"))


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--sample",type=int,default=0)
    p.add_argument("--only",choices=NAMES)
    args = p.parse_args()
    main([args.only] if args.only else NAMES,args.sample)
