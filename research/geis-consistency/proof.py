"""Primal and dual certificates over all positive relaxation times, no optimizer."""
import argparse
from functools import lru_cache
import json
from math import comb, lcm

from spectra import C, T, RESULTS, read, save

D = 10**12     # denominator for s, atom amplitudes and inductive scale


@lru_cache(maxsize=16)
def basis(freq):
    """Integer even and odd coefficients for all dual basis polynomials."""
    n = len(freq)
    degree = 2*n-1
    factor = lcm(*(comb(degree,j) for j in range(degree+1)))
    normal = [factor//comb(degree,j) for j in range(degree+1)]
    even,odd = [],[]
    for i,k in enumerate(freq):
        poly = [1]
        for j,z in enumerate(freq):
            if j!=i:
                poly = [a*C*C+b*z*z for a,b in zip(poly+[0],[0]+poly,strict=True)]
        even.append([-v*C*normal[2*j] for j,v in enumerate(poly)])
        odd.append([v*k*normal[2*j+1] for j,v in enumerate(poly)])
    return tuple(zip(*even)),tuple(zip(*odd))


def bernstein(freq,w):
    n = len(freq)
    assert len(w)==2*n and all(type(v) is int for v in w)
    even,odd = basis(freq)
    a,b = w[:n],w[n:]
    out = []
    for u,v in zip(even,odd,strict=True):
        out.append(sum(i*j for i,j in zip(u,a,strict=True)))
        out.append(sum(i*j for i,j in zip(v,b,strict=True)))
    return out


def split(coeff):
    """Half-interval Bernstein controls rounded toward minus infinity."""
    left,right = [coeff[0]],[coeff[-1]]
    for level in range(1,len(coeff)):
        coeff = [a+b for a,b in zip(coeff,coeff[1:])]
        left.append(coeff[0]>>level)
        right.append(coeff[-1]>>level)
    return left,right[::-1]


def positive(coeff,max_depth=30):
    # Discard low bits once, rounding down even for negative integers.
    shift = max(0,max(abs(z).bit_length() for z in coeff)-220)
    stack = [([z>>shift for z in coeff],0)]
    count = 0
    while stack:
        c,depth = stack.pop()
        count += 1
        if min(c)>=0:
            continue
        if min(c[0],c[-1])<0 or depth==max_depth:
            return 0
        x,y = split(c)
        stack.extend([(x,depth+1),(y,depth+1)])
    return count


def upper(scan,primal):
    """Enclose the component residuals by integer division, with one tick input guard."""
    ell,atoms = primal
    assert type(ell) is int and ell>=0
    assert all(type(s) is int and 0<=s<D and type(m) is int and m>0 for s,m in atoms)
    n = len(scan.freq)
    limit = 0
    for i,k in enumerate(scan.freq):
        # Sum each term on a finer 1/(1000*T) mOhm grid. Each floor loses <1.
        scale = 1000*T
        re,im = 0,ell*k*scale//(D*C)
        for s,m in atoms:
            t = D-s
            base = (C*t)**2+(k*s)**2
            re += (m*t*C*C*scale)//base
            im += (-m*k*s*C*scale)//base
        for value,idx in ((re,i),(im,i+n)):
            r = value-1000*scan.z[idx]
            limit = max(limit,abs(r),abs(r+len(atoms)+1))
    return (limit+999)//1000 + 1


def lower(scan,w):
    n = len(scan.freq)
    assert sum(k*v for k,v in zip(scan.freq,w[n:],strict=True))<=0
    nodes = positive(bernstein(scan.freq,w))
    assert nodes>0,"failed continuous dual sign certificate"
    scale = sum(map(abs,w))
    assert scale>0
    value = sum(v*z for v,z in zip(w,scan.z,strict=True))//scale
    return max(0,value-1),nodes


def fmt(ticks):
    return f"{ticks//T}.{ticks%T:09d}"


def check(scan,entry):
    assert all(entry[k]==v for k,v in scan.meta().items())
    a,nodes = lower(scan,entry["w"])
    b = upper(scan,entry["p"])
    assert a<=b
    return dict(**scan.meta(),lower_mohm=fmt(a),upper_mohm=fmt(b),
                width_mohm=fmt(b-a),atoms=len(entry["p"][1]),nodes=nodes)


def main(write):
    scans = read()
    records = [json.loads(s) for s in (RESULTS/"witnesses.jsonl").read_text("utf8").splitlines()]
    table = [check(s,r) for s,r in zip(scans,records,strict=True)]
    save("distances",table,not write)
    print("Continuous certificates:",len(table),"max width",max(r["width_mohm"] for r in table),"mOhm")
    for cut in (.01,.025,.05,.1,.2,.25,.5,1.0,2.0):
        above = sum(float(r["lower_mohm"])>cut for r in table)
        within = sum(float(r["upper_mohm"])<=cut for r in table)
        print(cut,"mOhm: above",above,"within",within,"unresolved",len(table)-above-within)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true")
    main(p.parse_args().write)
