"""Partial identification of slow loss and series resistance at a fixed tolerance."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
import json

from bands import interval, restricted
from proof import D, bernstein, fmt, positive, upper
from spectra import C, RESULTS, T, read, save

DELTA = T//10                    # one tenth of a milliohm
TARGETS = ("slow","series","series_cut")


def floor(q):
    return q.numerator//q.denominator


def ceil(q):
    return -floor(-q)


def crossing(scan):
    """Enclose the straight-line real-axis intercept of the printed data."""
    n = len(scan.freq)
    x,y = scan.z[:n],scan.z[n:]
    idx = [i for i in range(n-1) if y[i]*y[i+1]<0]
    if len(idx)!=1:
        return None
    i = idx[0]
    assert y[i]<-1 and y[i+1]>1
    values = []
    for a,b,c,d in product(*[(v-1,v+1) for v in (x[i],y[i],x[i+1],y[i+1])]):
        values.append(Q(a*d-c*b,d-b))
    return floor(min(values)),ceil(max(values))


def allowed(scans,target):
    if target=="series_cut":
        with (RESULTS/"bands.csv").open(encoding="utf8",newline="") as f:
            data = [r for r in csv.DictReader(f) if r["support"]=="no_fast"]
    else:
        with (RESULTS/"distances.csv").open(encoding="utf8",newline="") as f:
            data = list(csv.DictReader(f))
    selected = []
    for s,r in zip(scans,data,strict=True):
        assert all(str(v)==r[k] for k,v in s.meta().items())
        if Q(r["upper_mohm"])*T<DELTA:
            selected.append(s)
        else:
            assert Q(r["lower_mohm"])*T>DELTA
    return selected


def value(scan,target,p):
    """Exact observable in Cartesian impedance ticks."""
    atoms = p[1]
    if target=="slow":
        edge = interval(scan.freq,"no_slow")[1]
        k = scan.freq[0]
        return sum((Q(T*m*k*s*C,(C*(D-s))**2+(k*s)**2)
                    for s,m in atoms if s>D*edge),Q(0))
    if target=="series_cut":
        low = interval(scan.freq,"no_fast")[0]
        assert all(s==0 or s>=D*low for s,m in atoms)
    return Q(sum(T*m for s,m in atoms if s==0),D)


def conditions(freq,target,sign,w):
    assert sign in (1,-1) and target in TARGETS
    n = len(freq)
    assert len(w)==2*n and all(type(x) is int for x in w)
    assert sum(a*k for a,k in zip(w[n:],freq,strict=True))<=0
    # w.G <= sign*cost at each pole, plus the two separate series directions.
    if target=="slow":
        assert sum(w[:n])<=0
        mid = interval(freq,"no_slow")[1]
        u = list(w)
        u[n] += sign*D
        return [(w,Q(0),mid),(u,mid,Q(1))]
    assert sum(w[:n])<=sign*D
    start = Q(0) if target=="series" else interval(freq,"no_fast")[0]
    return [(w,start,Q(1))]


def check_endpoint(scan,target,sign,item):
    p,w = item["p"],item["w"]
    assert upper(scan,p)<=DELTA
    score = value(scan,target,p)
    for a,lo,hi in conditions(scan.freq,target,sign,w):
        assert positive(restricted(bernstein(scan.freq,a),lo,hi))
    # w is stored in multiples of 1/D. Charge one extra tick per component
    # for polar conversion. This is a lower bound on sign*observable.
    bound = (sum(i*j for i,j in zip(w,scan.z,strict=True))
             -(DELTA+1)*sum(map(abs,w)))//D
    assert 0<=sign*score-bound<=100_000, (sign,score,bound)
    if sign==1:
        return max(0,bound),ceil(score)
    return floor(score),-bound


def check_entry(scan,target,entry):
    assert all(entry[k]==v for k,v in scan.meta().items())
    if target=="series":
        assert upper(scan,entry["zero"])<=DELTA
        assert value(scan,"series",entry["zero"])==0
        a,b = 0,0
    else:
        a,b = check_endpoint(scan,target,1,entry["min"])
    c,d = check_endpoint(scan,target,-1,entry["max"])
    assert a<=b<=c<=d
    row = dict(**scan.meta(),target=target,minimum_lb=fmt(a),minimum_ub=fmt(b),
               maximum_lb=fmt(c),maximum_ub=fmt(d))
    if target=="slow":
        return row
    hit = crossing(scan)
    if hit:
        v,z = hit
        category = ("above" if v>d else "below" if z<a else
                    "inside" if b<=v<=z<=c else "undecided")
        row.update(intercept_lb=fmt(v),intercept_ub=fmt(z),relation=category)
    else:
        row.update(intercept_lb="",intercept_ub="",relation="no_unique_crossing")
    return row


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true")
    args = p.parse_args()
    scans = read()
    for target in TARGETS:
        selected = allowed(scans,target)
        entries = (RESULTS/("observable_"+target+".jsonl")).read_text("utf8").splitlines()
        rows = [check_entry(s,target,json.loads(r)) for s,r in zip(selected,entries,strict=True)]
        save(target,rows,not args.write)
        print(target,len(rows),"spectra verified")
