"""Standard-library certificates on restricted relaxation-time supports."""
import argparse
import csv
from decimal import Decimal as F
from fractions import Fraction as Q
from functools import lru_cache
import json
from statistics import median

from proof import D, bernstein, fmt, positive, upper
from spectra import C, RESULTS, read, save

NAMES = ("no_slow","no_fast","inside","decade")


@lru_cache(None)
def interval(freq,name):
    """Return compact s coordinates. The separate R term is always available."""
    lower,upper = Q(C,C+freq[-1]),Q(C,C+freq[0])
    if name == "no_slow":
        return Q(0),upper
    if name == "no_fast":
        return lower,Q(1)
    if name == "inside":
        return lower,upper
    if name == "decade":
        return Q(C,C+10*freq[-1]),Q(10*C,10*C+freq[0])
    raise KeyError(name)


def cut(c,s):
    """The two sets of Bernstein coefficients after a rational cut, rounded down."""
    a,b = s.numerator,s.denominator
    assert 0<a<b
    left,right = [c[0]],[c[-1]]
    for _ in range(len(c)-1):
        c = [((b-a)*x+a*y)//b for x,y in zip(c,c[1:])]
        left.append(c[0])
        right.append(c[-1])
    return left,right[::-1]


def restricted(c,lo,hi):
    assert 0<=lo<hi<=1
    if hi<1:
        c = cut(c,hi)[0]
    if lo>0:
        c = cut(c,lo/hi)[1]
    return c


def polar(freq,w,lo,hi):
    n = len(freq)
    assert len(w)==2*n
    assert sum(w[:n])<=0
    assert sum(k*v for k,v in zip(freq,w[n:],strict=True))<=0
    count = positive(restricted(bernstein(freq,w),lo,hi))
    assert count>0,"restricted polynomial not certified"
    return count


def confirm(scan,name,entry):
    assert all(entry[k]==v for k,v in scan.meta().items())
    lo,hi = interval(scan.freq,name)
    assert all(s==0 or lo*D<=s<=hi*D for s,m in entry["p"][1])
    w = entry["w"]
    count = polar(scan.freq,w,lo,hi)
    den = sum(map(abs,w))
    lb = max(0,sum(a*b for a,b in zip(w,scan.z,strict=True))//den-1)
    ub = upper(scan,entry["p"])
    assert 0<=ub-lb<=10_000
    return dict(**scan.meta(),support=name,lower_mohm=fmt(lb),upper_mohm=fmt(ub),nodes=count)


def outputs(scans):
    with (RESULTS/"distances.csv").open(encoding="utf8",newline="") as f:
        original = list(csv.DictReader(f))
    rows,summary = [],[]
    for name in NAMES:
        entries = (RESULTS/("support_"+name+".jsonl")).read_text("utf8").splitlines()
        block = []
        for scan,entry,base in zip(scans,entries,original,strict=True):
            assert all(base[k]==str(v) for k,v in scan.meta().items())
            rec = confirm(scan,name,json.loads(entry))
            a,b = F(rec["lower_mohm"]),F(rec["upper_mohm"])
            x,y = F(base["lower_mohm"]),F(base["upper_mohm"])
            assert b>=x
            rec.update(increase_lb=max(F(0),a-y),increase_ub=b-x)
            block.append(rec)
        rows.extend(block)
        for mea in ("all","PtC","PtBlack","PtNano","Reference"):
            for phase in ("both","GEIS_12A","GEIS_1A"):
                g = [r for r in block if (mea=="all" or r["mea"]==mea) and
                     (phase=="both" or r["phase"]==phase)]
                a = [F(r["lower_mohm"]) for r in g]
                b = [F(r["upper_mohm"]) for r in g]
                lower = [r["increase_lb"] for r in g]
                upper = [r["increase_ub"] for r in g]
                stat = dict(support=name,mea=mea,phase=phase,scans=len(g),median_lb=median(a),
                            median_ub=median(b),median_rise_lb=median(lower),median_rise_ub=median(upper))
                for cut in (".001",".01",".05",".1"):
                    t = F(cut)
                    tag = str(int(t*1000))+"uohm"
                    stat["rise_above_"+tag] = sum(v>t for v in lower)
                    stat["rise_unclear_"+tag] = sum(i<=t<j for i,j in zip(lower,upper,strict=True))
                stat["within_100uohm"] = sum(v<=F(".1") for v in b)
                stat["unclear_100uohm"] = sum(i<=F(".1")<j for i,j in zip(a,b,strict=True))
                summary.append(stat)
    return rows,summary


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write",action="store_true")
    args = p.parse_args()
    table,stats = outputs(read())
    save("bands",table,not args.write)
    save("band_summary",stats,not args.write)
    print("Verified",len(table),"restricted certificates.")
    for r in stats:
        if r["mea"]=="all":
            print(r["support"],r["phase"],r["median_lb"],r["median_ub"],r["rise_above_10uohm"],
                  r["rise_unclear_10uohm"],r["within_100uohm"],r["unclear_100uohm"])
