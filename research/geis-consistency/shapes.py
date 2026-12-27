"""Grid-free necessary inequalities for a positive RC mixture with series R and L."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd, lcm, prod
from statistics import median

from spectra import T, read, save


@lru_cache(None)
def inequalities(f):
    # Coefficients w of component inequalities w.z >= 0.
    x = [k*k for k in f]
    n = len(f)
    rules = []
    for m in range(1,n):
        for start in range(n-m):
            cols = list(range(start,start+m+1))
            div = [prod(x[j]-x[i] for i in cols if i!=j) for j in cols]
            for case,parity,min_order,part in [
                    ("real",m,1,0),("scaled_real",m+1,1,0),
                    ("imag_over_f",m+1,1,n),("imag_times_f",m,2,n)]:
                if m<min_order:
                    continue
                # Multipliers respectively 1, f^2, 1/f, f.
                q = [Q((-1)**parity*({"real":1,"scaled_real":x[j],"imag_over_f":1,
                                     "imag_times_f":f[j]}[case]),d*(f[j] if case=="imag_over_f" else 1))
                     for j,d in zip(cols,div,strict=True)]
                scale = lcm(*(w.denominator for w in q))
                weights = [int(w*scale) for w in q]
                g = gcd(*weights)
                weights = tuple(w//g for w in weights)
                rules.append((case,m,start,part+start,weights,sum(map(abs,weights))))
    return rules


def witness(s):
    best = (0,1,"none",0,0)
    for case,m,start,i,w,d in inequalities(s.freq):
        score = -sum(c*v for c,v in zip(w,s.z[i:i+len(w)],strict=True))
        if score*best[1] > best[0]*d:
            best = score,d,case,m,start
    n = len(s.freq)
    re,im = s.z[:n],s.z[n:]
    assert all(abs(y)>1 for y in im)
    crossings = sum(y<0<u for y,u in zip(im,im[1:]))
    returns = sum(y>0>u for y,u in zip(im,im[1:]))
    assert 0<=returns<=crossings
    assert im[0]<0 and crossings in (0,1)
    assert all(abs(a-b)>2 for a,b in zip(re,re[1:]))
    assert all(abs(a*l-b*k)>k+l for k,l,a,b in zip(s.freq,s.freq[1:],im,im[1:]))
    p,q,case,m,j = best
    radius = max(0,p//q-1)
    def pretty(x):
        return f"{x//T}.{x%T:09d}"
    return dict(**s.meta(),upward_crossings=crossings,downward_crossings=returns,
                strict_real_decrease=int(all(a>b for a,b in zip(re,re[1:]))),
                strict_imag_over_f_increase=int(all(a*l<b*k for k,l,a,b in zip(s.freq,s.freq[1:],im,im[1:]))),
                lower_mohm=pretty(radius),constraint=case,order=m,
                first_centihz=s.freq[j],last_centihz=s.freq[j+m])


def summarize(rows):
    for key in sorted({(r["mea"],r["phase"]) for r in rows}):
        batch = [r for r in rows if (r["mea"],r["phase"])==key]
        z = [float(r["lower_mohm"]) for r in batch]
        yield dict(mea=key[0],phase=key[1],spectra=len(batch),
                   crossings=sum(r["upward_crossings"] for r in batch),
                   returns=sum(r["downward_crossings"] for r in batch),
                   real_decreasing=sum(r["strict_real_decrease"] for r in batch),
                   imag_over_f_increasing=sum(r["strict_imag_over_f_increase"] for r in batch),
                   positive=sum(v>0 for v in z),minimum=f"{min(z):.9f}",
                   median=f"{median(z):.10f}",maximum=f"{max(z):.9f}")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    check = p.parse_args().check
    scans = read()
    rows = [witness(s) for s in scans]
    group = list(summarize(rows))
    save("shapes",rows,check)
    save("shape_summary",group,check)
    for line in group:
        print(*line.values())
    print("Constraints per scan",len(inequalities(scans[0].freq)))
