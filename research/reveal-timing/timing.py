"""Exact path sums over all allowed reveal schedules. No Monte Carlo or tuning."""
import argparse
import csv
from fractions import Fraction as Q
from io import StringIO
from math import comb, lcm, sqrt

from panel import HOUR, UNIT, OUT, load, split

# Scores: MAE for single models, MAE(left) - MAE(right) for differences.
MODELS = ("last","time","high","joint")
COMPARE = (("time","joint"),("time","high"),("last","time"),("last","high"))
BUDGETS = (4,9)


def fit(train):
    n = len(train)
    def cross(a,b):
        x = [getattr(r,a) for r in train]
        y = [getattr(r,b) for r in train]
        return n*sum(u*v for u,v in zip(x,y,strict=True))-sum(x)*sum(y)
    tt,hh,th,ty,hy = (cross(a,b) for a,b in ("tt","hh","th","ty","hy"))
    det = tt*hh-th**2
    assert tt>0 and hh>0 and det>0
    return {"last":(Q(0),Q(0)), "time":(Q(ty,tt),Q(0)), "high":(Q(0),Q(hy,hh)),
            "joint":(Q(ty*hh-hy*th,det),Q(hy*tt-ty*th,det))}


def costs(rows, coeff):
    """The edge i->j predicts (i,j] with anchor i. The label j is still hidden."""
    denom = lcm(*(x.denominator for z in coeff.values() for x in z))
    scale = denom*UNIT*sum(r.t>=750*HOUR for r in rows)
    tables = {}
    for model,(a,b) in coeff.items():
        A,B = (int(z*denom) for z in (a,b))
        # This residual expression includes evaluation labels only inside the loss.
        z = [denom*r.y - A*r.t - B*r.h for r in rows]
        graph = [[0]*len(rows) for _ in rows]
        for i in range(len(rows)):
            for j in range(i+1,len(rows)):
                graph[i][j] = graph[i][j-1] + (abs(z[i]-z[j]) if rows[j].t>=750*HOUR else 0)
        tables[model] = graph
    for left,right in COMPARE:
        tables[left+"-"+right] = [[a-b for a,b in zip(x,y,strict=True)]
                                  for x,y in zip(tables[left],tables[right],strict=True)]
    return tables,scale


def bounds(n,k,design):
    if design == "free":
        return 1,n
    assert design == "paced"
    m = 2*(k+1)
    return max(1,n//m),(3*n+m-1)//m


def solve(graph, k, limits):
    """(count, sum, sum of squares, min, max, argmin, argmax) with exact integers."""
    n = len(graph)-1
    lo,hi = limits
    previous = {0:(1,0,0,0,0,(),())}
    for edges in range(1,k+2):
        remain = k+1-edges
        current = {}
        for j in range(max(lo*edges,n-hi*remain), min(hi*edges,n-lo*remain)+1):
            count = total = square = 0
            low = high = None
            for i in range(max(0,j-hi), j-lo+1):
                if i not in previous:
                    continue
                c,s,q,a,b,x,y = previous[i]
                d = graph[i][j]
                count += c
                total += s+c*d
                square += q+2*d*s+c*d*d
                if low is None or a+d < low:
                    low, plow = a+d,x
                if high is None or b+d > high:
                    high, phigh = b+d,y
            if count:
                current[j] = count,total,square,low,high,plow+(j,),phigh+(j,)
        previous = current
    c,s,q,a,b,x,y = previous[n]
    assert c>0 and q*c >= s*s and a*c <= s <= b*c
    for score,path in ((a,x),(b,y)):
        assert len(path)==k+1 and path[-1]==n
        assert all(lo<=v-u<=hi for u,v in zip((0,)+path,path))
        assert sum(graph[u][v] for u,v in zip((0,)+path,path)) == score
    return c,s,q,a,b,x[:-1],y[:-1]


def display(x):
    return format(float(x),".12g")


def evaluate(panel):
    summary, coefficients, certificates = [],[],[]
    for (mea,w),data in sorted(panel.items()):
        tr,rows = split(data)
        n = len(rows)-1
        coef = fit(tr)
        for name,(a,b) in coef.items():
            coefficients.append(dict(mea=mea,window_min=w,model=name,per_hour=display(a*HOUR/UNIT),
                                     per_high=display(b),initial=len(tr),last_initial_cycle=tr[-1].cycle,
                                     future=n,scored=70))
        tables,scale = costs(rows,coef)
        for k in BUDGETS:
            for design in ("free","paced"):
                lo,hi = bounds(n,k,design)
                for name,graph in tables.items():
                    c,s,q,a,b,x,y = solve(graph,k,(lo,hi))
                    if design == "free":
                        assert c == comb(n-1,k)
                    meta = dict(mea=mea,window_min=w,k=k,design=design,metric=name)
                    def cycles(plan):
                        return " ".join(str(rows[i].cycle) for i in plan)
                    summary.append(dict(**meta,gap_min=lo,gap_max=hi,schedules=c,
                                        mean=display(Q(s,c*scale)),sd=display(sqrt(Q(q*c-s*s,(c*scale)**2))),
                                        minimum=display(Q(a,scale)),maximum=display(Q(b,scale)),
                                        no_update=display(Q(graph[0][n],scale)),
                                        min_cycles=cycles(x),max_cycles=cycles(y)))
                    certificates.append(dict(**meta,schedules=c,denominator=scale,
                                             sum_numerators=s,sum_squared_numerators=q,
                                             min_numerator=a,max_numerator=b))
    return summary,coefficients,certificates


def save(name,rows,check):
    stream = StringIO()
    w = csv.DictWriter(stream,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    p = OUT/(name+".csv")
    if check:
        assert p.read_text(encoding="utf8")==stream.getvalue(),p
    else:
        OUT.mkdir(exist_ok=True)
        p.write_bytes(stream.getvalue().encode("utf8"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    check = parser.parse_args().check
    results = evaluate(load())
    for name,lines in zip(("timing","slopes","exact_moments"),results,strict=True):
        save(name,lines,check)
        print(name,len(lines),"verified" if check else "written")
    print("MAE(time) minus MAE(joint), 30 minutes, 9 reveals")
    for r in results[0]:
        if r["metric"]=="time-joint" and r["window_min"]==30 and r["k"]==9:
            print(*(r[t] for t in ("mea","design","schedules","mean","minimum","maximum")))
