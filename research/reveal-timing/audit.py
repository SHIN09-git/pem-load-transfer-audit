"""Independent least squares, matrix contractions, and chronological witness replay."""
import csv
from math import ceil, isclose
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
RESULTS = Path(__file__).resolve().parent/"results"
FEATURES = {"time":[1], "high":[2], "joint":[1,2], "last":[]}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def close(a,b):
    assert isclose(float(a),float(b),abs_tol=1.e-12,rel_tol=1.e-9),(a,b)


def rebuild(rows):
    # Independent of panel.py. Use archived cycle table, floating point OLS
    # with a separate intercept, and predict each eligible pair explicitly.
    data = np.array([[float(row[k]) for k in ("cycle","time_h","high_h2","target","forecast_h","low_end_h")]
                     for row in rows])
    data = data[data[:,4].argsort()]
    train = data[(data[:,1]>=250)&(data[:,1]<=550)]
    x = np.vstack((train[-1],data[data[:,1]>550]))
    assert len(train)==27 and np.all(x[:-1,5] < x[1:,4])
    assert np.all(x[:,1]<=x[:,4]) and np.all(x[:,4]<x[:,5])
    arc,candidate,coef = {},{},{}
    for model,cols in FEATURES.items():
        design = np.column_stack([np.ones(len(train)),train[:,cols]])
        beta = np.linalg.lstsq(design,train[:,3],rcond=None)[0]
        p = np.column_stack([np.ones(len(x)),x[:,cols]])@beta
        v = x[:,3,None] + (p[None,:]-p[:,None])
        candidate[model] = p
        coef[model] = dict(zip(cols,beta[1:],strict=True))
        errors = np.triu(np.abs(v-x[:,3]),1)
        errors[:,x[:,1]<750] = 0
        arc[model] = errors.cumsum(axis=1)/70
    return x,arc,candidate,coef


def matrix_moments(n,k,lo,hi):
    # Powers of the transition matrix count the unconstrained portions
    # before, between and after up to two distinguished edges.
    gaps = np.arange(n+1)[None,:]-np.arange(n+1)[:,None]
    valid = (gaps>=lo)&(gaps<=hi)
    B = valid.astype(float)
    edges = k+1
    powers = [np.eye(n+1)]
    for _ in range(edges):
        powers.append(powers[-1]@B)
    count = powers[-1][0,n]
    def evaluate(graph):
        cost = graph*B
        s = q = 0.
        for a in range(edges):
            start = powers[a][0]
            end = powers[edges-1-a][:,n]
            u = start@cost
            s += u@end
            q += start@(cost**2)@end
            for b in range(a+1,edges):
                q += 2*u@powers[b-a-1]@cost@powers[edges-1-b][:,n]
        def shortest(sign):
            z = np.full(n+1,np.inf)
            z[n] = 0.
            C = np.where(valid,sign*graph,np.inf)
            for _ in range(edges):
                z = (C+z).min(axis=1)
            return sign*z[0]
        return int(count),s/count,q/count,shortest(1),shortest(-1)
    return evaluate


def replay(x,offset,reveals):
    # Strict prediction before revelation. Test labels do not occur anywhere
    # in the calculation until their chosen round has been predicted.
    a = 0
    out = []
    for i in range(1,len(x)):
        assert x[a,5] < x[i,4]
        out.append(x[a,3]+offset[i]-offset[a])
        if i in reveals:
            a = i
    return np.asarray(out)


def witness(x,offset,models,plan,lo,hi,k):
    index = {int(v):j for j,v in enumerate(x[:,0])}
    seq = [index[int(c)] for c in plan.split()]
    assert len(seq)==k
    gaps = np.diff([0,*seq,len(x)-1])
    assert gaps.min()>=lo and gaps.max()<=hi
    loss = []
    valid = x[1:,1]>=750
    for model in models:
        pred = replay(x,offset[model],seq)
        hidden = x.copy()
        hidden[1:,3] = np.nan
        hidden[seq,3] = x[seq,3]
        assert np.array_equal(replay(hidden,offset[model],seq),pred)
        # Alter a revealed outcome and ensure its own and prior forecasts are unchanged.
        j = seq[len(seq)//2]
        hidden[j,3] += 10
        assert np.array_equal(replay(hidden,offset[model],seq)[:j],pred[:j])
        loss.append(np.abs(pred-x[1:,3])[valid].mean())
    return loss[0] if len(models)==1 else loss[0]-loss[1]


def main():
    source = read(ROOT/"02_processed"/"cycles.csv")
    found = {}
    for row in source:
        found.setdefault((row["mea"],row["window_min"]),[]).append(row)
    panels = {u:rebuild(v) for u,v in found.items()}
    for r in read(RESULTS/"slopes.csv"):
        coef = panels[r["mea"],r["window_min"]][3][r["model"]]
        close(coef.get(1,0),r["per_hour"])
        close(coef.get(2,0),r["per_high"])
    tables = read(RESULTS/"timing.csv")
    certs = read(RESULTS/"exact_moments.csv")
    assert len(tables)==len(certs)==256
    cache = {}
    for row,exact in zip(tables,certs,strict=True):
        for col in ("mea","window_min","k","design","metric","schedules"):
            assert row[col]==exact[col]
        x,graphs,offset,_ = panels[row["mea"],row["window_min"]]
        n,k = len(x)-1,int(row["k"])
        lo,hi = int(row["gap_min"]),int(row["gap_max"])
        expected = (1,n) if row["design"]=="free" else (int(.5*n/(k+1)),ceil(1.5*n/(k+1)))
        assert expected==(lo,hi)
        key = n,k,lo,hi
        if key not in cache:
            cache[key] = matrix_moments(*key)
        models = row["metric"].split("-")
        graph = graphs[models[0]] - (graphs[models[1]] if len(models)==2 else 0)
        c,m,z,a,b = cache[key](graph)
        assert int(row["schedules"])==c
        d = int(exact["denominator"])
        close(m,row["mean"])
        close(m,int(exact["sum_numerators"])/(d*c))
        close(z,int(exact["sum_squared_numerators"])/(d*d*c))
        close((z-m*m)**.5,row["sd"])
        close(graph[0,-1],row["no_update"])
        for prefix,value in [("min",a),("max",b)]:
            close(value,row[prefix+"imum"])
            close(value,int(exact[prefix+"_numerator"])/d)
            close(value,witness(x,offset,models,row[prefix+"_cycles"],lo,hi,k))
    print("Matched 32 slopes, 256 schedule summaries, and 512 chronological extrema.")
    print("Perturbation checks passed for hidden labels and current reveals.")


if __name__ == "__main__":
    main()
