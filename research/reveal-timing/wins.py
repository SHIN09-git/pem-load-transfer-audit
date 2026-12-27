"""Count paired wins over schedules using a middle cut and certified integer buckets."""
import argparse
from itertools import combinations
from math import comb

import numpy as np

from panel import load, split
from timing import BUDGETS, bounds, costs, fit, save, solve


class Half:
    """Ordered list of path lengths leading to a given vertex after e edges."""

    def __init__(self, graph, length, limits, step):
        self.lo,self.hi = limits
        self.graph = graph
        self.n = len(graph)-1
        self.step = step
        self.levels = [{0:np.array([0],dtype=np.int64)}]
        for e in range(1,length):
            self.levels.append({j:self.finish(e,j)
                                for j in range(e*self.lo,min(e*self.hi,self.n)+1)})

    def parents(self,e,j):
        return range(max((e-1)*self.lo,j-self.hi),min((e-1)*self.hi,j-self.lo)+1)

    def finish(self,e,j):
        parts = [self.levels[e-1][i] + self.graph[i][j]//self.step for i in self.parents(e,j)]
        return np.concatenate(parts)

    def exact(self,e,j,k):
        # Recover the unique path at a given unsorted array position.
        if e==0:
            assert j==k==0
            return 0
        for i in self.parents(e,j):
            count = len(self.levels[e-1][i])
            if k < count:
                return self.exact(e-1,i,k) + self.graph[i][j]
            k -= count
        raise IndexError("no such path")


def sign_counts(graph,k,limits,step=None):
    n = len(graph)-1
    edges = k+1
    p,q = edges//2,edges-edges//2
    assert p>0 and q>0
    # Keep every partial sum in signed int64 with headroom for threshold shifts.
    bound = max(abs(x) for row in graph for x in row)
    if step is None:
        step = bound*edges//(1<<60)+1
    assert step>=1 and (bound//step+2)*edges<1<<62
    reverse = [[graph[n-j][n-i] for j in range(n+1)] for i in range(n+1)]
    prefix,suffix = Half(graph,p,limits,step),Half(reverse,q,limits,step)
    lo,hi = limits
    win = tie = count = resolved = 0
    for s in range(max(p*lo,n-q*hi),min(p*hi,n-q*lo)+1):
        a,b = prefix.finish(p,s),suffix.finish(q,n-s)
        aa,bb = (prefix,p,s),(suffix,q,n-s)
        if len(a)>len(b):
            a,b,aa,bb = b,a,bb,aa
        pairs = len(a)*len(b)
        count += pairs
        if int(a.min())+int(b.min())>0:
            win += pairs
            continue
        if int(a.max())+int(b.max()) <= -edges:
            continue
        # Floor each edge cost divided by step. If the two bucket sums add to
        # f, the exact scaled total lies in [f, f+edges), also for negative costs.
        c = np.sort(b)
        right = np.searchsorted(c,-a,side="right")
        left = np.searchsorted(c,-a-edges,side="right")
        win += pairs - int(right.sum())
        for i in np.flatnonzero(left!=right):
            u = aa[0].exact(*aa[1:],int(i))
            indices = np.flatnonzero((b<=-a[i]) & (b>-a[i]-edges))
            assert len(indices)==right[i]-left[i]
            for j in indices:
                total = u + bb[0].exact(*bb[1:],int(j))
                win += int(total>0)
                tie += int(total==0)
                resolved += 1
    return count,win,tie,count-win-tie,resolved


def self_test():
    # Deliberately coarse buckets exercise the exact fallback, including ties.
    n = 13
    g = [[((i*7+j*j+3*i*j)%13-6)*10**29 for j in range(n+1)] for i in range(n+1)]
    seen_tie = False
    for k in (1,2,4,5,8,9):
        for name in ("free","paced"):
            lo,hi = bounds(n,k,name)
            vals = []
            for points in combinations(range(1,n),k):
                arcs = list(zip((0,)+points,points+(n,),strict=True))
                if all(lo <= j-i <= hi for i,j in arcs):
                    vals.append(sum(g[i][j] for i,j in arcs))
            expected = len(vals),sum(x>0 for x in vals),vals.count(0),sum(x<0 for x in vals)
            seen_tie |= vals.count(0)>0
            for step in (None,10**31):
                assert sign_counts(g,k,(lo,hi),step)[:4]==expected
    assert seen_tie


def main(check):
    self_test()
    result = []
    for (mea,w),data in sorted(load().items()):
        tr,rows = split(data)
        n = len(rows)-1
        tables,_ = costs(rows,fit(tr))
        graph = tables["time-joint"]
        for k in BUDGETS:
            for design in ("free","paced"):
                limits = bounds(n,k,design)
                count,win,tie,loss,exact = sign_counts(graph,k,limits)
                c,_,_,a,b,_,_ = solve(graph,k,limits)
                assert c==count and (a>0)==(count==win) and (b<0)==(count==loss)
                if design=="free":
                    assert count==comb(n-1,k)
                result.append(dict(mea=mea,window_min=w,k=k,design=design,schedules=count,
                                   joint_better=win,equal=tie,time_better=loss,exact_fallback=exact,
                                   joint_win_fraction=format(win/count,".12g")))
                print(mea,w,k,design,win,tie,loss,round(win/count,6),"fallback",exact,flush=True)
    save("paired_wins",result,check)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    main(parser.parse_args().check)
