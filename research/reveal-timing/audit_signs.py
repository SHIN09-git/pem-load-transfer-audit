"""Second sign calculation, standard library only, without rounding or NumPy."""
import argparse
from bisect import bisect_left, bisect_right
import csv
from functools import lru_cache

from panel import OUT, load, split
from timing import costs, fit


def verify(graph,k,lo,hi):
    n = len(graph)-1
    steps = k+1
    p = steps//2
    q = steps-p

    def children(start,end,d):
        if d == 1:
            yield end
            return
        yield from range(max(start+lo,end-hi*(d-1)),min(start+hi,end-lo*(d-1))+1)

    @lru_cache(None)
    def aggregate(start,end,d):
        if d == 1:
            return 1,graph[start][end],graph[start][end]
        parts = []
        for j in children(start,end,d):
            c,a,b = aggregate(j,end,d-1)
            t = graph[start][j]
            parts.append((c,t+a,t+b))
        return sum(z[0] for z in parts),min(z[1] for z in parts),max(z[2] for z in parts)

    def expand(start,end,d):
        if d == 1:
            return [graph[start][end]]
        # Expand only the smaller side of the cut.
        vals = []
        for j in children(start,end,d):
            t = graph[start][j]
            vals.extend([t+x for x in expand(j,end,d-1)])
        return vals

    def count_greater(start,end,d,add,other,sign):
        # Count sum*sign > 0. A complete block may be counted as one
        # if both extrema insert at the same place in the sorted array.
        c,a,b = aggregate(start,end,d)
        if sign>0:
            low = len(other)-bisect_right(other,-add-a)
            high = len(other)-bisect_right(other,-add-b)
        else:
            low = bisect_left(other,-add-b)
            high = bisect_left(other,-add-a)
        if low==high:
            return c*low
        if d<=3:
            z = expand(start,end,d)
            if sign>0:
                return len(z)*len(other) - sum(bisect_right(other,-add-x) for x in z)
            return sum(bisect_left(other,-add-x) for x in z)
        return sum(count_greater(j,end,d-1,add+graph[start][j],other,sign)
                   for j in children(start,end,d))

    total = win = lose = 0
    for s in range(max(p*lo,n-q*hi),min(p*hi,n-q*lo)+1):
        first,second = (0,s,p),(s,n,q)
        c,a,b = aggregate(*first)
        d,x,y = aggregate(*second)
        total += c*d
        if a+x>0:
            win += c*d
        elif b+y<0:
            lose += c*d
        else:
            if c>d:
                first,second = second,first
            small = sorted(expand(*first))
            win += count_greater(*second,0,small,1)
            lose += count_greater(*second,0,small,-1)
    aggregate.cache_clear()
    return total,win,total-win-lose,lose


def main(full):
    with (OUT/"paired_wins.csv").open(encoding="utf8",newline="") as f:
        saved = list(csv.DictReader(f))
    n = 0
    for (mea,w),data in sorted(load().items()):
        tr,future = split(data)
        graph = costs(future,fit(tr))[0]["time-joint"]
        for r in saved:
            if (r["mea"],int(r["window_min"])) != (mea,w):
                continue
            k = int(r["k"])
            length = len(graph)-1
            lo,hi = 1,length
            if r["design"]=="paced":
                lo,hi = int(0.5*length/(k+1)),int(-(-1.5*length//(k+1)))
            elif k==9 and not full:
                continue
            expected = tuple(int(r[col]) for col in ["schedules","joint_better","equal","time_better"])
            assert expected == verify(graph,k,lo,hi)
            n += 1
            print("verified",n,mea,w,k,r["design"],flush=True)
    assert n == (32 if full else 24)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--full",action="store_true",help="also verify large unrestricted nine-reveal cases")
    main(p.parse_args().full)
