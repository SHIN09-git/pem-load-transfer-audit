"""Generate overview tables with bounded medians, including a matched comparison."""
import argparse
from collections import Counter
from decimal import Decimal as F
from statistics import median

from spectra import save
from summary import read


def overview():
    groups,comparison = [],[]
    free = {(r["mea"],r["cycle"],r["phase"]):r for r in read("series")}
    cut = {(r["mea"],r["cycle"],r["phase"]):r for r in read("series_cut")}
    assert cut.keys()<=free.keys()
    for name,rows in [("slow",read("slow")),("series",list(free.values())),
                      ("series_matched",[free[k] for k in cut]),("series_cut",list(cut.values()))]:
        for phase in ("both","GEIS_12A","GEIS_1A"):
            g = [r for r in rows if phase=="both" or r["phase"]==phase]
            low = [F(r["minimum_lb"]) for r in g]
            high = [F(r["minimum_ub"]) for r in g]
            lowmax = [F(r["maximum_lb"]) for r in g]
            highmax = [F(r["maximum_ub"]) for r in g]
            width = [a-b for a,b in zip(lowmax,high,strict=True)]
            outer = [a-b for a,b in zip(highmax,low,strict=True)]
            assert all(0<=a<=b<=c<=d for a,b,c,d in zip(low,high,lowmax,highmax,strict=True))
            groups.append(dict(target=name,phase=phase,n=len(g),min_of_min_lb=min(low),
                               median_min_lb=median(low),median_min_ub=median(high),
                               median_max_lb=median(lowmax),median_max_ub=median(highmax),
                               median_width_lb=median(width),median_width_ub=median(outer),
                               widest_endpoint=max([b-a for a,b in zip(low,high,strict=True)]+
                                                   [b-a for a,b in zip(lowmax,highmax,strict=True)]),
                               min_over_one=sum(x>1 for x in low),
                               min_unclear_one=sum(a<=1<b for a,b in zip(low,high,strict=True))))
            if name=="slow":
                continue
            c = Counter(r["relation"] for r in g)
            smaller = [F(r["intercept_lb"])-F(r["maximum_ub"]) for r in g if r["relation"]=="above"]
            larger = [F(r["intercept_ub"])-F(r["maximum_lb"]) for r in g if r["relation"]=="above"]
            comparison.append(dict(target=name,phase=phase,n=len(g),above=c["above"],
                                   below=c["below"],inside=c["inside"],unclear=c["undecided"],
                                   no_unique_crossing=c["no_unique_crossing"],
                                   median_excess_lb=median(smaller),median_excess_ub=median(larger)))
    return groups,comparison


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    check = p.parse_args().check
    rows,comparison = overview()
    save("observable_summary",rows,check)
    save("intercept_summary",comparison,check)
    for r in rows+comparison:
        if r["phase"]=="both":
            print(*r.values())
