"""Sharp interval comparisons for sorted scans, counts and same-cycle pairs."""
import argparse
from collections import Counter
from decimal import Decimal as F
from statistics import median
import csv
import json

from spectra import RESULTS, save

CUTS = (".01",".025",".05",".1",".2",".25",".5","1")


def read(name):
    with (RESULTS/(name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def summary():
    shape = read("shapes")
    scans = read("distances")
    witnesses = [json.loads(row) for row in (RESULTS/"witnesses.jsonl").read_text("utf8").splitlines()]
    groups = {}
    index = {}
    for s,y,w in zip(scans,shape,witnesses,strict=True):
        assert all(s[k]==y[k]==str(w[k]) for k in ("mea","phase","cycle","segment"))
        data = (F(s["lower_mohm"]),F(s["upper_mohm"]),w["p"][1][-1][0]==999999999999)
        assert F(y["lower_mohm"])<=data[0]<=data[1]
        m,p = s["mea"],s["phase"]
        index[m,p,s["cycle"]] = data[:2]
        for key in [(m,p),("all",p),("all","all")]:
            groups.setdefault(key,[]).append(data)
    table,counts = [],[]
    for (m,p),g in sorted(groups.items()):
        a,b,tail = zip(*g)
        meta = dict(mea=m,phase=p,spectra=len(g))
        table.append(dict(**meta,minimum_lb=min(a),minimum_ub=min(b),median_lb=median(a),
                          median_ub=median(b),maximum_lb=max(a),maximum_ub=max(b),
                          very_slow_witness=sum(tail)))
        for cut in map(F,CUTS):
            above = sum(x>cut for x in a)
            within = sum(x<=cut for x in b)
            counts.append(dict(**meta,tolerance_mohm=cut,above=above,within=within,
                               unresolved=len(g)-above-within))
    by_mea = []
    for m in sorted({row["mea"] for row in scans}):
        c = Counter()
        for cycle in range(1,139):
            a,b = index[m,"GEIS_12A",str(cycle)]
            x,y = index[m,"GEIS_1A",str(cycle)]
            c["higher" if a>y else "lower" if b<x else "overlap"] += 1
        by_mea.append(dict(mea=m,pairs=138,higher_at_12A=c["higher"],lower_at_12A=c["lower"],
                           unresolved=c["overlap"]))
    return table,counts,by_mea


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check",action="store_true")
    check = p.parse_args().check
    tables = summary()
    for key,rows in zip(("distribution","counts","matched_cycles"),tables,strict=True):
        save(key,rows,check)
    print("Certified count rows",len(tables[1]),"unresolved comparisons",
          sum(r["unresolved"] for z in tables[1:] for r in z))
