"""Reconstruct calibrated tails from the archived GC table, on exact decimal grids."""
from collections import defaultdict
from dataclasses import dataclass
from decimal import Decimal
from hashlib import sha256
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT/"02_processed"
OUT = Path(__file__).resolve().parent/"results"
HASHES = {
    "cycles":"a78361922b3db37949671916e63aae478252f3bed87f722c70088933119f50e5",
    "gc_observations":"a969e83811028263f01f9880785b0e7f1b5f45a0eea423c8c0bfdfde1202851f",
    "stages":"a6b2762eac732897e29a829457c1943d479d2f1ad106b1745ddbf65667579dee",
}
HOUR = 36000                  # tenths of seconds
UNIT = 2_000_000              # counts per vol.% point, half a GC grid step
MEAS = ("PtC","PtBlack","PtNano","Reference")


def records(name):
    p = DATA/(name+".csv")
    assert sha256(p.read_bytes()).hexdigest() == HASHES[name]
    with p.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f)


def grid(value, scale):
    # Decimal observation times and corrected concentrations are on an integer
    # grid. Permit only serialization roundoff far below one grid step.
    u = Decimal(value)*scale
    assert abs(u-round(u)) < Decimal("0.000001"), (value,scale)
    return round(u)


@dataclass(frozen=True)
class Row:
    cycle: int
    t: int
    h: int
    y: int
    forecast: int
    available: int


def verify_tail(gc, row, stage, side, minutes):
    mea = row["mea"]
    sid = row[side+"_segment"]
    values = gc[mea,sid]
    assert len(values) == int(stage["n_gc"]) > 0
    end = values[-1][0]
    cut = end - 600*minutes
    part = [(v,idx) for t,v,idx in values if t>=cut]
    ordered = sorted(v for v,_ in part)
    n = len(part)
    twice = ordered[n//2]+ordered[(n-1)//2]
    assert (n,part[0][1],part[-1][1]) == tuple(int(row[side+"_"+k]) for k in
                                                   ("tail_n","source_first_row","source_last_row"))
    assert twice == grid(row[side+"_h2"],UNIT)
    assert end == grid(row[side+"_last_gc_h"],HOUR)
    return end, twice


def load():
    gc = defaultdict(list)
    n = 0
    for r in records("gc_observations"):
        n += 1
        if r["phase"] == "H2_char":
            continue
        t = grid(r["t_s"],10)
        y = grid(r["h2"],UNIT//2)
        a = gc[r["mea"],r["segment_id"]]
        assert not a or a[-1][0] <= t
        a.append((t,y,int(r["source_row"])))
    assert n == 119198
    stages = {(r["mea"],r["segment_id"]):r for r in records("stages")}
    panel = defaultdict(list)
    for r in records("cycles"):
        m, w = r["mea"], int(r["window_min"])
        hi,lo = (stages[m,r[s+"_segment"]] for s in ("high","low"))
        assert hi["phase"]=="CstC_12A" and lo["phase"]=="CstC_1A"
        assert hi["counter"] == r["cycle"] and lo["counter"] == r["low_counter"]
        t,h = verify_tail(gc,r,hi,"high",w)
        finish,y = verify_tail(gc,r,lo,"low",w)
        forecast = grid(hi["end_s"],10)
        available = grid(lo["end_s"],10)
        assert t == grid(r["time_h"],HOUR) and y == grid(r["target"],UNIT)
        assert forecast == grid(r["forecast_h"],HOUR) and available == grid(r["low_end_h"],HOUR)
        assert t <= forecast < grid(lo["start_s"],10) <= finish <= available
        panel[m,w].append(Row(int(r["cycle"]),t,h,y,forecast,available))
    assert set(panel) == {(m,w) for m in MEAS for w in (30,60)}
    for (m,w),rows in panel.items():
        rows.sort(key=lambda z:z.t)
        assert len(rows)==137-(m=="PtBlack")
        assert all(a.cycle < b.cycle and a.available < b.forecast for a,b in zip(rows,rows[1:]))
        assert [r.cycle for r in rows] == [r.cycle for r in sorted(panel[m,90-w],key=lambda r:r.t)]
    return dict(panel)


def split(rows):
    train = [r for r in rows if 250*HOUR <= r.t <= 550*HOUR]
    future = [r for r in rows if r.t > 550*HOUR]
    assert len(train)==27 and len(future) in (90,91)
    assert sum(r.t>=750*HOUR for r in future)==70
    return train,[train[-1],*future]


if __name__ == "__main__":
    panel = load()
    print("Verified 119198 GC rows by digest, 2188 high/low tails by reconstruction.")
    for key in sorted(panel):
        tr,f = split(panel[key])
        print(*key,"initial",len(tr),"future",len(f)-1,"scored",sum(z.t>=750*HOUR for z in f))
