"""Rigorous conversion of printed polar data to Cartesian boxes, standard library."""
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from math import factorial
from pathlib import Path
import csv
import io

BASE = Path(__file__).resolve().parent
RESULTS = BASE/"results"
TABLE = BASE/"data"/"geis.csv"
DIGEST = "204cdd913591ef778f80642e50451b23373615d256d03ffb58ec117476895570"
C = 100_000      # r = f/(1 kHz), with f in hundredths of a hertz
T = 10**9        # Cartesian impedance ticks per milliohm
P = 10**30       # fixed-point trigonometric scale
PI = 3141592653589793238462643383279


def verify_constants():
    # Machin's identity. Forty terms, then bracket by the next term.
    def atan(d):
        x = sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(40))
        return x,x+Q(1,81*d**81)
    a,b = atan(5)
    c,d = atan(239)
    assert PI < (16*a-4*d)*P <= (16*b-4*c)*P < PI+1
    for m in (60,61):
        assert 4**m*P < factorial(m)


def trig_bounds(q,odd):
    """q/P approximates |angle| in radians to < 2 units of 1/P."""
    lo = hi = q if odd else P
    a,b = lo,hi
    for j in range(1,30):
        m = 2*j+odd
        divisor = m*(m-1)*P*P
        lo = lo*q*q//divisor
        hi = -(-hi*q*q//divisor)
        if j%2:
            a,b = a-hi,b-lo
        else:
            a,b = a+lo,b+hi
    # One tick for the Taylor remainder and two for the argument,
    # since both sine and cosine are 1-Lipschitz.
    return a-3,b+3


def coordinates(magnitude,angle):
    m,n = Decimal(magnitude).as_integer_ratio()
    v,w = Decimal(angle).as_integer_ratio()
    assert m>0 and abs(v)<=180*w
    q = abs(v)*PI//(180*w)
    numerator, divisor = m*1000*T,n*P
    def center(odd):
        a,b = trig_bounds(q,odd)
        if odd and v<0:
            a,b = -b,-a
        nearest = (numerator*(a+b)+divisor)//(2*divisor)
        assert (nearest-1)*divisor < numerator*a <= numerator*b < (nearest+1)*divisor
        return nearest
    return center(0),center(1)


@dataclass(frozen=True)
class Spectrum:
    mea: str
    phase: str
    cycle: int
    segment: int
    freq: tuple
    z: tuple

    def meta(self):
        return dict(mea=self.mea,phase=self.phase,cycle=self.cycle,segment=self.segment)


def read():
    verify_constants()
    data = TABLE.read_bytes()
    assert sha256(data).hexdigest()==DIGEST
    rows = list(csv.DictReader(io.StringIO(data.decode("utf8"))))
    assert len(rows)==1104*23
    scans = []
    for i in range(0,len(rows),23):
        sub = rows[i:i+23]
        key, = {(r["mea"],r["phase"],int(r["cycle"]),int(r["segment"])) for r in sub}
        f = tuple(Decimal(r["freq_Hz"])*100 for r in sub)
        assert all(k==int(k) for k in f) and all(0<a<b for a,b in zip(f,f[1:]))
        assert all(int(v["source_row"])==int(u["source_row"])+1 and Decimal(u["t_s"])<Decimal(v["t_s"])
                   for u,v in zip(sub,sub[1:]))
        re,im = zip(*(coordinates(r["abs_Z_ohm"],r["angle_deg"]) for r in sub))
        scans.append(Spectrum(*key,tuple(map(int,f)),re+im))
    assert len({s.freq for s in scans})==1
    assert {(s.mea,s.phase,s.cycle) for s in scans} == {
        (m,p,c) for m in ("PtC","PtBlack","PtNano","Reference") for p in ("GEIS_1A","GEIS_12A")
        for c in range(1,139)}
    return scans


def save(name,records,check):
    out = io.StringIO()
    w = csv.DictWriter(out,list(records[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(records)
    path = RESULTS/(name+".csv")
    if check:
        assert path.read_text(encoding="utf8")==out.getvalue(),path
    else:
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(out.getvalue().encode("utf8"))


if __name__=="__main__":
    items = read()
    print("Verified",len(items),"spectra with",len(items[0].freq),"frequencies each.")
    print("Cartesian radius below 1e-9 milliohm per component relative to printed inputs.")
