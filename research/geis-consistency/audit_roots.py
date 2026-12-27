"""Independent ball-arithmetic replay on the polar input and positive half-line."""
import argparse
import csv
from decimal import Decimal
import json
from pathlib import Path

from flint import arb, ctx, fmpz_poly

HERE = Path(__file__).resolve().parent
RES = HERE/"results"
ctx.prec = 100
D = 10**12


def table(p):
    with p.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def audit(raw,entry,row,domain=None):
    n = len(raw)
    assert all(str(entry[k])==row[k]==raw[0][k] for k in ("mea","phase","cycle","segment"))
    a,b = entry["w"][:n],entry["w"][n:]
    ell,atoms = entry["p"]
    assert ell>=0 and all(0<=s<D and m>0 for s,m in atoms)
    # Work directly with u=s/(1-s) and the unscaled resistances.
    poles = [(arb(s)/(D-s),arb(m)/(D-s)) for s,m in atoms]
    if domain:
        low,high = domain
        assert all((time==0 or (time>=low and (high is None or time<=high))) for time,_ in poles)
    linear = 0
    dot = arb(0)
    P,Q = fmpz_poly([]),fmpz_poly([1])
    for r,v,w in zip(raw,a,b,strict=True):
        mag = arb(r["abs_Z_ohm"])*1000
        sn,cs = (arb(r["angle_deg"])/180).sin_cos_pi()
        re,im = mag*cs,mag*sn
        dot += re*v+im*w
        k,c = (Decimal(r["freq_Hz"])/1000).as_integer_ratio()
        f = arb(k)/c
        real,imag = arb(0),ell*f/D
        for time,mass in poles:
            t = f*time
            x = mass/(1+t*t)
            real += x
            imag -= x*t
        tol = arb(row["upper_mohm"])
        assert abs(re-real)<tol and abs(im-imag)<tol
        linear += w*int(Decimal(r["freq_Hz"])*100)
        # Accumulate the fraction -w.G(u) in ordinary monomial coefficients.
        den = fmpz_poly([c*c,0,k*k])
        P,Q = P*den+Q*fmpz_poly([-v*c*c,w*k*c]),Q*den
    assert linear<=0 and sum(a)<=0
    assert dot/sum(map(abs,entry["w"]))>arb(row["lower_mohm"])
    assert P.degree()>=0
    if domain:
        assert P(1)>0 and low<1 and (high is None or high>1)
    else:
        assert P(0)>0
    zeros = P.complex_roots()
    assert sum(m for _,m in zeros)==P.degree()
    for z,_ in zeros:
        if z.imag.contains(0):
            if domain:
                assert z.real<low or (high is not None and z.real>high),z
            else:
                assert z.real<0,z
    return P.degree()


def main(bands):
    raw = table(HERE/"data"/"geis.csv")
    grouped = [raw[i:i+23] for i in range(0,len(raw),23)]
    if bands:
        k = arb("1000")/arb("10001")
        h = arb("1000")/arb("101.98")
        for name,(lo,hi) in {"no_slow":(0,h),"no_fast":(k,None),
                             "inside":(k,h),"decade":(k/10,h*10)}.items():
            records = [json.loads(s) for s in (RES/("support_"+name+".jsonl")).read_text("utf8").splitlines()]
            stats = [z for z in table(RES/"bands.csv") if z["support"]==name]
            total = sum(audit(*args,domain=(lo,hi)) for args in
                        zip(grouped,records,stats,strict=True))
            print(name,"verified on polar data,",total,"roots checked",flush=True)
        return
    records = [json.loads(line) for line in (RES/"witnesses.jsonl").read_text("utf8").splitlines()]
    rows = table(RES/"distances.csv")
    assert len(rows)==1104
    total = sum(audit(*args) for args in zip(grouped,records,rows,strict=True))
    print("Verified 1104 continuous certificates on polar inputs with Arb.")
    print("All numerator roots excluded from the nonnegative real axis:",total,"with multiplicity.")


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--bands",action="store_true")
    main(p.parse_args().bands)
