"""Vectorized divided-difference table, using floating point polar conversion."""
import csv
from pathlib import Path

import numpy as np

BASE = Path(__file__).resolve().parent


def records(path):
    with (BASE/path).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def main():
    raw = records("data/geis.csv")
    rows = records("results/shapes.csv")
    f,A,theta = np.array([[r[k] for k in ("freq_Hz","abs_Z_ohm","angle_deg")] for r in raw],
                          dtype=float).T.reshape(3,-1,23)
    assert len(rows)==len(f)==1104 and np.all(f==f[0])
    z = A*1000*np.exp(1j*np.deg2rad(theta))
    f = f[0]/1000
    x = f**2
    best = np.zeros(len(rows))
    recorded = np.full(len(rows),np.nan)
    for name,y,g,parity,first in [
        ("real",z.real,np.ones_like(f),0,1),
        ("scaled_real",z.real,x,1,1),
        ("imag_over_f",z.imag,1/f,1,1),
        ("imag_times_f",z.imag,f,0,2),
    ]:
        # Adjacent order-m functionals enter with opposite signs. Their
        # overlapping coefficients add in magnitude because signs alternate.
        d = y*g
        w = g.copy()
        for m in range(1,len(f)):
            delta = x[m:]-x[:-m]
            d = np.diff(d,axis=1)/delta
            w = (w[1:]+w[:-1])/delta
            if m<first:
                continue
            value = (-1)**(m+parity+1)*d/w
            best = np.maximum(best,value.max(axis=1))
            for j,r in enumerate(rows):
                if r["constraint"]==name and int(r["order"])==m:
                    i = list(np.rint(f*1.e5)).index(int(r["first_centihz"]))
                    assert round(f[i+m]*1.e5)==int(r["last_centihz"])
                    recorded[j] = value[j,i]
    for i,r in enumerate(rows):
        assert all(r[k]==raw[23*i][k] for k in ("mea","phase","cycle","segment"))
        assert int(r["upward_crossings"])==np.sum(np.diff(np.sign(z[i].imag))>0)
        assert int(r["downward_crossings"])==np.sum(np.diff(np.sign(z[i].imag))<0)
        assert int(r["strict_real_decrease"])==int(np.all(np.diff(z[i].real)<0))
        assert int(r["strict_imag_over_f_increase"])==int(np.all(np.diff(z[i].imag/f)>0))
    lower = np.array([float(r["lower_mohm"]) for r in rows])
    assert np.max(np.abs(best-recorded))<1.1e-9
    assert np.all((lower<=recorded) & (recorded<=lower+2.6e-9))
    assert np.all(lower>0)
    print("Rechecked all 1,104 witnesses and extrema of 990 inequalities per spectrum.")
    print("Crossing counts (none, one, two):",
          np.bincount(np.sum(np.diff(np.sign(z.imag),axis=1)!=0,axis=1)))
    print("Violations > 0.01, 0.05, 0.1 and 0.5 milliohm:",
          [int(np.sum(lower>v)) for v in (.01,.05,.1,.5)])


if __name__=="__main__":
    main()
