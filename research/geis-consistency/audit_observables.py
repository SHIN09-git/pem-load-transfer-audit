"""Independent endpoint evaluation in the original polar and pole coordinates."""
from decimal import Decimal
import json
from flint import arb, fmpz_poly

from audit_roots import table, HERE, RES, D

TOL = arb("0.1")


def sign_on(P,low,high,x0):
    # x0 in the test interval. Some dual polynomials have real zeros
    # outside the support, so excluding roots from the interval matters.
    assert P(x0)>0
    balls = P.complex_roots()
    for z,m in balls:
        if z.imag.contains(0):
            assert z.real<low or (high is not None and z.real>high)
    assert sum(m for _,m in balls)==P.degree()
    return P.degree()


def audit(rows,witness,stats):
    kind = stats["target"]
    n = len(rows)
    assert n==23
    polar = []
    for row in rows:
        k,c = (Decimal(row["freq_Hz"])/1000).as_integer_ratio()
        v = arb(row["abs_Z_ohm"])*1000
        s,a = (arb(row["angle_deg"])/180).sin_cos_pi()
        polar.append((arb(k)/c,v*a,v*s,k,c))
    fast,slow = 1/polar[-1][0],1/polar[0][0]
    if kind!="slow":
        xy = [(a,b,c,d) for (_,a,b,_,_),(_,c,d,_,_) in zip(polar,polar[1:])
              if b*d<0]
        if len(xy)==1:
            a,b,c,d = xy[0]
            crossing = a+(c-a)*(-b)/(d-b)
            assert arb(stats["intercept_lb"])<crossing<arb(stats["intercept_ub"])
            relation = stats["relation"]
            if relation=="above":
                assert crossing>arb(stats["maximum_ub"])
            elif relation=="inside":
                assert arb(stats["minimum_ub"])<crossing<arb(stats["maximum_lb"])
            elif relation=="below":
                assert crossing<arb(stats["minimum_lb"])
            else:
                raise AssertionError(relation)
        else:
            assert stats["relation"]=="no_unique_crossing"
    roots = 0
    for name,sign in (("min",1),("max",-1)):
        if name=="min" and kind=="series":
            ell,terms = witness["zero"]
            weights = None
        else:
            ell,terms = witness[name]["p"]
            weights = witness[name]["w"]
        assert ell>=0 and all(0<=s<D and m>0 for s,m in terms)
        poles = [(arb(s)/(D-s),arb(m)/(D-s)) for s,m in terms]
        if kind=="series_cut":
            assert all(u==0 or u>fast for u,r in poles)
        series = sum((m for u,m in poles if u==0),arb(0))
        loss = arb(0)
        dot = arb(0)
        linear = 0
        num,den = fmpz_poly([]),fmpz_poly([1])
        # A second numerator applies the shifted functional on the slow side.
        tail = fmpz_poly([])
        for i,(f,a,b,k,c) in enumerate(polar):
            A,B = arb(0),ell*f/D
            for u,m in poles:
                t = u*f
                l = m/(1+t*t)
                A += l
                B -= l*t
                if i==0 and u>slow:
                    loss += l*t
            assert abs(A-a)<TOL and abs(B-b)<TOL
            if weights is not None:
                x,y = weights[i],weights[i+n]
                dot += a*x+b*y
                linear += y*int(Decimal(rows[i]["freq_Hz"])*100)
                factor = fmpz_poly([c*c,0,k*k])
                num = num*factor + den*fmpz_poly([-x*c*c,y*k*c])
                tail = tail*factor + den*fmpz_poly([-x*c*c,(y+sign*D*(i==0))*k*c])
                den *= factor
        if weights is None:
            assert series==0
            continue
        assert linear<=0 and sum(weights[:n])<=(0 if kind=="slow" else sign*D)
        if kind=="slow":
            roots += sign_on(num,arb(0),slow,1)
            roots += sign_on(tail,slow,None,10)
        else:
            roots += sign_on(num,fast if kind=="series_cut" else arb(0),None,1)
        value = (loss if kind=="slow" else series)*sign
        bound = (dot-TOL*sum(map(abs,weights)))/D
        left = sign*arb(stats[name+"imum_"+("lb" if sign==1 else "ub")])
        right = sign*arb(stats[name+"imum_"+("ub" if sign==1 else "lb")])
        # A decimal endpoint may exactly equal the feasible series value.
        assert left<bound<=value and value<right+arb("1e-24"),(left,bound,value,right)
    return roots


if __name__=="__main__":
    raw = table(HERE/"data"/"geis.csv")
    source = {(raw[i]["mea"],raw[i]["segment"]):raw[i:i+23] for i in range(0,len(raw),23)}
    for target in ("slow","series","series_cut"):
        records = [json.loads(s) for s in (RES/("observable_"+target+".jsonl")).read_text("utf8").splitlines()]
        rows = table(RES/(target+".csv"))
        assert len(rows)==(469 if target=="series_cut" else 578)
        roots = sum(audit(source[r["mea"],r["segment"]],w,r) for w,r in zip(records,rows,strict=True))
        print(target,len(rows),"scans certified on original polar data,",roots,"roots checked",flush=True)
