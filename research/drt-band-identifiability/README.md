# How much of an impedance spectrum belongs to one relaxation band?

**Research note, author self-check, not independently reviewed.** Mathematical model and synthetic certificates only. This independent supplement does not use the PEM load-transfer data or modify that project. A measured spectral contribution is not an identification of a chemical mechanism. No claim of priority or general experimental design is made.

**Summary.** No fixed finite exact frequency set can tightly bound the polarization resistance below an unprotected cutoff over all positive spectra of known total resistance. With a known empty interval between possible time scales and a calibrated series resistance, we determine the exact worst-case uncertainty for one noiseless complex measurement at any frequency. The sole best angular frequency is the reciprocal geometric mean of the two interval ends. At that frequency we also give a sharp bounded-real-noise width. If the unknown series resistance can vary by at least the total polarization resistance, even the known empty interval cannot rescue a fixed finite exact design.

## Context and closest methods

[Huang et al.](https://www.sciencedirect.com/science/article/pii/S001346862300066X) distinguish estimating a smooth DRT from detecting its processes and discuss false/missing peaks. [The utility and limitations of DRT methods](https://doi.org/10.1149/1945-7111/adecc8), especially equations (2)–(3), motivates our elementary positive Voigt kernel and explains why additional physical observations are needed. [Clematis et al.](https://doi.org/10.1016/j.electacta.2021.138916) investigate stabilization of inversion. [Grabovsky's Stieltjes interpolation manuscript](https://sites.temple.edu/yury/files/2023/06/Stieltjes.pdf) treats admissible reconstruction and response uncertainty from finite complex samples; [moment matching and best approximation](https://projecteuclid.org/journals/bernoulli/volume-26/issue-3/On-estimation-of-nonsmooth-functionals-of-sparse-normal-means/10.3150/19-BEJ1180.pdf) are classical comparators for the duality. Our objective is not reconstructing the response or the spectrum, but certifying mass below a fixed time cutoff under explicit support and series assumptions.

## 1. No separator, finitely many frequencies
Let μ positive on τ>0, mass R>0, Z(ω)=∫(1+iωτ)^{-1}dμ. For arbitrary m≥1 distinct positive ω_j set Q(t)=∏_j(1+ω_j²t²). For any 2m+2 distinct positive nodes near/away from a designated cutoff T, put signed weights Q(t_i)/∏_{k≠i}(t_i−t_k). These annihilate mass and all Re/Im samples: multiplying each kernel or constant by Q gives a polynomial of degree ≤2m, while divided differences are order 2m+1. Positive and negative parts have equal nonzero total, normalize each to R. Choose two adjacent nodes T±h, others fixed away. Two weights are opposite and ∼±c/h for nonzero c, all others O(1). Thus the mass assigned to τ≤T differs by →R while data remain exactly equal. Works within any finite allowed interval containing the cutoff in its interior; each candidate need only m+1 atoms. Not a finite adaptive exact-frequency statement. Uniform additive noise at any frequencies cannot eliminate the hard-cutoff issue: even single atoms approaching the cutoff yield Z uniformly close, since |d/dτ (1+iωτ)^−1|≤1/(2τ) for all ω>0. With exact continuum samples uniqueness is a different question.

## 2. Separator; full noiseless one-frequency solution
Assume support in (0,ℓ]∪[u,∞), 0<ℓ<u; target mass in first component. Let a=ωℓ, b=ωu; use t=ωτ, r=(1+t²)^−1, j=t/(1+t²), g=1(t≤a). Stabilizing against all positive μ of fixed mass R amounts to approximation in V=span{1,r,j}: sharp worst-case ambiguity is 2R E, E=inf_{p∈V} ||g−p||∞. On compactification K=[0,a]∪[b,∞], Hahn–Banach and the Riesz representation theorem yield an annihilator signed measure of TV=1 and integral g=E, with two Jordan masses 1/2; scale by 2R. For genuine finite positive τ use increasing compact truncations, ensuring E_n→E. Proof: bounded residuals bound coefficients via three fixed distinct finite nodes, since a nonzero numerator polynomial of degree ≤2 cannot vanish at three distinct locations. Extract a convergent subsequence and pass to inequalities at dense union and then endpoints. Thus no fictitious atom is needed, and the sharp bound may be a supremum rather than attained.

It suffices to derive formulas when ab≥1; t↦1/t exchanges components and preserves V, replacing (a,b) by (1/b,1/a). Let c0=a/(1+sqrt(1+a²)), F(c)=(a−c)²/(1+a²)+(b−c)²/(1+b²).

Mild imbalance F(c0)≤1. F(0)≥1; F strictly decreases on [0,c0], so unique c there has F(c)=1. Let H=1/[1−(a−c)²/(1+a²)] and D=H−1. The approximant p=-D/2 + H[1−(t−c)²/(1+t²)] has residual at c,a,b,∞ of −D/2,+D/2,−D/2,+D/2. Global validity: h=p+D/2 increases to t=c and then decreases on positive t (except c=0, then decreases from zero); h(0)≥h(a)=1 since c≤c0; tail decreases from D to 0. Thus E=D/2.

Strong imbalance F(c0)>1. Use c=c0, κ(t)=(1+a t)/(1+t²), C=κ(c), B=κ(b), U=1/(C−B), D=U(C−1), and p=1−D/2+U(κ−1). Here C−B=(b−c)²/[(1−c²)(1+b²)]>1 (use a=2c/(1−c²) and c²=(a−c)²/(1+a²)), hence 0<U<1. On [0,a], κ is between 1 and C with equality 1 at endpoints; on [b,∞], κ decreases to 0 and p stays within [−D/2,D/2] because U≤1. Residual at 0,c,a,b alternates +,−,+,− with magnitude D/2. In either case strict improvement would force the difference of two rational approximants to have at least 3 distinct zeros between four alternation points, impossible for nonzero degree ≤2 numerator; with ∞ the same IVT applies at some finite sufficiently large t. Therefore formulas exact.

Unique optimal ω. At arbitrary (a,b) weights [-1/(ab), (1+a²)/(a(b−a)), −(1+b²)/(b(b−a)), 1] on [0,a,b,∞] annihilate (1,r,j), and their normalized positive and negative measures have band difference R·a/b. Equality requires p to saturate in alternating signs on all four sites, so p(t)=−e+(1+2e+v t)/(1+t²), e=a/(2b), v=a−1/b (from p(a)); if v>0 then p>1+e for t>0 small, if v<0 then p<−e for t≫1. Therefore equality occurs only at ab=1, and the mild construction realizes it. Optimal ω=1/sqrt(ℓu) and gap Rℓ/u.

## 3. Sharp at the centered frequency with bounded real noise
Let S=(u−ℓ)/(u+ℓ). At the centered frequency, p=1/2+(2r−1)/(1+S), residual max (1−S)/(2(1+S)). If each reading differs by at most ε in real part from common observed datum, sharp ambiguity is min{R,[R(1−S)+4ε]/(1+S)}. The upper follows from the residual and slope of p in r. For 2ε<RS set x=(R+2ε)/(1+S), y=R−x. Signed weights (−y,x,−x,y) on (0,a,b,∞) are differences of two mass-R positive distributions with j identical, real difference 2ε, and band difference x−y. Approximate endpoints using reciprocal t_n and 1/t_n; j remains exactly identical and the analogous R-preserving solve converges (or choose lower ε and pass to limit). For 2ε≥RS, two pure masses at a,b suffice, and their imaginary values coincide. Thus the same width holds even if imaginary read is exact. This is not an optimal-frequency theorem under positive noise, an unknown-series theorem, or an instrument calibration.

Example ℓ=1,u=4,R=1: center ω=1/2; exact width 1/4, ε=3/40 gives 7/16 with x=23/32, y=9/32. Numerical SciPy grid LP with 1,800 geometric points per band and both limiting endpoints matches full closed formula to <3e−6 over tested mild/strong/reciprocal cases; grid-only values are lower bounds for the continuum approximation norm, not its certificate. BigInt confirms finite-sample annihilator for integer ω_j=j, τ_i=1..2m+2, m=1..6. Proof is independent of these checks.

## 4. Failure without independently known series resistance (finite measurements)
Now data are R_s+Z(ω_j), where each specimen may have its own unknown R_s≥0. Keep total mass R known and the separator of §2. For any finite set of distinct ω_j, worst band ambiguity is again R (supremum), even without noise. Define reduced coordinates v(t)=(j_j(t) for all j, r_j(t)−r_1(t) for j>1). They tend to 0 at both ends of (0,∞). Let W span {v(t)−v(s): t,s in allowed finite positive support}. Choose a fixed basis of differences v(t_k)−v(s_k), with allowed finite positive points. For x→0,y→∞ choose raw signed measure σ0=δ_x−δ_y; its reduced vector tends to 0. The fixed basis expansion of that vector has coefficients tending to 0. Subtract the corresponding signed basis atoms from σ0 to get σ with zero total, zero reduced vector and cutoff integral →1; its positive/negative masses →1 by total-variation convergence of the correction. Normalize its parts to R. Their imaginary parts now agree, and all real differences share one common d, |d|≤R. Pick nonnegative series resistances differing by −d, so every finite complex sample agrees. This works when series uncertainty has width at least R, and does not cover unfixed total mass without additional priors. At the centered one-frequency design a prior interval of width W on R_s simply adds W to the allowed difference of true Re Z: the sharp noiseless width is min(R,[R(1−S)+2W]/(1+S)), directly using the §3 witnesses with tolerance 2ε replaced by W. With a single shared calibrated R_s, §4 does not apply.

## Reproduction

From the directory containing this file, run `awk '/^```python$/{p=1;next} /^```$/{if(p)exit} p' README.md | python3 -`. Uses only the Python standard library and rational arithmetic. The checks cover representative exact examples, not the general theorem (proved above). Expected last line: `unknown series: exact two-frequency finite witness, gap>999/1000`.

```python
from fractions import Fraction as F
from math import comb, prod

def r(t, w=1):
    return 1 / (1 + (F(w) * t)**2)

def j(t, w=1):
    return F(w) * t * r(t, w)

def solve(A, rhs):
    M = [list(map(F, a)) + [F(b)] for a, b in zip(A, rhs)]
    n = len(M)
    for k in range(n):
        i = next(i for i in range(k, n) if M[i][k])
        M[k], M[i] = M[i], M[k]
        p = M[k][k]
        M[k] = [v / p for v in M[k]]
        for i in range(n):
            if i != k:
                p = M[i][k]
                M[i] = [x - p*y for x, y in zip(M[i], M[k])]
    return [row[-1] for row in M]

for m in range(1, 7):
    n = 2*m+1
    T = list(map(F, range(1, n+2)))
    W = [(-1)**(n-i)*comb(n,i)*prod(1+(w*t)**2 for w in range(1,m+1))
         for i, t in enumerate(T)]
    assert sum(W) == 0
    for w in range(1,m+1):
        assert sum(v*r(t,w) for v,t in zip(W,T)) == 0
        assert sum(v*j(t,w) for v,t in zip(W,T)) == 0
print('exact annihilators passed: m=1..6')

for a,b in [(F(1,4),F(1)), (F(1,2),F(2)), (F(1),F(4)), (F(4,3),F(8))]:
    W = [-1/(a*b), (1+a*a)/(a*(b-a)), -(1+b*b)/(b*(b-a)), F(1)]
    assert sum(W)==0
    assert W[0]+W[1]*r(a)+W[2]*r(b)==0
    assert W[1]*j(a)+W[2]*j(b)==0
    assert (W[0]+W[1])/(W[1]+W[3])==a/b
print('four-point certificates passed')

a,b=F(1),F(4)
G=lambda c:(a-c)**2/(1+a*a)+(b-c)**2/(1+b*b)
lo,hi=F(0),F(2,5)
assert G(lo)>1>G(hi)
assert (a-hi)**2/(1+a*a)>hi**2  # hi<c0
for _ in range(55):
    z=(lo+hi)/2
    if G(z)>1:
        lo=z
    else:
        hi=z
D=lambda c:1/(1-(a-c)**2/(1+a*a))-1
assert F('0.27276462') < D(hi) <= D(lo) < F('0.27276463')
a,b,c=F(4,3),F(8),F(1,2)
assert a==2*c/(1-c*c)
kappa=lambda t:(1+a*t)/(1+t*t)
C,B=kappa(c),kappa(b)
U=1/(C-B)
assert 0<U<1 and U*(C-1)==F(13,45)
print('mild D in (0.27276462,0.27276463); strong D=13/45')

S,e=F(3,5),F(3,40)
x=(1+2*e)/(1+S)
y=1-x
assert (x,y,x-y,S*x-y)==(F(23,32),F(9,32),F(7,16),2*e)
print('bounded real noise example width=7/16')

# Unknown series, with two exact complex samples, both measures on finite positive nodes.
V=lambda t:(F(1),j(t,1),j(t,2),r(t,2)-r(t,1))
T0=[F(1,2),F(1),F(4),F(5)]
t0,t1=F(1,10**8),F(10**8)
Y=[b-a for a,b in zip(V(t0),V(t1))]
W=solve(list(zip(*(V(t) for t in T0))), Y)+[F(1),F(-1)]
T=T0+[t0,t1]
P=sum(w for w in W if w>0)
W=[w/P for w in W]
assert sum(W)==0 and sum(w for w in W if w>0)==1
series=sum(w*r(t,1) for w,t in zip(W,T))
assert abs(series)<=1
for f in [1,2]:
    assert sum(w*r(t,f) for w,t in zip(W,T))==series
    assert sum(w*j(t,f) for w,t in zip(W,T))==0
assert sum(w for w,t in zip(W,T) if t<=1)>F(999,1000)
print('unknown series: exact two-frequency finite witness, gap>999/1000')
```
