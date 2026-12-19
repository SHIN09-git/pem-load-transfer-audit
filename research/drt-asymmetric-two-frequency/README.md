# Stage 02 — logarithmically symmetric two-frequency rules are suboptimal

**Research note, author self-check, not independently reviewed.** Follow-up to [the one-frequency result](https://github.com/SHIN09-git/pem-load-transfer-audit/blob/57922ab56d26f81646aadc318bd7bfc63738b6de/research/drt-band-identifiability/README.md). Positive Debye spectra, known total mass R and calibrated series term, known a priori spectral gap. Mathematical certification only; no PEM experimental data, chemistry assignment, or global optimum among arbitrary frequency pairs. [Parametric optimal EIS design](https://www.sciencedirect.com/science/article/abs/pii/S0013468612015514) is a related objective but uses a different information criterion. No claim of literature priority.

## Setting and exact solution in the reciprocal family

Set x=τ/sqrt(ℓu), S=(u−ℓ)/(u+ℓ), t=(1−x²)/(1+x²). Then t belongs to [-1,-S]∪[S,1] (use limiting endpoints; equivalence to finite positive supports follows from compact truncation as in the one-frequency note). Define g=sign(t), so band mass is ∫(1+g)/2 dμ. The exact noiseless worst-case band ambiguity for a fixed design is R times the uniform distance of g to the span of constants and measured kernel components: apply the signed-measure duality from the first note to (1+g)/2. The argument applies to any finite-dimensional span, even if a basis is reduced to remove dependent columns; evaluation at a finite collection of admissible points detects all remaining coefficients. For instance, if point evaluations did not span the dual, a nonzero function would vanish on all finite points and hence on the compact set.

Logarithmically symmetric (reciprocal) design means scaled frequencies w and 1/w, where w=ω sqrt(ℓu). Assume w>1 and put h=(w²−1)/(w²+1), q=h²∈(0,1). The real and negative imaginary kernel components at w are (1−h)(1+t)/(2(1−h t)) and sqrt(1−h²)sqrt(1−t²)/(2(1−h t)). The partner replaces h by −h. The span is reflection-invariant; averaging p with −p(−t) never increases error for the odd target. The resulting odd subspace is exactly the span of t/(1−q t²) and t sqrt(1−t²)/(1−q t²); these follow by antisymmetrizing the respective real and imaginary terms, using h≠0. Thus on S≤t≤1, put z=sqrt(1−t²), 0≤z≤L=sqrt(1−S²). The minimax problem is to approximate 1 by a line divided by
`
A_q(z)=1/sqrt(1−z²)−q sqrt(1−z²).
`
This A_q is positive and strictly convex (both 1/sqrt(1−z²) and −sqrt(1−z²) are convex and the first strictly so). Write C_q for its endpoint chord. The sharp error is e_q=(M_q−1)/(M_q+1), M_q=max_{[0,L]} C_q/A_q. Indeed line 2 C_q/(1+M_q) achieves bounded error with alternation at the two endpoints and any interior ratio maximizer. A strict improvement would force two zeros in a nonzero affine difference. The width for band mass is R e_q, not 2R e_q.

For 0<z<L, C_q/A_q strictly increases in q. With λ=z/L, chording A_q=C_0−q C_B where B(z)=sqrt(1−z²) and C_B is its endpoint chord gives the derivative sign of C_0 B²−C_B. The latter is
`
(1−S²) λ(1−λ) [1/S + λ(1/S−1)]>0 .
`
Every maximum is interior, so M_q strictly increases. Therefore the infimum over distinct reciprocal pairs occurs as w→1, never achieved by distinct reciprocal pairs. A repeated frequency with perfect identical observations is not the derivative experiment and just gives the original one-frequency width. For the coalescing limit q=0, put k=(1/S−1)/L. M_0=max (1+kz)sqrt(1−z²) and its interior critical point satisfies k−z−2kz²=0. This limit concerns exact data: resolving nearly equal frequencies can require unstable subtraction in noise.

## Strict, rationally certified asymmetric improvement

Take ℓ=1 and u=4 in the same time units, so S=3/5 and L=4/5. Then evaluating the last maximum at z=1/2 gives M_0 ≥17 sqrt(3)/24 >11/9, and thus *every distinct reciprocal design has worst-case width above R/10*. Duplicated center has width R/4. In contrast, choose w=(3/2,2), or angular frequencies (3/4,1) in inverse time. Neither is the center; both lie on the faster side. With r_w=(1+(wx)^2)^{-1}, j_w=wx r_w, use the sign approximant
`
p = -917/1000 + (12251 r_1 - 2991 j_1 - 10333 r_2 + 1190 j_2)/1000.
`
The subscripts label the first/second frequency. The checker below certifies |g−p|<17/200 for every x in [0,1/2]∪[2,∞]: multiply the two inequalities on each band by the positive common denominator, use x→1/y on the right to compactify, and certify positivity of each resulting quartic by its positive Bernstein coefficients on all 32 subintervals of [0,1/2]. This is an exact uniform certificate, not sampled LP accuracy. Thus asymmetric width <0.085R <0.1R. A grid LP helped find coefficients but is not used in the proof. No optimality is claimed for this asymmetric pair.

This comparison survives a small deterministic componentwise noise box: each measured real and imaginary component has absolute uncertainty ε around common observations, with no independence required. The compatible-band width for this particular asymmetric design is bounded above by 0.085R+26.765ε (use p/2 as the band estimator). If ε≤R/2000, this is ≤0.0983825R, still less than the reciprocal family's noiseless lower bound. This calibrated additive model is not a device guarantee, and no relative-noise or model-mismatch claim is made.

## Replay

From this directory, run `awk '/^```python$/{p=1;next} /^```$/{if(p)exit} p' README.md | python3 -`. Standard-library exact rationals; expected last line: `asymmetric width <17/200; all reciprocal designs >1/10`.

```python
from fractions import Fraction as F
from math import comb

def p_add(*coeffs):
    n=max(map(len,coeffs))
    return [sum(a[i] for a in coeffs if i<len(a)) for i in range(n)]
def p_mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def scale(a,c): return [c*x for x in a]
def bern(a,l,h):
    n=len(a)-1
    # p(l+h s) in power coefficients, then convert to Bernstein on [0,1].
    c=[sum(a[i]*comb(i,j)*l**(i-j)*h**j for i in range(j,n+1)) for j in range(n+1)]
    return [sum(c[j]*F(comb(k,j),comb(n,j)) for j in range(k+1)) for k in range(n+1)]

w1,w2=F(3,2),F(2)
c,u,v,p,q=[F(x,1000) for x in [-917,12251,-2991,-10333,1190]]
D1,D2=[F(1),F(0),w1*w1],[F(1),F(0),w2*w2]
D=p_mul(D1,D2)
N=p_add(scale(D,c),p_mul([u,v*w1],D2),p_mul([p,q*w2],D1))
e=F(17,200)
for sign in (1,-1):
    A=p_add(scale(D,e+sign),scale(N,-1))
    B=p_add(scale(D,e-sign),N)
    if sign==-1: A=A[::-1];B=B[::-1]  # multiply p(1/y) by y^4
    hh=F(1,64)
    z=min(v for P in [A,B] for k in range(32) for v in bern(P,k*hh,hh))
    assert z>0
    print(sign, 'positive Bernstein minimum',z)
# M0 >= 17*sqrt(3)/24 > 11/9, so e_reciprocal > 1/10.
assert F(17,24)**2*3 > F(11,9)**2
print('asymmetric width <17/200; all reciprocal designs >1/10')
```
