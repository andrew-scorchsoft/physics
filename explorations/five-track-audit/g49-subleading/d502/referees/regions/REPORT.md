# b4: can another region of moduli space contribute at relative sqrt(g)?

**Answer.** We found no such region. The region chi~1 first enters the constant-F^4 coefficient at relative order g^(7/2), possibly times log g. The Higgs region is exponentially small. The point w=0 has no separate term. No weight-6 insertion gives a logarithm at F^4. So the sqrt(g) term is the single weight-2 insertion integrated over the scaling region, **conditional on H1-H3 below**. This does not say that coefficient is zero, and H2 is not proved for the string density. No specialist has checked this.

Notation: h=chi^2 (SWY (2.22),(2.25): the ND gap L0=h), r=wbar w in SWY's canonical normalisation, string-normalised r_s=g r, b=alpha'^2 g_YM^2/2=g/(16 pi^3), n = number of F marks. By SWY (2.26),(3.3),(3.4) the leading density is

    dZ_n = h^2 dh  r dr  r^4  r^n  exp(-h r - b r^2).                      (1)

## 1. Exact tail of the leading term. PROVED
The 16x16 Pfaffian is r^4, independent of chi (rechecked numerically). Integrating w first gives h^2 I_n(h), with I_n=int r^(5+n) exp(-hr-br^2) and

    I_n(h) ~ (5+n)! h^(-6-n) [1 - b(7+n)(6+n)/h^2 + ...],
    Z_n = Gamma((3+n)/2) b^(-(3+n)/2),
    fraction beyond h=H  <=  (5+n)!/((3+n) Gamma((3+n)/2)) (b/H^2)^((3+n)/2).   (2)

The bound uses exp(-br^2)<=1 and saturates as b->0. In terms of g/H^2:

| F marks | d^6chi integrand | fraction beyond H | chi~1 first enters at |
|---|---|---|---|
| 0 | chi^-12 | 4.08e-3 (g/H^2)^(3/2) | g^(3/2) |
| 2 | chi^-16 | 1.38e-4 (g/H^2)^(5/2) | g^(5/2) |
| 4 | chi^-20 | 5.74e-6 (g/H^2)^(7/2) | g^(7/2) |

## 2. Insertions. PROVED by power counting
A term of weight 2N above leading reduces to g^p r^m h^l with 4p-2m+2l=2N. Exactly,

    int = g^p Gamma(3+l) Gamma((3+n+m-l)/2) b^(-(3+n+m-l)/2)/2,  m-l=2p-N,

so it is g^(N/2) relative to leading. It converges at large chi iff **N < 3+n+2p**, is logarithmic at equality, and is power divergent beyond.

* Fermion integration never gives inverse powers of r or h: sub-Pfaffians are polynomials. Example checked: lambda chi W lambda gives exactly 8i h r^4, so it does not vanish by itself.
* For disk terms of weight 6, all 19 weight-allowed field contents have p=-1,0,1 or 2. p=-1 occurs only for chi^6, chi^3 lambda^2 and lambda^4 over g. Annulus or measure terms of weight 2 have p=0,1.
* These p=-1 terms are absent. A disk with only a D(-1) boundary cannot depend on chi (exact translation) or lambda (goldstino). Repo D475, read afterwards, excludes chi^3 lambda^2 and lambda^4 independently by group theory.
* N=1, p=-1 reproduces the **known log at F^0**. At F^2 the dh exponent is -3 and at F^4 it is -5, so neither has a log. If chi^6/g existed, the new region chi~g^(1/6) would enter F^4 only at g^(7/6). Numerics confirm a finite sqrt(g) term at F^4, and log slope 5!/(3 Gamma(3/2)) at F^0.
* With p>=0 the first possible log is N=3+n: g^(3/2), g^(5/2), g^(7/2) times log g for n=0,2,4. A test factor exp(-h), resummed exactly, shows this: the sqrt(b) coefficient is the naive one, terms N<=6 are all right, then a log with coefficient C(-3,7)=-36 appears.

## 3. The region chi~1 and beyond
**Powers of g.** At fixed chi the connected charge-one integrand is a sum over worldsheets with integer powers of g. Disks with only a D(-1) boundary do not see chi, lambda or F. Disks with only a D3 boundary and F are disconnected from the instanton. So the lowest connected order is the cylinder, g^0, in the normalisation where F couples as F wbar w. Leading F^4 is g^(-7/2) in that normalisation, so the outer region is g^(7/2+integer). A relative sqrt(g) would need an outer density of order g^(-3). No surface has that order. In tau_2, the leading term is tau_2^-2 (SWY (3.15)) and the outer region starts at tau_2^(-11/2). [Standard genus counting, KNOWN; application ours.]

**Photons.** Each canonical photon carries g^(1/2), as in SWY (3.7), both on a mixed disk and on a D3 disk emitting a closed string. That factor is common to both regions. The eight theta give delta^8(q), so p^8 sees only dotted constant F (d367 section 1, an input).

**lambda modes.** All eight are broken by both branes once chi!=0, and must be saturated by the cylinder.
* One massless closed exchange scales as 1/h^2=chi^-4. Its lambda^8 part is the six-dimensional Laplacian squared on a harmonic function, which is zero.
* The IIB superfield says the same: Phi contains theta^8 d^4 taubar, and dotted F sources only delta tau.
* So bulk exchange alone gives no D4F4 at this order. Saturation needs at least two exchanges. They decay like chi^-12 at F^0 and chi^-20 at F^4.

**Exact cylinder** at angle s (flux variable y=tanh(pi s)/pi):

    C(h,s) = -4 int_0^oo dt/t e^(-ht) [theta1(st/2) theta4(0) / (theta1'(0) theta4(st/2))]^2,  nome e^(-t/2)
    lambda^8 top:  T = (pi/tanh(pi s))^4 Lap_chi^2 exp C / 1920.

The theta ratio was rederived here from the spin-structure sum. The dressing that gives T is taken from repo D347 (GEOMETRY eq. 1), so T is conditional on it.
* Small h: C=log[h^2/(h^2+s^2)], the light strings. Large h: C=-y^2/h^2, exponentiated massless exchange.
* In both limits T_n ~ h^(-6-n). The ratio to the light formula goes from 1 to 1/2, 1/6, 1/24 for n=0,2,4. At ten sampled points from h=.02 to 40 its modulus stays below 1.83. NUMERICAL.
* For s!=0, int d^6chi T=0: it is a total derivative with no flux at chi=0 or infinity. PROVED given T. The integral is supported at s=0. Averaged over the auxiliary field, it gives no separate g^(7/2) term at cylinder order. This cancellation is not claimed for other insertions.

**Very large chi.** At chi~1/p the closed propagators feel the photon momenta. The integrals above converge at infinity by powers of chi, so this region gives only extra powers of p beyond p^8.

## 4. Large w (Higgs branch)
With one D3, |W|=r exactly, so the potential vanishes only at w=0. There is no flat direction. PROVED at leading order.
* The fraction with r_s>R is Gamma((3+n)/2, R^2/(16 pi^3 g))/Gamma((3+n)/2), smaller than every power of g. The factor 1/(16 pi^3) is small, so this is only useful at small g.
* A real FI value F moves the zero to W proportional to F/g. The integral with source is entire in F (Gaussian beats exp(F r)), so Cauchy's formula on |F|~sqrt(g) gives the F^4 coefficient without meeting that vacuum.
* Beyond leading order this needs H3. The charge-one BPS bound (action at least 2 pi/g) supports V>=0. It does not by itself exclude another zero.

## 5. The point w=0, chi=0
* C^2/U(1)=R^3, with measure pi d^3W/|W| (SWY (3.13)). After the chi integral the density is |W|^n d^3W for the Pfaffian case, and an insertion multiplies it by g^p r^(2p-N). At N=1, p=0, n=4 it behaves as r^5 dr, so it is integrable.
* A contact term delta^3(W) has the scaling of the chi->infinity end, because hr~1. It would enter at relative g^((3+n)/2), not sqrt(g).
* The stabiliser jumps from 1 to U(1) at w=0. The rigid ghost is Abelian and its volume is a fixed angle (SWY (2.9)-(2.10)), so leading order has no extra singularity. A field-dependent gauge volume 1+alpha h+beta r_s is an ordinary N=1, p>=0 insertion **if it is smooth**. A factor like the orbit length would not be allowed. Smoothness of the corrected volume is assumed in H2.

## 6. Contours
* The auxiliary D integral is an absolutely convergent Gaussian on the contour giving exp(-br^2). D^3/g has p>=0 and is covered. The region D~1 is O(exp(-c/g)).
* Orders of integration agree. With D last, the leading integrand is proportional to d_h^4[1/(h^2+D^2)], whose chi integral is zero for D!=0 and a delta function at D=F. Moments n=2,4 match this Gaussian localisation exactly.
* Expanding in F at fixed h needs |F|<h. So F is expanded first at fixed g, where b r^2 regulates h=0. Expanding the g->0 cylinder in F and integrating down to h=0 is **FALSE** as a method: it diverges as h^-7.

## 7. Conditional theorem
**H1.** For h>=delta, r_s<=delta, the density with n marks is bounded by C g^0 rho(h), where rho h^2 is integrable. (Section 3 supports this; cylinder order is tested.)
**H2.** For h,r_s<=delta, the density is leading + one weight-2 insertion (p>=0) + R, with |R| <= C exp(-(hr+br^2)/2) sum g^p r^(5+n+m) h^(2+l), finitely many terms, each with N>=2, p>=0, l>-3 and N<3+n+2p (higher weights can be lowered to these using h,r_s<=delta).
**H3.** For r_s>=delta the density is O(exp(-c/g)).

Then the F^4 coefficient equals leading x (1 + c sqrt(g) + O(g)), with c the convergent integral of the weight-2 insertion over 0<h,r<infinity. PROVED under H1-H3: the formula in section 2 bounds R by O(g), and extending the limits costs O(g^(7/2)) by (2).

H2 may be weakened to allow |log h| or |log r_s|. A log already present in a vertex would give sqrt(g) log g from the scaling region itself. That is a question about vertices, not about another region.

## 8. Not established
* H2 for the true string-field density, including uniformity as h->0, smooth gauge volume and source terms. Repo D347 (JOINT-REF) describes a bump *inside* the scaling region which changes F^4 and is invisible at fixed chi. Region counting cannot exclude it.
* H3 beyond the leading potential.
* The value of c.
* The cylinder dressing formula for T, which is borrowed and not rederived.

## Failed attempts
* Our first lambda chi W lambda insertion seemed to miss h r^4. That was too coarse a finite difference, now fixed.
* Checking the h->0 flux by finite differences was swamped by noise. It now uses derivatives under the integral.
* A first guess that the lambda^8 cylinder would decay only as F^2/chi^8 is **FALSE** for dotted flux, by harmonicity.

Run `python3 check_regions.py` (27 checks) and `python3 check_annulus.py`. Each exits nonzero on failure.
