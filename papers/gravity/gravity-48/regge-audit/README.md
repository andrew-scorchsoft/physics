# Independent check of the spin-2 Regge claim

30 December 2026. This is a computational check of the tree-level leading power, the public notebook's contact convention and the scope of the proposed correction to JHEP 05 (2024) 139. It does not establish UV consistency or audit the dispersion bounds in Gravity 48. The notebook was read as source. No Mathematica kernel or intermediate .mx files were used.

## Reproduce

Use Python 3.12 with the versions in requirements.txt. From this directory, run the following commands. The arXiv download supplies just the notebook needed by the rank and contact checks. The symbolic action calculation runs independently.

```sh
python -m pip install -r requirements.txt
mkdir -p original
curl -fLsS https://arxiv.org/src/2311.00022 -o src.tar.gz
tar xzf src.tar.gz -C original all_computations.nb
sha256sum original/all_computations.nb
python decode.py
python rank.py
python bounds.py
python potential.py
python vertices.py
python amplitudes.py
python elastic.py
python solve.py
```

The notebook SHA-256 is c4ee213ff5ec7cdefd57f6b634f5a55fb7bca9cd3cd22c4aa5969ed614abf268. The source file stays local. The [summary of the run](checks.txt) records the principal checks. The scripts [regge.py](../regge.py) and [notebook_sign.py](../notebook_sign.py) in the parent directory implement the earlier numerical tests. This directory contains a separate OpenAI Codex implementation. The audit used the original sources before opening the Gravity 48 manuscript. The proposed answers were visible in the request.

## A short check using Appendix E.2

Let Uᵢⱼ = (εᵢ·pⱼ)(εⱼ·pᵢ) Bᵢⱼ Bₖₗ², with k,l the complementary pair. The worked example in JHEP Appendix E.2 is A₁A₂B₁₂B₃₄² − A₇(A₄+A₈)B₃₄B₁₂². For the physical outgoing momenta, A₄+A₈ = ε₄·p₃. Substituting positive-energy p₄ for A₇ therefore gives U₁₂ − U₃₄, which changes sign under (13)(24). Using −p₄ for A₇ gives the invariant sum U₁₂ + U₃₄. The reduced variables contain no explicit p₃. The outgoing polarisation conjugation cannot supply the missing momentum sign.

## Rank

The relevant notebook source lines are 153–443 (transpositions), 612–4324 (seeds and invariant selection), 4355–4490 (momenta), 5034–11710 (trace substitutions). decode.py extracts tokens from boxes for targeted checks only. It is not a general Mathematica interpreter. rank.py checks the six rule matrices and reverses the trace substitutions into monomials. It constructs the whole seed space by multidegree and uses the sum over the Klein four group. Repeated group averages in the notebook give proportional columns. Different choices of pivots or column ordering do not affect rank.

For an in-plane transverse unit vector T, normal Y and longitudinal unit vector L, use z(w)=(1-w²)T+i(1+w²)Y+2wL. This vector is null and transverse. The five polynomial coefficients of z tensor z span spin two. Evaluation at five distinct values per leg amounts to invertible interpolation. The imaginary unit on Y is absorbed into a minus sign in the inner product in rank.py. E, k and m are integers and the angle has rational sine and cosine. Overall powers of denominators are cleared.

At the supplied sign, bounds.py reconstructs four candidate relations by modular interpolation. It verifies them over the integers by multiplying each into the entire symbolic matrix. All four products vanish identically. The submatrix at free coordinates 35, 110, 172 and 200 (zero-based) is 8(1+x)² times the identity. Together with an exact specialisation of rank 197 this proves generic rank 197.

For the corrected sign the invariant-space dimension is bounded by the trace of the parity and Klein group projector. Identity gives 625. Each nonidentity double swap gives 25. Reflection alone gives 1 because there are three even and two odd single-leg states. Reflection with each double swap gives 25. The average is 97. Exact specialisation attains it. Both rank statements concern generic kinematics, allowing linear relations with momentum-dependent coefficients.

## Action and amplitude

The metric signature is (-+++), m=1, and both backgrounds are Minkowski. Use the action with EH coefficients Mg²/2, Mf²/2 and potential coefficient -m² Mstar² as in the note. Set r=Mf/Mg, g=eta+G+rH, f=eta+G-H/r. Factor out (Mg²+Mf²)/2. Let a=beta1, c=beta3, beta2=(1-a-c)/2, beta0=-3a-3beta2-c and beta4=-a-3beta2-3c.

potential.py expands the eigenvalue formula for X=(eta+G)^(-1)H. For each subset S of the four eigenvalues multiply beta_|S| by the product of sqrt(1-y_i/r) inside S and sqrt(1+r y_i) outside S. Multiply the sum by -2r²/(1+r²)² and the volume factor of eta+G. The expansion starts with ([X]²-[X²])/4. The output labels are trace partitions. Independent coefficient matching gives, with R=r-1/r, delta=(a-c)(r+1/r), C=(a+c)(r+1/r)²+4R delta, the following terms relevant to the vertices.

* GHH on two transverse traceless external massive legs gives [GH²]/2 - [G][H²]/8.
* HHH with two such legs uses (delta+6R)[H³]/24 - (delta+5R)[H²][H]/16.
* HHHH with four such legs uses -(C+14R²+8)[H⁴]/64 + (C+11R²+4)[H²]²/128.

vertices.py generates the EH terms from the connection-squared form, expanding the three inverse metrics and determinant. The coefficients for GHH, HHH and HHHH are 1, R and 1+R². The GHH current passes an exact Ward check. Its on-shell transverse traceless contraction gives half the square of F contracted with the massless polarisation vector (F defined below).

amplitudes.py includes all three exchanges of each species and the four-field contact term. It contracts currents with symmetrised P tensor P minus the trace product divided by two or three. P=eta for massless exchange and P=eta+qq for massive exchange. The relative propagator factor is 2/(q²+m_internal²) in these field conventions. The overall normalisation for external canonical states is restored in elastic.py.

The polynomial variables are x=s/4-1, b=-t/4, E²=x+1 and D²=b(x-b). Each z is scaled by sqrt(x), giving an overall x⁴. The full unnormalised generating amplitude is F/(384 x⁴ dg dh) in the code, where dg and dh are products of the three channel denominators. The numerator has separate degree at most four in each helicity variable. After reducing the two square roots, a monomial x^n E^e D^d has fixed-b degree n+(e+d)/2. Holding b symbolic tests all fixed negative t. Each helicity has a common radical parity. Degrees are generic and can drop at special parameters or momentum transfers.

[powers.csv](powers.csv) gives the leading exponent for every helicity assignment. The last two legs are conjugated. The word zero means an identically vanishing component for that choice. The elastic script checks the six a2 and a3 entries in the note with the stated crossing-centred variable. It also gives the exact +2,+2 elastic amplitude at t=-1, r=1, beta1=beta3=0. Its leading power is two and its finite logarithmic slope at s=100 is approximately 2.03204.

## Contact completion and the printed imaginary branch

For transverse null vectors z1,z2 define Z=z1.z2, q=p1+p2, F=Z(p1-p2)/2+(z1.p2)z2-(z2.p1)z1. The contacts in solve.py are sums over all 24 permutations. The first five keys are double trace, single trace and their indicated momentum products. A tuple (n,a,b) gives a chain of n tensors in permuted order with momenta from slots a and b at its ends (slots start at zero). The remaining tensors form a closed trace. The 32 candidates span nine amplitudes and eight directions in the growth constraints.

For unit exchange current FF, take the coefficients below, leaving all other keys at zero. The exchange is J P J divided by q² with the standard massless trace subtraction, summed over channels. The second column of coefficients uses the symmetrised notebook current FF+Z²qq/4, corresponding to notebook couplings (1/2,1,1). Its physical three-point coefficients are (1,2,1). Both completions are verified by direct polynomial substitution.

| Key | Conserved current | Notebook current |
|---|---:|---:|
| dt | -3/128 | -1/32 |
| dt12 | -1/128 | -1/32 |
| st12 | 1/4 | 1/4 |
| (2,1,0) | 1/8 | 1/8 |
| (4,1,0) | -1/4 | -1/4 |
| (1,1,1) | 1/4 | 1/4 |
| (4,1,1) | -1/4 | -1/4 |
| (4,2,0) | 1/2 | 1/2 |

The wrong-sign membership check uses two specialisations modulo 1000003. It tests the intersection with the evaluated span, not the full degree-by-degree Mathematica system. The corrected completions are exact over the rationals. In the restricted comparison with massive exchange, mass uses FF and massNB uses FF+Z²qq/4 from the notebook at a3=2a2. At unit massive strength, the latter changes the exchange by Z² Zprime² L(L²+2L+4)/24 in each channel, L=q². This identity is tested symbolically. The polynomial corresponds to terms with up to six derivatives. With the literal current the exchange reaches s^6 and the two-derivative restriction changes the test. A local change of exchange representative is legitimate if the induced contacts are kept. The public notebook's general calculation admits higher derivatives.
