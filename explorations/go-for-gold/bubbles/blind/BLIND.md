# Blind check: PSD matrix criterion for regularity of multi-centre STU solutions

**Verdict: TRUE in both directions (proof below, not refereed). Regularity is constant along connected components.** I did not search for prior art.

## Setup and scope
- From Bates-Denef hep-th/0304094: `*dω=<dH,H>` (3.5), e^{-2U}=Σ(H), bubble equations (3.9). Their diagonal discriminant (4.10) equals det T exactly. |T12−T21| gives their value 19 for (4,0,1,0),(0,1,0,4). So no stray factors.
- Closed form: ω = −2Σ_{a<b} <Γa,Γb> ya×yb / [ra rb rab (ra+rb+rab)], ya=x−xa. It matches their (4.21) to 15 digits; finite-difference curl agrees to 5e-8.
- Assumed: T(h,h)>0; black holes have T(Γa,Γa)>0; a fluxed D6 is Γ=v⊗w with w null, and lim r·I4>0 there (smoothness).
- For a D6 only the v component of M is non-trivial, so M_red keeps one row for it (two for a black hole).

Put F = T(H,H) + i(n·ω)ε. Regular ⇔ F>0 for every x and unit n.

## Sufficiency (PROVED)
The bubble equations give, up to the sign of n,

F(x) = T(h,h) + Σ T(Γa,Γa)/ra² + Σ_ab [K_ab + i n·A_ab] M_ab,

with K_ab=(ra+rb−rab)/(2ra rb) and A_ab=ya×yb/[ra rb(ra+rb+rab)].

**Lemma.** K+in·A is a positive kernel. K·1+iσ·A = [1+(σ·ŷa)(σ·ŷb)]/(ra+rb+rab). The numerator is a Gram kernel. The other factor is ∫₀^∞ e^{−t(ra+rb+rab)}dt, positive because e^{−t|x−y|} is. Take the Schur product, then the spin-up component along n.

If M≥0, the last sum is ≥0 by Schur (block form), so F ≥ T(h,h)+ΣT(Γa,Γa)/ra² > 0. Minkowski's determinant inequality strengthens this:

√(I4−|ω|²) ≥ √I4(h) + Σ √I4(Γa)/ra².

## Necessity (PROVED)
Assume regular. Split R^{2,2}=R²₊⊕R²₋ and write Hⁱ=(A,B)ⁱ. T(H,H)>0 makes A invertible everywhere. Given va∈R², let φ=ΣΓa·va/ra. Choose λ(x)∈R² so that u=H·λ−φ has u₊=0. Then λ→va at each centre (its v component at a D6) and λ→0 at infinity. Integrating by parts, using d*dH=0 and curl ω=<∇H,H>:

2π vᵀMv = ∫[T_ij ∇λⁱ·∇λʲ + 2ω·(∇λ¹×∇λ²)] d³x + ∫|∇u₋|² d³x.

The first integrand is a quadratic form in ∇λ. It is positive definite exactly when T>0 and I4>|ω|². So M≥0, and equality forces λ=0. Hence **M_red>0 strictly**. The first integral is unchanged by ω→ω+df for tame f, so if any time function t+f(x) works, t itself does.

## Constancy
At fixed charges, with h fixed or varying within T(h,h)>0 and centres distinct: {regular}={M_red≥0} is closed, and ={M_red>0} is open. So it is a union of connected components. One point tests a whole component.

## Numerics
μ = least eigenvalue of F relative to T(h,h), minimised over space (about 6,000-12,000 log-spaced seeds, then local stochastic descent and BFGS; clearly negative seeds stop early). Theory predicts a gap: inf μ=1 if M≥0, and ≤0 otherwise. Never in between.

| test | M≥0, regular | M<0, irregular | mismatches |
|---|---|---|---|
| 2-4 centres (black hole, D6, mixed, scaling) | 891 | 841 | 0 |
| extra scaling | 4 | 39 | 0 |
| aligned black-hole scaling, separations to ~1e-4 | 17 | 2 | 0 |
| end points of adversarial walks | 31 | 38 | 0 |

- 29 further samples were dropped: duplicate charges left the bubble equations unsolved. They showed no mismatch either.
- Closest approach: μ−1 = +6e-12 for M≥0 (infinity, where μ→1); μ = −1.4e-3 for M<0, after 23 walks maximising μ. Smallest normalised eigenvalues: +1.1e-6 and −2.8e-4.
- 1,520 continuous deformations of charges, h and positions from M>0: 603 stayed valid. 917 were stopped, all by I4(h)→0 or I4(Γa)→0. None reached a zero eigenvalue at a valid solution.
- Black-hole scaling samples in the main scan were all irregular. Only the aligned family gave regular ones, so that regime is thinly sampled.
- Decomposition of F: relative error 2e-14. Energy identity on 9 two-centre cases by quadrature: agreement 1e-7 to 5e-6. Sharpened bound: held on all 912 M≥0 samples (before the drop) at the seed points; least ratio 1.0000006.
- An early scan showed one apparent mismatch (three D6, scaling; λ=+0.067, I4−|ω|² ratio −5e-9 at distance 6e-11 from a centre). It is rounding: with the stable measure min μ=1.00 (`t10.py`, full data).

## Caveats
- With T(Γa,Γa)<0, or T(h,h) degenerate, the argument does not apply as written.
- Small black holes with rank-one T are covered by sufficiency only.
- The D6 limit condition is used in necessity.
- "Regular" means t is a time function. Absence of closed timelike curves alone could be weaker.

Scripts: `core.py`, `gen.py`, `gen2.py`, `t1.py` (conventions), `t3.py`/`t5.py` (identities), `t4.py`, `t4s.py`, `t9.py` (scans), `t6.py`, `t7.py` (adversarial), `t8.py` (bound), `t10.py`.
