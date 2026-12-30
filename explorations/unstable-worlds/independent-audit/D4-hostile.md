# D4 hostile referee report on CLAIM W

## 0. My own list of ways it might fail (written BEFORE opening blind/d1 or blind/d2; only dark.tex read)

1. Unbounded-below operator: exterior reaches the AdS5 boundary, mode is below BF, so each self-adjoint extension has
   an infinite geometric tower mu^2 -> -infinity. "Lowest mode"/"rate at least Gamma" then needs restating; the linear
   evolution may not exist after a light-crossing to the boundary. "Growing mode supported near the wall" is not what
   max-min gives: the true eigenfunction may live outside. Need a localised growth statement.
2. mu^2<0 on dS4 vs growth: friction 3H; flat slicing; Gamma(Gamma+3H)=-mu^2 H^2. Near threshold Gamma<<H: not fatal.
3. Positive norm. A wall ghost can stabilise a tachyon at the classical linear level (2x2: K=diag(1,-1),
   V=[[-1,b],[b,-5]], b^2=6 gives mu^4-4mu^2+1=0, both roots positive). So the hypothesis is essential. BUT a wall
   with kappa negative squares can absorb at most kappa negative directions, and at HL~1e-31 there are dozens.
4. 3_0 of U(2) also lives in 10, 10bar, 27...; KK gravitons and massive vectors in the 8; M5 radial displacement l=1;
   chiral 2-form at l=1. Is the kinetic matrix positive? Controlled by O(delta) wall coupling?
5. Absorbing walls: a purely absorptive (non-self-adjoint) condition psi~z^{2-i nu} supports no growing mode at all.
   Closed-system argument: a positive-norm bath enlarges Hilbert space and cannot remove a negative direction.
6. Background: wall sources 1_0 of the SAME below-BF mode; regular interior solution falls as e^{-2 rho}, i.e. grows
   inward e^{2d}; amplitude 1e-32 becomes O(1) at d~37 L < rho_w~71 L. The interior core need not be the vacuum.
7. 11D: wall localised in F6; 5D description invalid within ~R~2L. Need a buffer.
8. Interior vacuum: is it in the same family, and is the mode still there? (flux n1-1 -> yes, shift O(delta)).
9. B and nucleation: false vacuum itself has infinitely many negative modes on H^5 (inf spec(-box+m^2)=4+m^2<0), so
   the "extra negative modes when rho_w>rho_*" criterion is not the right one: bounce is ill-defined regardless.
10. A cut-off could stabilise the parent only if a few L from the centre.
11. Triviality: "conformality lost"/Efimov/Miransky range condition log(z_IR/z_UV)>pi/nu is textbook; any flux-AdS
    decay with a below-BF mode has the same fate.
12. Linear instability does not fix the end state; may saturate in another vacuum.
13. Existence of the mode is conditional on G36.

(Sections below written after reading d1 and d2. Scripts: t1.py, t2b.py, t3.py, t4.py, all own code. t2.py is an earlier version:
its test A overflowed and it was stopped; t3.py's branching function had a hypercharge slip, corrected in t4.py. Both kept.)
Labels: PROVED = argument written here, unrefereed; NUMERICAL; ARGUMENT = physical/parametric, not a proof.

## 1. Attacks and outcomes

### (1) Max-min, unboundedness, dynamics
* Max-min survives: C_c^inf(interior) is in the form domain with quotient >= and arbitrarily near the Dirichlet value. Bounded or not below,
  spec(A) meets (-inf, mu2_D]. HOLDS.
* "Growing perturbation supported near the wall inside" is NOT what max-min gives; the eigenfunction may sit outside.
  Repair (PROVED, for a cut-off exterior so that A is bounded below): let u0 be a unit trial profile supported in the interior slab,
  <u0,A u0> below the value mu2 that corresponds to rate Gamma' (any Gamma'<Gamma). Start at the throat, at rest, homogeneous on S^3. Each spectral component obeys
  c''+3H tanh(Ht)c'+lambda c=0, c(0)=1, c'(0)=0. lambda>=0: c'^2+lambda c^2 is non-increasing, so |c|<=1. lambda<0: c grows, faster for larger |lambda|.
  Hence <u0,u(t)> >= w c_{Gamma'}(t) - 1, w>0: the field's projection on a profile INSIDE the bubble, near the wall, grows at >= Gamma'.
  NUMERICAL (t2b A): 24 random positive-norm walls with 5 wall fields; the projection never grew more slowly than the Dirichlet rate (min ratio 1.24).
* No cut-off: extensions unbounded below (limit-circle, geometric tower). Then the linear evolution generally ceases to exist once a signal
  reaches the AdS boundary (overlap with rate-G states falls only like e^{-Gz}). So "at least Gamma" is not the full story: either a cut-off/UV
  completion exists or the linear problem is not even well posed. Not a rescue.
* mu2<0 -> Gamma(Gamma+3H)=-mu2H^2>0. The field is SU(3)-charged with zero background, so it is gauge invariant at linear order;
  growth is in proper time of wall-comoving observers. Friction and dilution are O(HL/x_nu) ~ 1e-30. The rate at depth s is the redshifted same mode. HOLDS.
* Very near threshold Gamma<H is harmless. "Fatal within a Hubble time" (Gamma>110H) moves -4.00200 only to -4.0023 (t1).

### (2) Positive norm; the 3_0 channel
Contents of (3)_0 under U(2) (t4, branching count): one copy in each of 8, 10, 10bar, 27, 35, 64... So D1's "cannot mix with..." needs narrowing:
 - bulk: KK scalars, longitudinal parts of massive KK vectors, helicity-0 parts of massive KK gravitons, in all those irreps. All have positive norm in the vacuum
   (Fierz-Pauli/Proca). The massless SU(3) gauge fields' 3_0 are the unbroken SU(2) vectors: no physical SO(4,1)-scalar. The broken ones (2+2bar) are the ones Higgsed by the wall.
 - wall: the l=1 harmonic on S_1 of the RADIAL M5 displacement IS a 3_0 (D1 bottom line 3, "cannot mix with wall bending", is true only for l=0);
   l=1 of the reduced 2-form (massive). CP^2-normal displacements are doublet x integer l, i.e. half-integer isospin, hence never 3_0.
 - excluded: the massless 5D graviton, the l=0 bending mode, the dark-bubble inverted-source sector (all U(2) singlets).
Sign (ARGUMENT, not a proof): one M5, bulk coupling delta~1e-32. As delta->0 the physical phase space is (positive bulk)+(M5 with T>0); mixings are O(sqrt delta)
at wavelengths >> l_P, and the signature of a non-degenerate form is stable under small perturbations. The gauge-fixed 11D constraint analysis with the M5 has not been done.
The positivity hypothesis is ESSENTIAL but weakly so:
 - A ghost can stabilise a tachyon (NUMERICAL counterexamples, t4, flat wall nu=1.398, depth 2.3 vs threshold 2.247): wrong-sign boundary kinetic term 2/84,
   negative-kinetic wall field 1/1176. None at depth >= 2.6 (0 of about 3700).
 - New restriction (PROVED, one channel, field coupled to the boundary value): a wall ghost with bare mass^2 M > mu2_D cannot remove the mode.
   D(x)+s+c^2/(M-x) runs from +inf (x->-inf) to -inf (x->mu2_D^-) and is continuous there, so it has a root. Only a ghost already growing faster than Gamma can do so. (t4 'pos': 0/1176.)
 - I checked D2's Pontryagin argument: correct. kappa negative squares leave a growing real mode if kappa<N_D; N_D = 15,31,33,37,40 at the benchmark (reproduced).
   No violation in 450 random cases with N_D=3, kappa=1,2 (300 of them inside the hypothesis); a weak test, since those ghosts all had positive bare mass^2.
   So hypothesis "positive norm" can be replaced by "fewer than N_D (>=15) negative-norm modes per dS4 harmonic in the 3_0 channel".
 - Cut-off mixed conditions (B=(eta/q^2)A, 2511.21362/2606.20942) are stated for the metric only. Even copied to a KK scalar it adds one pole: at most one negative square.
 - An absorptive outer condition is not self-adjoint, but any closed completion with positive-norm bath is covered.

### (3) Is the interior the vacuum?
NOT to the centre, if the M5 sources the 1_0 of the 8 (allowed; coefficient still uncomputed). Tail J e^{2s} at depth s (units L), J~1e-32:
1e-6 at s=30, 1e-2 at s=34.5, O(1) at s=37, versus rho_w=71. Beyond that the core is an unknown non-linear flow, possibly singular.
With a cut-off the inner amplitude is generically O(J) at the wall (t3: |b|/J ~ 0.3-5), with isolated fine-tuned zeros where the interior stays exact vacuum.
So a consistent SO(4,1) background is neither shown nor excluded; "interior AdS5 vacuum with its centre" is unjustified in MTV if J is nonzero.
Claim W survives: only an undisturbed slab is needed (Dirichlet at both ends). Slab depth > pi/nu = 2.25 / 1.76 (nu=1.40 / 1.79), 4.68 (m2=-4.45).
NUMERICAL (t2b C): depth pi/nu+1 already gives >=99.6% of the full rate. First-order shift of Gamma^2 from the tail: 1e-31 to 7e-29 per O(1) cubic coupling.
The mode's weight lies 1.4-3.9 L behind the wall. Existence of the background as far as the slab is an assumption, not a result.

### (4) Time dependence
At the throat the bubble radius is 1/H ~ 4e30 L and adot=0; ~110 e-folds take 110/x_nu ~ 3e2 to 9e3 L (4e-11 to 1e-9 s), during which the radius changes by a relative ~1e-53 or less. HOLDS.
The benchmark H relies on MTV's epsilon. If D1's O(delta) shift is right (HL ~ 6e-17, rho_w=38), the thresholds are -4.0072 (existence) and -4.009 (Gamma>110H). Quote "-4.01" to be safe.

### (5) 11D wall thickness
The M5 field is (l_P/r)^3: at r=0.1R it is ~1e-29. The disturbance is confined to microscopic r; the L/R~0.54 objection is about 5D *resolution*, and the theorem
allows arbitrary wall couplings to every KK level, so no O(L) buffer is needed. If one insists on excluding d (units L):
threshold rho_w - d > rho_*, rate (x_nu/L) e^{-d} in wall time. d=1,2,3,5: -4.45: .0044,.0016,.0006,8e-5; -5.955: .067,.025,.0091,.0012; -7.2: .127,.047,.017,.0023 (per L).
Mass threshold at d=3: -4.0022; d=10: -4.0027. Still Gamma/H > 1e26.

### (6) Interior vacuum
n1->n1-1 keeps integer fluxes on the same curve Sigma=0, shifted by O(delta); nu shifts by O(delta). HOLDS (given the mode on an open neighbourhood). Nested later bubbles matter only within the slab.

### (7) Nucleation, instanton
* B: independent quadrature agrees, B=24 pi^2/(l4^2 Lambda4)=2.7e122 (t1).
* Parent time "~L x log" hides 1/x_nu: it is (L/x_nu) ln(1/phi0), ~9e3 L for -4.45, ~3e2 L for nu~1.8, for a Dirichlet cut-off (softer/larger cut-off: faster). HOLDS WITH CHANGES.
* "Extra negative modes when rho_w>rho_*" is true for the interior ball but is the wrong criterion: on H^5 inf spec(-box+m^2)=(4+m^2)/L^2=-nu^2/L^2<0, so the FALSE VACUUM
  itself has infinitely many negative modes, for every rho_w. Coleman's one-negative-mode test presupposes a local minimum. Correct inference: exp(-B) is not a decay rate of
  a metastable state at all. It does NOT show that bubbles cannot form.
* Thermal effects: detector temperature sqrt(k^2+H^2-k^2)/2pi = H/2pi, negligible.

### (8) Cut-off stabilising the parent
Static Dirichlet threshold (t1, reproduces D2): sinh r_c = 97 (-4.45), 7.2, 6.0, 4.7, 4.1 (-7.2). A cut-off enclosing the bubble has sinh r_c > 1/(HL) ~ 4e30. Excluded. HOLDS.
### (9) Truncation analogues
Slices shorter than pi/nu (0905.4752), stiff-brane slices of AdS (0912.2111, BF-respecting fields), hot/large horizons, and rotating AdS2 throats (1012.4805; non-monotone energy).
All need a short throat or non-positive energy; neither applies. (Sources as opened by D2; I did not reopen them.)
### (10) Triviality
Largely yes. A long throat below BF is unstable whatever caps it (Miransky/Efimov log(z_IR/z_UV)>pi/nu), so W applies word for word to any flux-AdS decay with such a mode.
The parent's instability alone already removes metastability. W's content is only: "the wall is not a loophole", with the exact dS-sliced threshold. No new-physics claim should rest on it.

## 2. Verdicts
| part | verdict |
|---|---|
| Threshold tan(nu rho_*)=nu tanh rho_* | HOLDS |
| "Any wall" instability | HOLDS WITH CHANGES: assume a slab of depth >rho_* (ball) or >pi/nu (late-time slab) behind the wall is the vacuum; exterior has a cut-off or is worse; positive norm, or < N_D negative squares |
| "supported near the wall" | HOLDS WITH CHANGES: "whose projection onto a profile supported inside, within a few L of the wall, grows" |
| Rate x_nu/L | HOLDS (x_nu = .0120 / .183 / .346 for -4.45 / -5.955 / -7.2); a lower bound |
| m2L2 < -4.002; Gamma/H | HOLDS WITH CHANGES: existence only, conditional on MTV's epsilon; say -4.01. Gamma/H ~ 5e28 to 1.4e30 |
| Positivity in the actual model (3_0) | UNDECIDED as a theorem; strongly supported by weak coupling and by N_D>=15 |
| Interior vacuum down to the centre | FAILS if 1_0 is sourced (UNDECIDED: coefficient); not needed |
| Parent time, B | HOLDS WITH CHANGES ((L/x_nu) log); B HOLDS |
| Instanton negative modes | HOLDS WITH CHANGES: false vacuum already has infinitely many, for all rho_w |
| Interpretation | HOLDS WITH CHANGES: "unless the endpoint is shown to be benign" is right; "ruled out" is not |

## 3. Strongest statement I would sign
"Suppose, as G36 finds, each vacuum has a positive-norm scalar in the 8 with m2L2=-4-nu^2. At late times (HL -> 0), if the background is that vacuum to within small corrections for a
depth D>pi/nu AdS radii behind the wall, and the closed linear problem is self-adjoint with fewer negative-norm modes per dS4 harmonic than the slab has Dirichlet negative modes
(in particular, with none), then the bubble is linearly unstable. With no negative-norm modes the U(2)-triplet part of the mode, projected on the slab, grows at least at the slab Dirichlet rate,
which is within a percent of x_nu/L for D>=pi/nu+1. For the published benchmark this is >1e28 H. No local wall coupling evades it. The parent is unstable by the same mode for any cut-off large enough to contain the bubble, so exp(-B) is
not its lifetime. The end state is not determined."
Note for a slab, N_D must be counted for the slab: D=30 (tail <1e-6) gives floor(30 nu/pi)=6 (-4.45), 13 (nu=1.40), 17 (nu=1.79), not 15-40. Use these smaller numbers if the 1_0 is sourced.

## 4. Strongest specialist objection
"The parent is already perturbatively unstable, so there is no metastable vacuum and no bubble to analyse; the wall theorem is a corollary of textbook BF physics. And where it would matter, you have
assumed the two hard things: a background (the M5 sources the same tachyonic multiplet, whose tail is non-linear ~37 L in) and a quadratic action for a wall whose gravity uses unexplained
mixed boundary conditions." Answer: the slab version removes the first; U(2) selection plus counting makes the second mild; neither replaces a derivation. The value lies in the G36 mode itself.

## 5. Not checked here
G36's spectrum; the source coefficient J; the M5+11D constraint quadratic action at l=1; D1's epsilon shift; non-linear endpoint.
