# K14: do gravity's infinite symmetries fit together with both graviton spins?

Domino K14, for problems Q0409 and Q0114. Work done on 27 December 2026 by one agent. No specialist and no second agent has checked it.

## Verdict: stop. Both halves are already answered in print

| Question | Answer | Label |
| --- | --- | --- |
| Tree level, all limits holomorphic, any mix of helicities | The rules are consistent | KNOWN (2211.09151, 2407.13558), re-derived and checked here |
| One loop, all limits holomorphic, both helicities kept | The rules are **not** consistent | KNOWN (2211.06417), for first-order deformations of self-dual gravity |
| Mixing holomorphic and antiholomorphic limits | This test says nothing: the answer depends on where and in what order you take the limits | NUMERICAL, with a short argument |

Nothing here meets the bar of a real step forward, and nothing here is a find. The domino's entry missed 2211.06417, which answers the loop question almost word for word.

## 1. The exact criterion

Write p_i = λ_i λ̃_i with λ_i = (1, z_i), and treat z and z̄ as independent. The test in 2211.09151 (section 3, eq. `dblmom`) is

(Res_{z2→z3} Res_{z1→z2} − Res_{z1→z3} Res_{z2→z3} + Res_{z2→z3} Res_{z1→z3}) A(1,2,3,…) = 0.

It is the Jacobi identity for operators 1, 2, 3. All three limits are holomorphic: z's come together and z̄'s stay apart. The left side equals minus the double residue on the three-particle pole (p1+p2+p3)² = 0. That gives the paper's theorem, for massless bosons "of any helicity" at tree level:

> The test fails if and only if some four-point amplitude A(1,2,3,I) has a non-zero part of angle-bracket weight −1 (angle brackets on top minus those below).

## 2. Prior work

Opened in TeX unless marked.

- **2211.09151** (Ball). The criterion. It also shows that soft limits do not commute, so the "soft first" version is order-dependent.
- **2407.13558** (Ball, review). On gluons: "there is no need to restrict attention to positive helicity. There is a consistent holomorphic current algebra involving gluons of both helicities." It then says similar steps for Einstein gravity give "another consistent holomorphic current algebra".
- **2309.16602** (Ball, Hu, Pasterski). Three-graviton holomorphic splitting. The three-particle pole cancels in gravity, shown for +++.
- **2108.07763** (Himwich, Pate, Singh). Tree product rules for all spins.
- **2601.04329** (Calkins, Pate). Multi-particle tree products for all graviton helicities, including overlapping holomorphic and antiholomorphic poles.
- **2211.06417** (Bittleston, JHEP 01 (2023) 018). One loop with both helicities: "The 1-loop holomorphic collinear singularities do not form a consistent chiral algebra." See section 4.
- **2311.01364** (Ball, Spradlin, Srikant, Volovich). Says the one-loop algebra "fails Jacobi", citing 2211.06417. Also: "we cannot apply the double residue condition at one loop due to the non-analytic structure of the OPE". With supersymmetry the double poles vanish.
- **2310.16687**. Loop-exact graviton splitting, but "only for the OPE of positive helicity gravitons. The OPE for opposite helicity gravitons is left for future exploration."
- **2604.12854** (Pranzetti, Salluce). A bracket of charges, not a test on amplitudes. The mixed bracket closes at linear order if one helicity is kept to the wedge sector. Jacobi is proved there for two charges of one kind and one of the other, given one assumption. The opposite case is left open.
- **2403.10443** (gauge theory, one-loop soft currents) and **2403.13053** (source of Q0409, logarithmic soft theorems). Neither tests mixed-helicity associativity.

**Searched:** INSPIRE citers of 2211.09151 (40), 2310.16687 (27), 2604.12854 (5), 2403.10443 (20) and 2211.06417 (59), by title; INSPIRE and arXiv abstract searches on celestial with associativity, Jacobi, mixed or opposite helicity; three Zenodo searches; one web search. We did not search GitHub.

## 3. Tree level: it holds for every helicity choice

**From the splitting functions (PROVED, short; the result is KNOWN).** With λ_i = (1, z_i), every non-zero holomorphic splitting is [12]/⟨12⟩ up to one constant, and λ̃ just adds. It is the same for ++→+ and +−→−. There is no holomorphic −−→anything, and no holomorphic +−→+. So:

- **+++ and every ordering of ++−:** each ordered double residue is a product of brackets times the same amplitude A(1+2+3, …). The sum is
  `[12]·([13]+[23]) − [23]·([12]+[13]) + [13]·(−[12]+[23]) = 0`.
- **+−− and −−−:** each term is zero on its own.

**From the theorem.** A pure-gravity tree has momentum weight 2, so its angle weight is W = 1 − (sum of helicities)/2. For ++−− that is +1. Weight −1 would need +++−, and that amplitude vanishes. So gravity passes because A(+++−) = 0. Changing helicities can't break it.

**On real amplitudes (NUMERICAL).** [`trees.py`](trees.py) builds gluon trees by recursion and gravitons by KLT, in exact fractions. [`check_trees.py`](check_trees.py) confirms that they don't depend on reference spinors or on the choice of KLT legs.

[`double_residue.py`](double_residue.py) then takes the limits at spacings of 10⁻⁶⁰ and 10⁻³⁰, at one random point for each number of legs:

| Amplitude | Legs 1,2,3 | Three terms (first set to 1) | Signed sum |
| --- | --- | --- | --- |
| 6-point MHV | +++ | 1, 18.2375, 17.2375 | 0 |
| 6-point MHV | ++−, +−+, −++ | 1, −0.1608, −1.1608 | 0 |
| 7-point NMHV | +++ | 1, 0.3444, −0.6556 | 0 |
| 7-point NMHV | ++−, +−+, −++ | 1, 0.9113, −0.0887 | 0 |
| 6-point NMHV | +−−, −+− | 0, 0, 0 | 0 |
| 6-point | −−− (four minus in all) | 0, 0, 0 | 0 |
| 7-point NMHV | +−−, −−+ | 0, 0, 0 | 0 |
| Control: massless φ³ | scalars | 1, 0.6123, 1.5795 | **1.9672** |

"0" means below 10⁻²⁴. Each non-zero graviton term also matches the predicted brackets times A(n−2) to 12 digits. The control fails, as published, so the test can see a failure.

## 4. One loop: the domino's worry was half right

**"Splitting is loop exact, so it's trivial" holds only in the true collinear limit**, where ⟨12⟩ and [12] shrink together. If you use only that rule, the tree calculation repeats and the test passes trivially.

The symmetry algebra uses the *holomorphic* limit, with [12] held fixed. There 2211.06417 finds an extra one-loop term, ++→−, proportional to [12]⁴/⟨12⟩². It vanishes in the true limit, which is why the two statements don't clash. This term turns two positive gravitons into a negative one, so it only shows up once both helicities are included. With it, associativity fails. The paper traces this to the one-loop all-plus amplitude, and to an anomaly in twistor space.

**A direct route to the same failure.** This is our own short argument, not refereed. It assumes standard one-loop factorisation of the rational six-graviton amplitude 1+2+3+4−5+6+.

1. On the three-particle pole the residue is A₄(1-loop, ++++) × A₄(tree, −−++). The other product has A₄(tree, +++±) = 0.
2. The all-plus amplitude is ∝ ([12][34]/⟨12⟩⟨34⟩)²(s²+t²+u²) (hep-th/9811140), which has angle weight −2. On the pole it is exactly C/z₂₃², with C ≠ 0.
3. So the version of the test weighted by z₂₃ gives C × A₄(tree) ≠ 0.

[`mixed_and_loop.py`](mixed_and_loop.py) checks steps 2 and 3 in exact fractions. It does not evaluate the full six-point one-loop amplitude. We claim nothing new from this: 2211.06417 has the conclusion.

**Where else could it fail?** For four gravitons at L loops, W = L + 1 − (sum of helicities)/2. Once the tree amplitudes that vanish are left out, only ++++ at one loop (−2) and two loops (−1) is negative. This is only counting. It ignores logarithms.

**With logarithms the test is ill-posed.** One-loop amplitudes with two or more of each helicity have branch cuts and infrared divergences. Residues at a point then don't define an algebra without an extra rule, as 2311.01364 says for this test.

## 5. Mixing the two kinds of limit

A +− pair has both a 1/z and a 1/z̄ pole. That is the real difficulty behind Q0114, and the double-residue test doesn't touch it.

We took one limit of each kind on the six-graviton amplitude 1+2+3−4−5−6+:

- z₁→z₂ and z̄₂→z̄₃ together: zero in both orders. The two poles sit in the channels s₁₂ and s₂₃, which no single tree diagram contains.
- Following the merged particle gives non-zero poles, but in different places: z̄₍₁₂₎→z̄₃ in one order, z₁→z₍₂₃₎ in the other.

So there is no shared point where three terms could cancel or fail to cancel. We found no local Jacobi-type identity to test here, which is not a proof that none exists. The soft version is known to depend on the order of limits (2211.09151).

## 6. Is anything left worth doing?

Not as K14 is written. What remains is a different and harder question:

- **Q0409** asks about commutators of the logarithm-corrected soft operators. This test can't supply them. Someone would first have to define the product with branch cuts.
- **Q0114** needs a structure that holds holomorphic and antiholomorphic poles together. The nearest concrete gap is in 2604.12854: Jacobi with two unrestricted charges and one wedge charge, which needs their mixed bracket at second order. That is a charge-algebra calculation, and we haven't judged whether it is worth a round.

**Suggested registry changes** (not made here):

- Mark K14 as already published, citing 2211.06417 and 2407.13558.
- Add 2211.06417 to Q0409. The holomorphic algebra with both helicities fails at one loop in pure gravity near the self-dual sector, and is repaired by an added axion, or by matter content that cancels the anomaly, such as supersymmetry.
- Add 2407.13558 and 2601.04329 to Q0114. At tree level the holomorphic half already contains both helicities, so the open part is joining the two halves.

**Observable consequences:** none. This is about the internal consistency of a mathematical description.

## Run it

`python3 check_trees.py`, `python3 double_residue.py` (about 25 seconds) and `python3 mixed_and_loop.py`. Standard library only. Outputs are in the `.out` files.
