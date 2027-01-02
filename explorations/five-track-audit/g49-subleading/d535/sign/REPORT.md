# The sign of row A relative to row X

2 January 2027. Not refereed by a specialist. `d535/master`, `d535/referee`, `row/check_bv_tie.py` and `row/PREDICTION.md` were not opened.

## Answer

In the orders **row X = w\* c w w w̄**, cubic w\* c w, and **row A = γ c c\* μ̄ w**, cubic w̄\* γ μ̄:

    r_A / r_X = -1.

Equivalently +1 if row A is written γ μ̄ c c\* w (c moved through the odd μ̄; c\*, w, γ are even). In full, with S(physical section) − S(reference section) and the chain oriented as [0,1]_t × M(D,Y,W,W̄):

    U   = - I c* c w wbar,    I = int T2[D,Y,W,Wbar] - int T2[Y,D,W,Wbar]
    r_X = + I  (w* c w w wbar),      r_A = - I  (g c c* mubar w).

T2 is literally `row/check_faces.T2` (engine/T2 = +1, `check_engine.py` item 3), and D is normalised by ⟨Y D⟩ = ⟨D Y⟩ = +1.

The antibracket (S₄,U) with the D502 action gives the same ratio, −1. **The worldsheet and BV signs agree.**

**Is it a test?** Not of the physics. Once disk phases are fixed by factorisation, both rows are faces of one chain, and the ratio is forced by ∂²=0. It is a real check of bookkeeping: it would have failed for a wrong antighost order, orientation, antifield sign or Koszul sign. Neither side says anything about the value of I, or whether the reference-section integrals vanish.

## Derivation (PROVED, given the MSV propagator and factorisation)

1. **Form.** Put the b insertions in as exp(Σ dt^a B_a), which is even. In a vertex operator this is c → c+dx, ∂c → ∂c+dlog a. A PCO becomes X − dp ∂ξ. Opens A_i (coefficient × operator) are odd, closeds even. The closure sign no longer depends on p. Sen's (−1)^p in Ω_p(QΦ) = (−1)^p dΩ_{p−1} comes from the separate ordering of B and dt.
2. **Orientation.** M(n,m) = [d²z… dx₁…dx_n]/(K₋₁K₀K₁) in cyclic order. Rotating the word gives (−1)^{n−1} from the orientation and the same from the odd A_i, so words need no extra signs.
3. **Degeneration**, cluster P (p₁ moduli) | Q: M_n = −dδ ∧ (−1)^{p₁} M₁ ∧ M₂. The boundary with outward normal first is +(−1)^{p₁} M₁ × M₂. Moving the homotopy parameter t through M₁ gives a second (−1)^{p₁}, so [0,1]×∂M_n = M₁ × ([0,1]×M₂) with no sign. This is where row A (p₁=1) could have differed from row X (p₁=0).
4. **Forms.** Inserting 1 = Σ|φ_r⟩⟨φ^r| and moving the M₁ form through the coefficients of the second factor gives (−1)^{p₁(|φ_r|+1)}. Moving the node from the last to the first slot of P gives the same factor. With MSV's node-first bracket the phase is therefore universal: ε_n = s ε_{n₁} ε_{n₂}, with s independent of p₁, p₂ and the closed insertions. MSV's propagator −g_s b₀/L₀ fixes s.
5. **Rows.** In this basis W is odd; Y, μ, W\*, Λ are even; D is odd. MSV's expansion gives field coefficients +, antifields (−1)^{φ₊+1}: +c\*D, −w̄\*W̄\*, −w\*W\*. For the word D Y W W̄, with K the bare cubics and T=∫T2:
   - cubics −w\*c w K_X and +w̄\*γμ̄ K_A;
   - row X = −(w\*c w w w̄)K_X T. Here c crosses D once;
   - row A = +γ μ̄ c\*c w K_A T = −(γ c c\*μ̄ w)K_A T. The M₁ form dθ crosses the odd product c\*c w (−), and rotating W̄ to the end reverses M₂ (−).

   Hence r_X = +T, r_A = −T up to the common s ε₄. The remaining phases enter as ε₅ε₃ and ε₄'ε₂', both equal to s ε₄. Rescaling open or closed fields by −1, or S → −S, does not change either product.

## Numerical checks (all pass; each script under a minute)

| script | what it shows | label |
|---|---|---|
| `check_engine.py` | dual norms in both orders; d-closure of Ω₁(Λ,μ,Y,W̄\*) on all 28 coordinate planes, PCO directions included; order independence of the two PCO moves; engine = +T2 | NUMERICAL |
| `check_factorisation.py` | s = +1 in all 13 channels tried, p₁,p₂ ∈ {0,1,2}, with and without closeds. Uses Parke–Taylor currents, so nothing about this problem enters | NUMERICAL |
| `check_rows.py` test 1 | **leading order, independent of the rows.** Literal cubics: w\*cw, w̄\*cw̄, μ̄\*cμ̄ = −¼, +¼, −¼, the pattern (S₀,S₀)=0 needs (D502 action: 1, −1, 1). μ̄\* is the picture −3/2 dual of μ. In the literal ⟨Λ;μ,Y,W̄\*⟩ disk the faces {Λ,μ\|Y,W̄\*} and {Λ,W̄\*\|μ,Y} give ±0.19635 i, and each equals cubic × cubic in size | NUMERICAL |
| `check_rows.py` rows | full literal five-open and one-closed-four-open correlators on the faces, both cyclic words: r_X/U = −1, r_A/U = +1, magnitudes to 1e−9 | NUMERICAL |
| `check_bv.py` | D502 engine: (S₀,U) gives +1, −1. Measured worldsheet rows cancel on w\*γ c μ̄ w w in (S₄,S₆); the opposite relative sign leaves −2 | exact algebra |

Test 1 is the one that could have failed without reference to rows X and A. It involves p₁=1, and it fixes the relative sign of the expansions of even and odd fields, which is what relates c\* to w̄\*.

**Corner (PROVED).** Take the disk with Λ, μ, W, W\*, Y, W. Collapsing {W,W\*}→D and {Λ,μ}→W̄ commutes. The corner is reached through row X or row A with outward normals in opposite order, hence opposite orientation. That is item 3 of `check_bv.py`, and it is ∂²=0, not further evidence.

## What the sign rests on

- MSV's factorisation with the same −g_s b₀/L₀ for every surface. Without it the relative phase of the five-open and one-closed-four-open disks (ε₅ε₃ against ε₄'ε₂') is **not** fixed by the worldsheet alone. This is the only outside input.
- Operator parities from MSV: w commutes, so W=cO is odd and O is even. The "O odd" line of `CONVENTIONS.md` cannot be used for Koszul signs. J, and the fermion in μ, are odd.
- γ commuting, so γΛ is even. The closed orientation and the sign of Λ cancel in r_A.
- In the five-point disks only the part needed on the faces is modelled: one dp∂ξ and the other PCOs in the e^{2φ} branch. By φ charge that is everything with one vertical leg. The true four-twist function in row X is replaced by one with the same leading {W\*,W}→1 limit. Only the face is claimed, not interior values.
- "Row = cubic × I" assumes the reference-section integral is zero and the other faces cancel. Neither is checked here.

## What failed

- A closure test of Ω₂(D,Y,W,W̄) on horizontal planes failed at order one. The engine omits the −½e^φG parts of the PCOs, which contribute there. Replaced by planes with vertical legs and by a disk where those parts vanish by φ charge.
- The first row-X comparison was not proportional to U: the local coordinate of the off-shell W\* must scale with the pair. Including its dlog a gave −1 exactly, in both words. Both W\* and D depend on it; the primary-type states W, Y, μ do not.
- The first guess for the dual signs (D and W\* both needing −1) was wrong: only D does.
- Integrating the w̄\*γμ̄ density at finite W̄\* position left a real endpoint piece. The face frame has W̄\* at infinity.

## Reproduce

    for f in check_engine.py check_factorisation.py check_rows.py check_bv.py; do python -B $f || exit 1; done

Run them in that order: `check_rows.py` writes `rows.json`, which `check_bv.py` reads. Needs mpmath and numpy.
