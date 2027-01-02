# Blind transfer check: E, f and F on one D3-brane

## Criteria (saved before the script was written or run)

These are not blind criteria. I had already done the whole argument, and a first comparison with the disks, in my head before typing them.

- TIED: every superamplitude B_{1,3} at degree 7 and B_{2,1} at degree 5 allowed by supersymmetry, locality, Bose symmetry and the
  broken-translation and broken-rotation soft theorems has f = (const) F and f = (const) E with no free contact term.
- NOT TIED: one contact term survives all of those. Report its coefficient as the free parameter.
- UNDECIDED: a structure is left whose locality or residue I cannot decide.
- Test of B: the ratios must match three separately derived disk functions exactly (analytically, and to 1e-10 numerically). Any
  mismatch is a failure.
- Kill test: find a deformation with F nonzero and E = f = 0 that passes everything.

## Verdict

**A. TIED.** One deformation: F cannot move with f fixed, nor f with E fixed.
**B.** Relative to leading terms, E/N = f = F = κ. All three disks give κ = π²α'²/24.

Label: CONDITIONAL. Conditions are C1-C3. Residue and component steps are NUMERICAL (`check_blind_transfer.py`).

- C1. The brane tilted in flat space is an exact vacuum related by Lorentz symmetry, so the soft scalar is fixed to order q, not only q⁰.
- C2. "Disk-type" tree factorisation: poles only in massless open or bulk channels. Bulk lines that reattach to the brane count as loops and are common.
- C3. The change in the first correction is a local shift. Logs and their scheme choice are common.

## Notation

x = −k∥² = p⊥², t = (p1⊥+p2⊥)², open channels s,t,u; σ2 = s²+t²+u².

- B_{2,0} = δ⁸(Q) N [1/(xt) + E/N]. Supersymmetry allows only a function of x,t here, so E is one constant.
- B_{1,2} = δ⁸(Q)[12]² h(x), h = 1/x² + f.
- B_{0,4} = B_DBI (1 + F σ2).

With canonical fields, N = 2κ10²T, and four equal scalars have B_DBI = σ2/(4T).

## F and f: three open states and one bulk state

Solve the linear Ward identities. The scalar-containing part of B_{1,3} is

δ⁸(Q) p^{IJ} Ψ_I Ψ_J g(s,t,u), Ψ = [23]θ1 + [31]θ2 + [12]θ3, P = s+t+u = p⊥².

The component ⟨τ γ γ φⁱ⟩ is pⁱ⟨12⟩² P²g. The dilaton has no mixing with a single open state, so this component has no pole at all. Hence P²g
is a polynomial. Leading order: P²g = 1. Next order (degree 7): **P²g = aσ2 + bP²**.

- a is the residue at p⊥²=0, B_{1,1} times B_{0,4}. So a = F exactly, normalised by the leading case.
- b is a genuine local supervertex.
- Broken translations (q⁰) give a + b = f. So far **b is free**.
- Broken rotations (order q): on a tilted brane, only s12 enters, so P²g = f s² + O(q²). But aσ2 + bP² = (a+b)s² + 2b s(t+u) + O(q²).
  So **b = 0 and F = f**.

## f and E: two bulk states and one open state

The scalar part of B_{2,1} is δ⁸(Q) χ_Iχ_J (p1 g1 + p2 g2)^{IJ}, with χ = x1θ − [λ̃|k1|η1⟩. The component ⟨τ τ̄ φⁱ⟩ = p1ⁱc1 + p2ⁱc2 with
g = c/(x1²x2²).

- At degree 5, c1 is a quadratic polynomial. Translation plus rotation give c1 = E x2² + e(x1−x2)², and c2 is its mirror.
- e would give a double pole p2·χχ/x1², which nothing can produce (p1·χχ/x1² is only a simple pole, by the 10D Dirac equation). So e = 0.
- The x1=0 pole, from E p1·χχ/x1², must be B_{1,1} times the f part of B_{1,2}.
- Normalisation: the leading solution is uniquely c1 = N x2/t, c2 = N x1/t. Its x1=0 residue equals N h0(x2) times the same structure, which
  I checked with explicit ten-dimensional spinors. So **E = N f**.

Absolute ratios with no disk input: **f/f0 = F/F0 = E/N**. In canonical fields, the equal-scalar coefficient (of σ2²) divided by E is
1/(8κ10²T²) = 1/(8π) for a D3 (κ10²T² = π). Likewise f/E is the B_{1,2} coupling divided by 2κ10²T.

## Attempts to build an independent deformation

1. **Near miss.** g = F(σ2−P²)/P² has F ≠ 0, E = f = 0. It is supersymmetric, Bose symmetric, factorises and passes the translation
   theorem. It fails the tilt by −2F s(t+u). FALSE as an invariant.
2. **Bosonic K⁴.** Geometry alone allows several contractions of four extrinsic curvatures with no bulk curvature, so bosonic symmetry ties nothing. Once the brane couples to even one dilaton, the linear supersymmetries map the completion to item 1. FALSE.
3. **Superspace volume** ∫d⁴x d¹⁶θ E. By dimension it starts at D⁴R² (degree 8), not here.
   It may break ties there. CONJECTURE: not computed.

## Disk test (α' restored)

| quantity | disk function | first correction / leading |
|---|---|---|
| F | sum over three orderings of Γ(−α's)Γ(−α't)/Γ(1−α's−α't) | (15/8)ζ(4)/(3ζ(2)) = π²/24 |
| f | Γ(1−α'x)/Γ(1−α'x/2)² | ζ(2)/4 = π²/24 |
| E/N | Γ(−α'x)Γ(α't/4)/Γ(1−α'x+α't/4) | ζ(2)/4 = π²/24, same sign |

Exact agreement, signs included. I worked out the exponents and integrals, but took the collapse to one Beta function times the supersymmetric
prefactor as known.

**Second check, by geometry.** The disk curvature action, hep-th/9903210 eq. (2.14), is −T√g[1 − c(R_T² − 2Ric_T² − R_N² + 2R̄²)], c = π²α'²/48.

- Two transverse gravitons: Tc x² against the leading T x/(2t), so E/N = 2c.
- One graviton, two scalars: f = 2c.
- Four scalars, random flavours: F = 2c, in five random draws.
- Linear in a bend: the R̄² term gives exactly p1ⁱx2² + p2ⁱx1², the B_{2,1} derived above with e = 0.

This is not independent of the string disk: that paper fitted its action to disks.

## Weakest step

C1 at order q with photon external states. I argued it from the exact tilted vacuum and from the absence of a three-open vertex (so no soft poles).
I did not derive it from the current algebra. Without it b is free. In its favour: the leading amplitude and the
geometric B_{2,1} satisfy it, and the disk values alone give b = f − F = 0.

Second: loops. The tie holds for the difference between two consistent theories with the same loops and scheme. It does not fix constants left
by subtracting logs separately in each.

## What was opened

- Before the argument: 1503.02077 sections 2-3. It gives the superamplitudes, the translation soft theorem (2.47), the f disk function (3.9),
  and links R² to D²RF² by a differential equation in τ. In those sections I saw no F tie and no rotation condition.
- After the argument and the pencil numbers: hep-th/9903210 (action recalled first, then checked) and hep-th/0002011, which
  **conjectures** the same modular function for R², (∂F)⁴ and (∂²φ)⁴. So the expected answer is KNOWN, and I knew of
  that conjecture beforehand.
- One arXiv search, nothing closer. Not a full prior-art search.

## What it leaves open

Whether the tie holds for finite constants beside the one-loop logs in a common scheme. Whether the superspace volume is non-zero, and so
where brane data stop being fixed by two-graviton data.
