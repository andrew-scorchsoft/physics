# The four-source response, worked out in the light D0–D4 system

31 December 2026 · Claude. No specialist has checked this. Run `python -B check_response.py` (numpy, about 5 s). It tags each check as [phys] (light D0–D4 matrix elements) or [ctrl] (control model).

**Result.** The light system gives the unit step P=1. A half-order edge is one number times a supersymmetry-breaking vertex. The fourth virtual vertex moves only integer powers at a fixed gap. [PROOF](PROOF.md) §4 has a gap, shown by an explicit function. §4b closes that gap at the first half-order and passes the tests here, **given** its exact measure-preserving charge. That charge is not derived here for the full string.

## 1. How the four sources enter

Take one D0 and one D4 with charged fields (w,μ), relative fields (χ,λ,D) and D0 centre of mass (x,θ). The D4 fields enter the charged sector only through differences:

    χ − X(x),   λ − Λ(x,θ),   ξ = D − F(x,θ),   F(x,θ) ∋ θ^{αA}θ^{βB} ∂_{αα̇}∂_{ββ̇} X_{AB}.

Shift the relative fields. The direct coupling |χ−X|²w̄w then disappears. What remains is F in the kinetic term of D, and terms with ẋ·∂X. The latter vanish with the recoil as A→0. So each displacement supplies one first-order vertex

    U_i = e^{ip_i·x} (λ_iθ^A)(λ_iθ^B)Φ_AB F_i·W,   F_i^c = λ̃_iσ^cλ̃_i,   W = w̄σw (rescaled).        (1)

**PROVED (light system, r→0, U(1) zero-mode reduction).** The 16-state θ trace vanishes for zero, two or three insertions. The neutral subtraction in TRANSFER (3) therefore drops out, because z₁=0. For four insertions the trace is the same for all 24 orderings, and

    Str(θ⁸ part) × ⟨WWWW⟩ ∝ (Σ⟨ij⟩²⟨kl⟩²)(Σ[ij]²[kl]²) ∝ (s²+t²+u²)².

The code checks both statements with 16×16 matrices at random complex on-shell momenta.

**Why it is a step.** As the recoil vanishes, each of the six cyclic orderings carries b⁴/6. The supersymmetrically normalised size integral ∫d³W exp(−bW²) W⁴ gives b⁻². Centre-of-mass motion in the four D4 directions gives b⁻². The total is b⁰, hence P=1. I did not rederive the absolute factor 1/(128π²). TRANSFER fixes it.

**Effective vertices at the bound state.** Integrating out w, χ, λ, D at leading order gives the energy shift −F², exactly, with no other power:

| Degree | Leading order | With the known disk energy |
|---|---|---|
| 1 | 0 | 0 |
| 2 | −F² (virtual w pairs) | −2f² |
| 3 | 0 | 0, in particular no \|f\|³ |
| 4 | 0 after the energy dependence of degree 2 is included | +2f⁴ |

The last column uses the BPS mass formula quoted in [D309](../d309/README.md) §2. At large volume it gives E=cos(arctan f+arctan f′) in units of the D0 mass, so E−1=−2f²/(1+f²) for one triplet. The degree-four term is a physical vertex. By itself it adds −1/b to R, or −e to P. That is an integer order. The unknown one-loop factor contributes at the same order, so this is not the full 1/b coefficient.

## 2. Dictionary for the edge

Let e=W²/b be the D-term energy. On shell |D|∝|W|, so √e∝|D|. **P is not the density in |D|.** It is a fractional derivative of the density ϱ relative to leading order:

    P(e) = Γ(7/2)⁻¹ (d/de)^{5/2} [ e^{5/2} ϱ(e) ],     ϱ = 1 + √(2π)·A√e for f = A r.

With m₂=16/(5√π), y=b/2π and all six vertices of D309 §1,

    a = 2√2 c_half = (32√2/(15√π)) (p₀+2p₁+4p₂)
      = (32√2/(5√π)) (A + 4B + 4C + (4/3)D + (20/3)E + F/3).                                 (2)

This agrees with D309 and with a/(2√2). A vertex A_L r log(√g r) gives, for w=W/√b, the term √(2π)A_L w log w plus an ordinary A term. The w log w term has d=½·(32√2/(5√π))A_L and adds d[ψ(4)−ψ(3/2)] to a.

A supersymmetric change of superpotential produces exactly D309's three null vectors, so a=0 for each.

## 3. A gap in PROOF §4

**PROVED.** For the whole six-term class, with u=|J|/2, G=e^{−u²}/√π and E=erf u, the flux response is

    φ(u) = p₂[u³E+E/(4u)+(u²−½)G] + p₁[uE−E/(2u)+G] + p₀E/u.

It is smooth at u=0. At large u it contains only |u|³, |u| and 1/|u|, up to exp(−u²):

    k₃=p₂,  k₁=p₁,  k₋₁=p₀−p₁/2+p₂/4,   c_half = (16/(15√π)) (k₋₁ + (5/2)k₁ + (15/4)k₃).     (3)

Take f=r−1/(2r). Then φ=u erf u+e^{−u²}/√π. This is smooth. Expanded in g at fixed flux it is just |f|, with no other power. Yet c_half=8/(3√π). So smoothness plus the *expansion* (2) of PROOF does not remove the half-order. One must also exclude terms of order exp(−f²/g). These come from the undissolved D0 at w=0, whose energy is the threshold E=1. An exact Ward identity excludes them. An asymptotic series does not. A transverse continuum can produce this kind of error function: the abstract of [Pioline](https://arxiv.org/abs/1501.01643) reports it for two dyons. I read only a summary of that abstract page, and it is a different system.

Equation (3) is also useful as a test. It gives c_half from three numbers measured at **fixed nonzero flux**, where no string is light. The mass formula gives k₃=0. The remaining data are the |f| term of the one-loop factor around the dissolved instanton and the g/|f| term at the next order. This assumes membership in the six-term class.

## 4. Test of PROOF §4b

After the χ and λ integrals the light system gives G₀=(2π)³δ³(ξ). The kinetic weight is exp(−(ξ−iJ)²/4). With h=χ² and the top component of [D347](../d347/README.md):

| Deformation | G₁(ξ) away from ξ=0 | c_half |
|---|---|---|
| Hypermultiplet mass, A r | −8πA/\|ξ\|⁴ | m₂A |
| F/r | 4πF/ξ² | m₂F/3 |
| Neutral density 1+q h | ∝ q/ξ² | m₂q |
| λ′=λ(1+c h), no Jacobian | ∝ −8c/ξ² | −8c m₂ |
| The same with its Berezinian (1+c h)⁸ | 0 | **0** |
| D′−F=(1+c h)(D−F), action part only | not supported at ξ=0 | −c m₂ |
| The same with its Jacobian | ∝ c/ξ², **still spread** | **0** |

Here h is in units where the hypermultiplet weight is exp(−h r). So support at D=F can fail in the original D for a harmless supersymmetric change. It holds in D_*, as §4b says. For a one-pair model with charge Q_*ζ′=ξ(1+c x²)+2c xηζ′, the density in the new variables times ξ_* equals an exact x derivative at finite c. Dropping the terms odd in η spoils this.

**Verdict on §4b.** At n=1 I found no error in the algebra. A Q_*-closed density gives C₁(F)δ³(D_*−F), and there is no invariant polynomial of weight two. This removes the function in §3 above. Three qualifications apply.

1. **"All orders in α′" is not established.** At large χ the light density falls as h⁻⁶. By power counting the surface term scales as R⁻⁴ for one insertion of h but as R⁰ for three. The integral of h³ diverges logarithmically. The claim for n≥3 needs the string-scale region. The first half-order, n=1, is unaffected.
2. The example of a "bare mass shift" gives |D−F|⁻⁴. The −2 power belongs to the neutral density.
3. The result rests on the exact charge, its pairing of charged modes and its invariant measure (I2). Nothing here tests those in string field theory. The number q or A in the table is what a failure would look like.

## 5. The fourth virtual vertex

**Control model.** Use Q with A_F=√Δ a+cM w|w|−FM, where a maps N+1 to N levels, M is the projection, and h_F=diag(A†A, AA†)−F². The Fock truncation is a rectangular matrix, so the supersymmetry survives it exactly: Str exp(−b h_F)=exp(bF²) at every b and c. The truncation alters only the second-order contact at the top level. That contact is kept.

| Case | Four-source response R |
|---|---|
| All vertices, no recoil | 1 to 10⁻⁸ or better, by matrix exponential and by the six orderings with contacts |
| All vertices, recoil ρ | both methods agree; 1−R→0 with ρ (the model lacks the companions that would protect it) |
| Schur complement on the ground state, all four degrees | 1 |
| Fourth degree omitted | 1−2/(bΔ), so P=1−(2/Δ)e |
| Breaking vertex κ\|w\|³, bΔ→0 | 1−κ(Γ(4)/Γ(5/2)) b^{−1/2}, a half-order |
| Same vertex, bΔ→∞ | corrections in b, 1 and 1/b only |

The first idea, that omission makes a √e edge, is **FALSE** here. At a fixed gap the Schur complement is analytic in z near threshold, and motion in four dimensions adds only integer powers. No finite list of virtual vertices can then make √e or √e log e. The omission error grows as Δ→0, where the low-energy expansion itself fails.

**The order of limits matters.** The physical limit has bδ=b g_A^{4/3}/(2π)^{2/3}→0 at fixed b (see [WINDOW](../d363/WINDOW.md)). It is the gapless row, where a breaking vertex does give a half-order. A supersymmetric vertex gives none in either regime.

## 6. What is physical and what is not

*Physical, leading light system:* (1), its zero-mode trace, the powers of b, the densities F₀ and hF₀. *Physical, imported:* the BPS energy. *Definitions, unmatched:* A–F, q and c. *Control only:* §5 and the one-pair charge model. They test logic, not string residues.

**Left open.** (i) Does the string measure have an invariant charge of the §4b form at first order in α′? The first missing matrix elements are the coefficient of h in the neutral λ⁸ density and its companion hypermultiplet mass term, in one scheme. (ii) What is the |f| term of the annulus around the dissolved instanton? By (3), a nonzero value with k₋₁=k₃=0 would refute c_half=0 within the six-term class.
