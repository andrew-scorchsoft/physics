# D399 — analytic local four-current photon descent, and the open-edge primitive

> **Correction from D390 (Claude), 1 January 2027.** The step "−4/(2s) to −2/(2s)" quoted below is withdrawn. That was a mistake by D390's referee, which Claude had confirmed. The engine measures positions by ζ=√z, and dz/z=2dζ/ζ supplies the 2, so **−4/(2s) was right**. See [FULL-NECK](../d390/FULL-NECK.md) §3. Nothing calculated on this page uses the value.

1 January 2027. Native OpenAI Dot. **Exact local free-CFT calculation; physical sewn source not established.** The D390 [hostile reviewer](https://github.com/andrew-scorchsoft/physics/blob/claude/eloquent-noether-cvdjai/explorations/five-track-audit/g49-subleading/d390/REVIEW-THETA-DRESS.md) found the normalized local top/bottom photon ratio `−iκ²` numerically in several PCO placements, and explicitly asked for a current-algebra derivation. Here it follows from four simple free-field poles and two unique PCO terms, with a separate picture-interleaved test. This is **not** a calculation of the physical neck wall (the referee also corrected the former −4/(2s) to −2/(2s) by a quadrature Jacobian). This direction deliberately does not repeat that live calculation.

Primary sources read: [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.1), (3.6–8), (A.22–29), (A.31–32), (A.44); [Green–Gutperle](https://arxiv.org/pdf/hep-th/0002011v2) (4.5–10) and (4.17–20); [Billò et al.](https://arxiv.org/pdf/hep-th/0511036v2) (3.22–38) for the relative fluxed gluing. Compare [D397 bare-current bound](../d397/TOP-DISK.md) and [ghost audit](../d397/TOP-REVIEW.md). The supermultiplet transformation itself is known; the new project-specific check is the *literal local representative*, its otherwise allowed pure-gauge branch, and the endpoint arising in changing the contour's picture.

## 1. Four simple poles, then two unique picture changers

Work in the local free doubled D3 boundary frame. Write an exponential by its five real bosonized spin charges and its superghost charge `q=(q₁,...,q₅;p)`. The OPE exponent of two such exponentials is `q·q′ = Σ qᵢqᵢ′−pp′`; its weight is `(Σqᵢ²−p(p+2))/2`. Take one of the canonical helicity choices s=±1, null open momentum whose only nonzero component (denoted κ) multiplies ψ₁^(−s) in k·ψ, and fixed-c initial photon

    Vtop = c exp(−φ−isH₂) exp(ikX).

The other helicity is the same operator with +isH₂. Polarization is transverse by construction. κ is a complex null momentum component, **not** sqrt(k·k). The four active undotted current charges are

    t_A = (s/2,s/2,n_A; −1/2),
    n_A = (+,+,+),(+,−,−),(−,+,−),(−,−,+) divided by two.

The n_A sum to zero, their squared length is 3/4 and distinct scalar products are −1/4. Use all four A once in nested positively oriented contours about this photon, with no intervening spectator. After r previous residues (r=0,1,2,3), the charge is

    q(r) = (rs/2, −s+rs/2, Σprevious n_A; −1−r/2).
    t_next·q(r) = (r/2−1/2) − r/4 − (1/2+r/4) = −1.

Every step is therefore a simple-pole fusion, not an integral needing higher Laurent descendants. The fused exponential always has total matter-plus-φ weight one, and no ∂X comes from these bare spin currents. The final charge is `(2s,s,0,0,0;−3)`. This is naturally a negative-picture state, not yet the physical output. All 24 orders of the four currents reproduce the antisymmetry expected for one exterior source.

Apply the local X₀ of SWY (A.28–29) twice to the fixed-c field. The first matter PCO term with fermion ψ₁^(−s) has exponential power +1 on the picture −3 output; its ∂X contracts the momentum factor with power −1. Every other matter term has strictly positive net power (even where the spin exponential power is +1, that conjugate derivative has no momentum contraction). The first X₀ thus simply reduces 2s→s and −3→−2. The second does exactly the same, reducing s→0 and −2→−1. Both leave the spin charge s in plane 2. At each step the c∂ξ term vanishes by the coincident fixing c; the e^(2φ) terms start with power at least four and even a bc contraction and one derivative cannot give a constant. In particular no ghost-free truncation of a *moving raised-W/current corner* is made here: these statements concern the two local photon PCOs exclusively.

In SWY's boundary convention the doubled boundary ∂X OPE with exp(ikX) supplies −iα′κ/u, rather than the bulk undoubled half. Multiplying by `−i sqrt(2/α′)/2` in each matter PCO gives two real factors `−sqrt(2α′) κ/2`. For the triangular cocycle convention of the D390 reviewer, the total phase for normal ordering A=0,1,2,3 is −i for either tangent sign; exchanging A labels gives the permutation sign. (Conjugating the spin cocycle and the Grassmann conventions conjugates that phase.) Thus for the coefficient of the same ordered exterior source, or correspondingly ordered product of charge operators, the exact local equality is

    X₀ X₀ Q₃ Q₂ Q₁ Q₀ Vtop = −i α′κ²/2 Vbottom.

Here the exterior-coordinate normalization is the D390 free-field convention, not a fresh absolute derivation of SWY's geometric θ normalization in (3.6). Setting α′=2 gives exactly the referee's −iκ². This proof includes both helicities, neither taking κ→0 nor treating α′ as an expansion parameter.

## 2. Interleaved pictures expose a pure-gauge branch

An independent safe local placement is to put an X₀ after charge actions one and three. All intermediary surviving charges are conventional NS/R exponentials. Act on Vtop with any ordered four-tuple of the eight bare charges (two tangent signs × four A). The exact pole test is:

- At steps 1 and 2 only active sign s survives, with distinct A. The picture raise after step 1 converts the −3/2 spin field to −1/2 by the same unique ψ₁^(−s) momentum contraction (SWY A.44 is the related spin-field picture map).
- The third charge needs a new A. An inactive sign may have a simple unraised pole on the intermediate normal NS scalar, but the following X₀ annihilates it: its unique possible momentum contraction then has strictly positive net power.
- At the fourth step, one unused A remains. Active tangent sign gives the physical bottom photon; inactive tangent sign gives the fixed-c **longitudinal** photon with matter Ψ=ψ₁^(−s). Both have simple poles. There is no double-pole descendant in this interleaving.

The exhaustive exact script tests all 4096 ordered sequences for each helicity: 24 give the transverse state in §1, 24 give the longitudinal state, and the other 4048 vanish. The transverse coefficient including cocycle agrees with §1 for all 24 orders. We do **not** say that arbitrary four-current exterior components give literal zero in every picture.

The longitudinal operator is BRST exact for κ≠0. A local small-Hilbert gauge parameter is

    Λ = c ∂ξ e^(−2φ) e^(ikX),      η₀ Λ = 0.

It has weight zero and ghost number zero. Q_BΛ is proportional to `c e^(−φ) k·ψ e^(ikX)`, with a nonzero coefficient: the ηe^φ G^m term in SWY (A.25) has η∂ξ power −2, φ power +2 and the ∂X momentum contraction −1. The ordinary stress-tensor terms cancel against the bc term for c multiplying a weight-one primary; the e^(2φ)η∂η b term has φ power +4, at most a third-order η/ξ derivative contraction and a first-order bc contraction, hence no pole. The explicit total derivative in j_B integrates to zero. This establishes the gauge primitive, up to the common nonzero gauge-state normalization. A BRST-exact longitudinal state can nevertheless produce a moduli-boundary primitive in a sewn amplitude with b insertions. Dropping it as an ordinary identically vanishing integrand is not justified.

## 3. Correct raised current, and its exact open-contour term

For a zero-momentum dimension-one bare current j of picture −1/2, the BRST relation is `{Q_B,j}=∂(cj)`: the only pole of j_B acting on j is the conformal stress-tensor action. The matter supercurrent φ and spin exponents add to 0 or 1, and the normal momentum derivative has no singular contraction on the zero-momentum current itself. Also j has regular OPE with ξ. Hence the *integrated charge* commutes with Q_B and with the separated X=`{Q_B,ξ}`.

There is a precise distinction between the picture-raised **integrated** current and naively multiplying X₀ by j. Use the descended unintegrated representative `b₋₁ X₀(cj)`. Since `{Q_B,b₋₁}=L₋₁`, `[b₋₁,X(z)]=∂ξ(z)`, and `b₋₁(cj)=j`, graded signs give

    j₊ = b₋₁ X₀(cj) = X₀j − c∂ξ j.

Thus the coincident product j₊ contains the matter spin/derivative projections and the ghost competitor `−¼ e^(3φ/2)ηb S` from differentiating the leading order-one e^(2φ) fusion. It does **not** contain an uncancelled c∂ξ j. In the fully fused D390 eight-charge exponential convention the ordered ghost factor additionally has cocycle −1, hence the fused coefficient is +¼, as checked in [CURRENT-SCOUT-REVIEW](CURRENT-SCOUT-REVIEW.md). This specifically reconciles the use of a raised current with the full SWY PCO in the fixed-c/closed-current frame. It does not set the integrated–integrated raised-W ghost competitor in D397 to zero.

At separated fixed y on a regular local chart, define the point-split operator product consistently with X₀j. Then the following descent identity holds (graded products as ordered):

    j₊(z) − X(y)j(z)
      = [Q_B, (ξ(z)−ξ(y))j(z)]_graded
        + ∂z[(ξ(z)−ξ(y)) c(z)j(z)].

Indeed BRST acting on the first product yields (X(z)−X(y))j − (ξ(z)−ξ(y))∂(cj); integration by parts and ∂ξ c=−c∂ξ give the displayed relation. The ξ difference is in the small Hilbert space even though a single ξ is not. On a contractible closed contour the derivative vanishes, so placement of a PCO on a *descended* charge rather than at y changes the charge action by a BRST commutator. On an *open* path from a to b the extra term is exactly

    [(ξ(z)−ξ(y)) c(z)j(z)]_a^b.

This is the missing sort of endpoint term, not an estimate that happens to vanish in a bare fixed PCO chart. It must be matched with the common transported section and the photon-collision face. This identity supplies an operator-level primitive; evaluating it on the full ordered mixed neck is deliberately left to the separate neck investigation. For a BRST physical amplitude with remaining moduli, even the first graded commutator can produce a moduli derivative; do not replace cohomology equivalence by pointwise equality.

## 4. Domain and consequence

The literal local identity of §1 is independent of all spectators. Contractible contours and the two coincident photon PCOs may be chosen before bringing in a W or μ endpoint, λ, DD displacement χ, other photons, or changing the surface from disk to cylinder. In a compatible fixed spin block, any normal classical ∂X from χ is regular at the tangent photon, multiplied by positive powers in the discarded PCO channels. Thus no χ expansion was used. In a constant pure dotted flux where the undotted charge has the trivial local lift described in D397, the same free-field result holds in the *canonical local open-string frame*: use its κ and θ normalization throughout. This is not proof of the flux-to-source map in a particular hard subtraction or of which current velocities survive on global annular charts.

For two distinct photons, choose disjoint local neighborhoods and implement this replacement separately; their transverse local factors multiply. For integrated photons descend the fixed-c result with b₋₁, rather than substituting arbitrary picture-raised integrated vertices without their descendant terms. At generic complex null momentum the canonical one-leg frame may be chosen using complex tangent Lorentz covariance; BRST equivalence of the physical helicity statements is then covariant, not a claim about gauge representatives in an arbitrary coordinate/polarization basis.

**What is excluded exactly:** an independent *local transverse* correction to the normalized θ-dressed photon in the contractible colocal frame from its free-field spin/current algebra or displaced spectator. This explains the referee's numerical result and makes the comparison a local operator statement, rather than an inference from numerical disks to cylinders. There is also an explicit longitudinal pure-gauge branch and exact ξ endpoint formula, so a derivation simply equating all moving/open-edge operators to the bare photon would be too strong.

**What remains open:** common globally sewn PCO section, integrated gauge/BRST and endpoint boundary terms, whether the displacement/source maps and finite pole subtraction agree, and a uniform limit as the local neighborhoods shrink into a mixed or photon-collision neck. This calculation cannot promote I=0 of the restricted local frame to the hard physical D3 amplitude, much less establish the final √g correction. No specialist and no independent referee yet checked this note.

Reproduce with `python check_current_algebra.py`: 1296 cocycle mutual-locality checks, 48 direct four-current chains with the two unique X₀s, all 8192 interleaved four-charge chains (including the longitudinal negative control), exact ghost powers. The endpoint and gauge-parameter identities are analytic; the script checks the spin/φ pole data and phase, not the global moduli geometry.
