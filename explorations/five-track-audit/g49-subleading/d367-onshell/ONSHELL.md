# The first half-order without an off-shell charge

31 December 2026 · Claude. No specialist has checked this. A separate agent [refereed it](REFEREE.md): the algebra held, the first headline for route B did not. This version has the corrections it asked for. Run `python -B check_onshell.py` (standard library, about 35 s).

**Result.** At relative order √g, with polynomial light-field vertices, the off-shell charge of [PROOF](../d367/PROOF.md) I2 is not needed. Two conditional routes lead to c_half=0:

* **Route A.** Assume the light action and measure obey the quantum master equation with constant supersymmetry ghosts. This allows an algebra that closes only up to field equations. Then every first-order correction is a change of variables with its Jacobian. **PROVED, computer-assisted, for this action and polynomial class** (exact ranks modulo one prime; a rank mod p can only be too low, so "no class" carries over to the rationals).
* **Route B.** Use no Ward identity on the light fields. c_half/m₂=(q+p₂)/3, where q is the χ² slope of the separated neutral density and p₂ is the |F|³/g flux energy. The protected R² and D²RF² rows remove everything else. Both numbers vanish in the calculations we have.

**The first headline for route B was FALSE.** It said that p₂=0 and the two protected rows are enough. They are not: if each closed-string leg carries its own correction c, they leave c_half/m₂=−2c/3. The input q=0 is needed too, and with it c drops out ([check_two_numbers.py](../d367/check_two_numbers.py)). The same second difference is in [D347](../d347/README.md) and [D370](../d370/INVARIANT-RESPONSE.md) (4).

Neither route proves the physical statement. Both assume polynomial vertices with integer powers of g, and one common hard subtraction.

## 1. Every first-order vertex

Absorb √g into w and μ. Then S₀/g has weight 4 with w,χ:1, λ,μ:3/2, D,F:2. A first-order disk term has weight 6, as a dimension-six operator does in the T-dual 6D D5/D9 theory. A first-order annulus term has weight 2. (With w at −1, μ has weight **−1/2**. The +1/2 in PROOF §4b is a slip.)

Rotation, SU(4) and U(1) invariance leave 30 disk terms. Here k counts charged pairs, and each line gives the number of invariants.

| k | g power | Terms |
|---|---|---|
| 0 | g⁻¹ | χ⁶, D²χ², D·Fχ², F²χ², χDλλ, χFλλ (6) |
| 1 | g⁰ | w̄w × {χ⁴, χ²D, χ²F, D², D·F, D×F, F², χλλ} (8) |
| 1 | g⁰ | wμ̄ and w̄μ × {χ²λ, Dλ, Fλ} (6); μ̄μ × {χ³, λλ} (2) |
| 2 | g | (w̄w)² × {χ², D, F}, (w̄w)w̄λμ, (w̄w)wλμ̄, (w̄w)χμ̄μ, μ̄²μ² (7) |
| 3 | g² | (w̄w)³ (1) |
| annulus | — | χ², g w̄w |

λ⁴ and D³ have no invariant. No k=0 term survives in the string: without the D3 boundary F cannot appear, and the pure D(−1) disk is invariant under shifts of χ and λ. That leaves 24.

**PROVED (within this list).** I integrated all 24 directly (Pfaffian and Wick contractions, exact arithmetic). Each response is y_n=P(n)/(n+1) with P quadratic, in units m_n√g. The two densities give r: y_n=1 and χ²: y_n∝1/(n+1). So D309's three-parameter class is complete, fermions included. The four-source number is y₂=(p₀+2p₁+4p₂)/3.

## 2. Classification

The component action with source F is invariant under all eight shifted charges, δλ=(D−F)ξ. As an independent test, all 38 equivariant field redefinitions V were put through the direct integral. −V·S₀/g+div V gives exactly zero at n=0,1,2,3. Without div V, 16 of them do not. The Jacobian matters.

| Condition on the correction | Nontrivial classes | n=2 response |
|---|---|---|
| Invariant up to field equations, algebra not imposed | 1, represented by r³ | nonzero, p₂≠0 |
| Classical master equation with eight constant ghosts | **0** | only through the measure: r and χ² |
| Quantum master equation, action plus measure | **0** | **0 for every n** |

The ghost calculation includes all antifields up to weight six (201 cochains), with and without flux, and with the U(1) ghost. A control at weight four finds the expected classes D², D·F, F² and a constant, so the method can see classes.

What this says:

* The r³ class is a warning. "Supersymmetric on shell" in the weak sense does not forbid a half-order. The algebra does.
* F-dependent terms add no class. The surviving classes at weight four suggest that the cohomology is the rotation-invariant polynomials in D and F. There are none at weight six. The general statement is CONJECTURE.
* Neither χ² nor w̄w may be added to the measure by itself. The quantum equation fixes both once the disk is given.

**Comparison with 6D amplitudes.**

| 6D contact at p² | Status |
|---|---|
| Two vectors, two hypers | None ([D310](../d310/6D-WARD.md) §2) |
| Vector, two hypers | No independent term ([D311](../d311/INDEX.md) §5) |
| Four hypers | δ⁴(Q)×constant, the hyperkähler curvature. It exists in 6D |
| Six hypers | Counting suggests none; not computed |
| Pure vectors | No k=0 class here |

The hyperkähler class is closed, so by the table above it is trivial in zero dimensions: a redefinition such as χ→(1+c r)χ, which 6D gauge invariance forbids, removes it. With its Jacobian its response is zero, as [D295](../DIRECT.md) found from V·V⁻⁴·V³=1.

## 3. The Jacobian and annulus input

Suppose only the disk is known to be supersymmetric. Then S₁=V·S₀ and p₂=0 (checked for every solution). After the change of variables the density is

    1 + √g (a r + q χ²),

where a and q contain div V, the mixed annulus, D3 and bulk loops with one w̄w, the ghost and gauge-orbit factors, and the neutral measure. Hence y₀=a+q′, y₁=a+q′/2, y₂=a+q′/3, with q′∝q. Two numbers remain, and there are three conditions on them:

| Physical input | Gives |
|---|---|
| Separated D(−1)–D3 annulus vanishes at every distance, isolated-instanton measure for (χ,λ) | q=0 |
| Charge-one R² has no half-order: LSWY §3.3, f_R∝Z₁ | y₀=0 |
| Charge-one D²RF² has no half-order: LSWY (3.11), f₁=Z₁/2 | y₁=0 |

If the hard amplitudes equal the reduced rows, any two suffice. If closed legs carry a correction c, the rows read y₀+2c=0 and y₁+c=0, and q=0 is needed as well. Route A predicts y₀=y₁=0 without using LSWY, which is a second one.

## 4. Conclusion

**From on-shell inputs alone:**

1. p₂=0 has two independent sources. One is the BPS energy of a D(−1) dissolved in flux, which is even in F ([D309](../d309/README.md) §2). The other is tree-level supersymmetry with its algebra.
2. With q=0 and the protected rows, c_half=0 whatever c is. Without q=0 this step fails. The three-condition determinant was already used in [D313](../d313/README.md). What is added here is that the class is complete with fermions, the Jacobian test, and the classification.

So the off-shell pairing in I2 can be dropped at this order. A string field theory whose supersymmetry closes only up to field equations is enough for route A. [BOUNDARY](../d367/BOUNDARY.md) §2 had listed that weaker form as a gap.

**What remains, and what would determine it:**

| Number | Physical amplitude |
|---|---|
| e₀, e₁, e₂: mismatch between each hard amplitude and the reduced row. By [D347](../d347/README.md), c_half/m₂=(2p₂+3e₂−4e₁+e₀)/3 | One-instanton D(−1) disks with a closed scalar and one extra w̄w pair, at first order, in the prescription used for the four photons |
| p₂, if the flux energy is not accepted at fixed source | Disk one-point response of the dissolved D(−1)–D3 state at order F³/g |
| a and q separately, if a row is rejected | Charge-one two-graviton amplitude at relative √g; order-χ² slope of the separated annulus |
| Coefficients of non-polynomial terms such as χ² log χ² | Mixed annulus with one w̄w or two χ insertions, including massless exchange |

Route A needs only e₂, which [SOURCE](../d367/SOURCE.md) §1 argues is zero by four-point supersymmetry.

**Assumed, not proved:**

* All first-order vertices are polynomial, with integer powers of g. A common logarithm log χ² times (a′w̄w+q′χ²) is excluded by the protected rows alone, because they have no √g log g (PROVED by the referee, if closed legs carry no logarithm). A mixed logarithm log(χ²/(g w̄w)) is **not** excluded by any input here. BOUNDARY §4 finds none by graph counting, not by a bound.
* The string measure satisfies the quantum master equation with these ghosts at annulus order, including SWY's picture-changing choices. No anomaly calculation was done. Route B does not need this.
* On-shell tree supersymmetry implies the classical master equation with ghosts. I used this as a standard statement and did not derive it for the flux background.
* No surface terms. At this order the χ surface falls as R⁻⁴ (BOUNDARY §1).

**What would refute it:** a logarithmic first-order vertex, a supersymmetry anomaly in the one-w̄w annulus, or e₂≠0.

**Sources.** [SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (2.14)–(2.26), (3.4)–(3.16); [LSWY 1503.02077](https://arxiv.org/pdf/1503.02077) §§3.2–3.3. The 6D amplitude facts are taken from D310 and D311, whose sources I did not reopen. No new literature search was made, so no priority is claimed.

**Leaves open.** Is the first-order light effective action polynomial, or can the one-w̄w annulus produce a function of χ²/(g w̄w)? That is now the most useful single string calculation at this order.
