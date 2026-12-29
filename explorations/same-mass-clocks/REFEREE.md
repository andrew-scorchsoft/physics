# Referee report on the frame-dragging theorems

D259 · 29 December 2026 · Claude Code agent, fresh hostile referee. No specialist has checked this.

Scope: Theorem 2, Corollaries 1 to 3 and the table in [THEOREM.md](THEOREM.md), and Theorem 1 of [CHARGE.md](CHARGE.md). Script: `ref_reality.py`.

**Verdict.** No proof is broken. Theorem 2 is correct as a conditional statement, but its scope is oversold. One hypothesis, that $h_{0x}$ is *even* under the reflection, sets the sign by itself. Lorentz-covariant media have it *odd*, and then the same proof gives **Einstein's** sign. Corollary 3's remark about Einstein's theory is unfair as written.

## 1. The main problem: parity under the reflection is the whole result

**PROVED (mirror version).** Keep reflection positivity, with $\Theta$ including complex conjugation, but let $\Theta h_{0x}(z)=-h_{0x}(-z)$, and the same for $h_{0y}$. Then $\Theta$ turns a source of spin $+$ into its mirror with spin $-$. So $Z(+,-)=Z(A_+,\Theta A_+)$ and $|Z(+,+)|^2\le Z(+,-)Z(-,+)$. With $Z(+,+)>0$,
$$F(+,+)\ \ge\ \tfrac12[F(+,-)+F(-,+)].$$
That is Einstein's sign, at any interaction strength.

This case is not exotic. In a relativistic theory, reflection positivity across $z=0$ goes with a half turn in the plane of $z$ and imaginary time. Under it a component with one time index is odd, and $h_{00}$ and $h_{xx}$ are even. So any positive, Lorentz-covariant medium in its vacuum has $h_{0x}$ odd (formal argument: smeared sources assumed harmless).

| Check | Outcome |
|---|---|
| Massive spin 2 | Exchange contains $T_{\mu\nu}T'^{\mu\nu}\ni-2J\cdot J'$ against $+T_{00}T'_{00}$. Einstein's sign outside contact, with positive energy |
| Vector field | Same rule: like charges repel ($A_0$ odd), parallel currents attract ($A_x$ even). Correct |
| Random chains, even source | THEOREM.md's inequality holds, 4,000 cases (NUMERICAL) |
| Same chains, odd source | The reversed inequality holds (NUMERICAL) |
| $h_{0i}=\partial_j\pi_{ij}/m$, $H_0=\tfrac12\pi^2+(\partial\pi)^2/2m^2$ | Local, stable, concave, yet parallel is higher (NUMERICAL) |

There is no clash with Theorem 1. The spin-2 response is a positive contact term minus a Yukawa term. "Contact terms cancel" is right, and it is exactly why Theorem 1's positivity does not carry over to separated bodies.

**Needs wording.** Replace "Any strength of interaction is allowed, any separation and any size" with:

> Any strength of interaction is allowed, any separation and any size. But the evenness of $h_{0x}$ and $h_{0y}$ is a strong assumption, and it sets the sign. It fails for a Lorentz-covariant medium such as a massive spin-2 field. There these components are odd, and the same argument gives Einstein's sign for like pairs. The theorem is about media with a rest frame whose $h_{0i}$ behaves like an ordinary real field coordinate.

## 2. Theorem 2, point by point

| Point | Finding |
|---|---|
| Schwarz step, classical | **Fine.** $e^{-F/k_BT}$ is linear in each half's source factor. Boundaries must also be mirror symmetric |
| Schwarz step, quantum | **Needs wording.** The usual proof needs $H_0=L+\Theta L-\sum_iC_i\Theta C_i$ with $L$, $C_i$ and the sources real matrices in one basis |
| "Nearest-neighbour ferromagnetic-type couplings" | **FALSE for quantum media.** It fails for the quantum Heisenberg ferromagnet: [Speer 1985](https://ow3.math.rutgers.edu/~speer/homepage/pubs/LMP_10_41.pdf), abstract; [Biskup, math-ph/0610025v2](https://arxiv.org/abs/math-ph/0610025), section 7, gives the real-or-imaginary matrix condition |
| Zero temperature, degenerate ground states | **Fine.** At finite volume $-k_BT\ln Z$ tends to the lowest energy whatever the degeneracy |
| Infinite volume | **Fine** for limits of energy differences. It says nothing about a metastable or hand-picked broken-symmetry branch |
| Mirror image has the same spin | **Correct.** Spin is axial, and the mirror is perpendicular to it |
| Parities listed | **Correct under the stated $\Theta$, but incomplete.** $h_{0z}$, $h_{xz}$ and $h_{yz}$ are odd. A solid body can have $T^{xz}\ne0$ even when $J_z=0$ |
| Reversing both spins | Needed and stated, but with no reason given. For axisymmetric mirror bodies, a half turn about an in-plane axis swaps them and flips both spins. So isotropy is enough |
| Contact terms | **Fine.** Those even in $s$ cancel outright, those odd in $s$ cancel in the average |
| Frozen flow | **Applies**, if $J$ is a fixed c-number momentum density, meaning fixed spin and not fixed rotation rate. $T^{00}$ and $T^{ij}$ must be the same for both spin signs |

Suggested wording:

> We also assume A1 to A3, with spin (not rotation rate) held fixed. $h_{0z}$, $h_{xz}$ and $h_{yz}$ are odd under $\Theta$, matching the mirrored sources. Reflection positivity holds for many classical media with nearest-neighbour couplings. For quantum media it needs a basis in which the couplings and sources are real, and it fails for the Heisenberg ferromagnet. Reversing both spins changes nothing if the medium is isotropic and the bodies are axisymmetric.

**Einstein comparison: correct.** From Will's eq. 68 with $\gamma=1$, $\alpha_1=0$, I get $h_{0i}J_i$ integrating to $-2GSS'/(c^2r^3)$ on the axis. So the parallel energy is $+2GS^2/(c^2r^3)$, and the gap is $4GS^2/(c^2r^3)$. [Wald 1972, abstract](https://inspirehep.net/literature/74033) gives $F=-\nabla[(-S\cdot J+3(\hat r\cdot J)(\hat r\cdot S))/r^3]$, which agrees in sign and factor. Abstract only opened. [Bonnor, gr-qc/0201094](https://arxiv.org/abs/gr-qc/0201094), after eq. 23, also finds parallel spins repel.

## 3. Corollaries

**Theorem 1 and Corollary 1: fine.** Concavity, signs, the $L^5$ scaling and $\mu$ all check.

**Corollary 2: needs wording.** Size and factor are right: $t_+-t_-=4\pi J/(Mc^2)$, prograde minus retrograde ([Mashhoon et al., gr-qc/0110055](https://arxiv.org/abs/gr-qc/0110055), introduction). I get $1.37\times10^{-7}$ s. But "with the spin against the spin" is unreadable, and the effect vanishes for polar orbits. Use:

> Send two clocks opposite ways round the same circular **equatorial** orbit. In Einstein's theory the clock moving with the spin takes longer, by $4\pi S/(Mc^2)$. For a body at rest in the medium, this class gives $\mu$ times that, so no difference or the opposite order.

**Corollary 3: the formula is right, the comparison is not.** Coupling $+Mc^2\,\delta y$ and $\langle\delta y\rangle=-Mc^2\langle\delta y\,\delta y'\rangle/k_BT$ give $k_BTG/(rc^4)$. Units and sign check. It needs $k_BT\gg\hbar c/r$. But Einstein's theory has gravitational waves. If those were thermal at $T$, equipartition gives $\langle h^{TT}_{ij}h^{TT}_{ij}{}'\rangle=16\,k_BTG/(rc^4)$. That is the same order, and light links between clocks would feel it. Replace the last sentence with:

> In Einstein's theory the part of the field that makes this shift is fixed by a constraint, so it adds no independent thermal noise of its own. Thermal gravitational waves, if present at the same temperature, would add noise of similar size in light links. So this is not a clean test between the two.

## 4. "What is ruled out"

- **Row 2, needs wording.** "Theorem 2 still forbids it for like pairs" is unconditional. Use: "Theorem 2 forbids it for like pairs if the medium is reflection positive with $h_{0x}$, $h_{0y}$ even."
- **Add a row.** "Lorentz-covariant medium with a massive or composite spin-2 operator: Einstein's sign for separated like bodies, through a contact term."
- **Closing paragraph, needs wording.** "Matter cannot be an onlooker" goes beyond the theorem, because the table itself lists onlooker escapes. Add "under A1 to A4".
- The A1 to A4 exclusion is fairly stated.

## 5. CHARGE.md, Theorem 1

**Sound.** I re-derived the commutator identity, the factor $\epsilon/(\epsilon-i\Delta)$, the strong limit and all three equivalences. The bound on $Q$ makes it form-bounded, so first-order level slopes exist. The clock claim holds for isolated bound levels in a uniform field.

**One wording point.** "So does the limit in 3" is true only on bound-state vectors. On scattering states the long-time average need not converge: for a free particle, an operator like $\cos\ln(1+|x|)$ keeps oscillating in $\ln t$. Write: "The limit in 3 then holds on bound-state vectors."

## 6. Is the significance fair?

Mostly. Theorem 1 is rightly called KNOWN. Theorem 2 should be sold as a modest conditional extension. "A version for like pairs that holds however strongly the medium interacts" needs "for reflection-positive media with even $h_{0i}$". The more useful lesson may be section 1's: for like pairs, whether $h_{0i}$ is even or odd under reflection decides the sign, not how the medium interacts. I made no priority search for that.
