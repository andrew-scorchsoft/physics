# Referee report on A-THEOREM.md

D260 · 29 December 2026 · Claude Code agent, fresh hostile referee. No specialist has checked this.

**Overall.** No broken algebra. The trouble is the hypotheses. The fork is a map, not a theorem. Checks: [`aref_checks.py`](aref_checks.py).

| Section | Verdict | Would a specialist care? |
|---|---|---|
| 5 Commuting constraints | Needs exact wording; the heading is FALSE as stated | Somewhat |
| 2 Mirror theorem | Maths fine; the reading is fatal for matter with a conserved number | A little |
| 3 Squeeze | Fine, but nearly empty | Hardly |
| 4 Quadratic model | Fine; "stability forces attraction" is KNOWN | Hardly |
| 6 Compactness | Fine if energies add; trivial | No |

## Section 5: commuting constraints

**Proof.** One patch: commuting $G$s make $[p_i(x),p_j(y)]$ a number, not zero. The conclusion survives, because a shift of $p_j$ isn't a number.

**Lattice.** Use a finite shift. If $e^{-iP\cdot d}$ moves one long-wavelength packet of $p_j$ by more than its width, $P$ can't commute with every $p_j(y)$. State the assumption: *$P$ generates shifts on low-energy states.* A Fermi sea may break it.

**That assumption is the whole result.** Conserved momentum need not generate shifts. Counterexample (by construction; bookkeeping checked on a ring): particles carry fixed labels $p$ and $\varepsilon$, as in a lattice gas.

- The densities $\sum p\,n_p(x)$ and $\sum\varepsilon\,n_p(x)$ commute everywhere.
- A particle hops a distance $d$ along $p$, taken along a lattice axis. The hop carries a phase built from $\varepsilon\,d\cdot A$ and $p_id_jh_{ij}$, which shifts $E$ and $\pi$. Since $p_id_j$ is symmetric, all section 4 constraints are kept.
- A head-on pair along $x$ can become one along $y$. Both sums stay fixed at the site.

So energy and momentum *labels* can move, collide and source undressed commuting constraints. The real objection is different: the label isn't the Hamiltonian, so nothing puts an atom's binding energy in it.

**The energy step is nearly empty.** In any gauge theory a charged particle's hop must be dressed. So the undressed "matter Hamiltonian" never contains its kinetic energy. Dressing isn't an exotic loophole.

**Known matter.** Pretko's gravity paper ([1702.07613](https://arxiv.org/abs/1702.07613)) has an energy label only and leaves emergent momentum to future work. Suassuna's C2 already says such generators commute and spatial shifts don't. Gu and Wen not opened.

**Safe wording:** "Undressed commuting constraints can't have as charge the generator of matter's translations, or matter's own Hamiltonian density. Conserved labels are not excluded."

## Section 2: mirror theorem

The inequality is right for coaxial lumps on a tensor-product space.

**1. Conserved number.** PROVED: let $\Theta Q_L\Theta^{-1}=Q_R$, and let $H$ conserve $Q_L+Q_R$. Split each $C_\alpha$ by the charge $q$ it carries. For $q\ne0$ the $(q,q)$ part of $\sum C_\alpha\Theta C_\alpha\Theta^{-1}$ must vanish. It is a positive form, so every $C^q_\alpha=0$. ∎

So conserved matter never crosses the mirror, or $\Theta$ flips its number and the image is **antimatter**. Bachas's last page says so: "the mirror partner must be made of antimatter!" The file doesn't pass this on.

**2. Ordinary matter outside the hypotheses.** Put two identical free bosons on two coaxial rings, with hopping $g$ between them. Then $Z_{\rm par}/Z_{\rm anti}=1+\tanh^2(gt)>1$: the parallel pair is **lower**. Fermions go the other way.

**3. What the "energy" is.** If a lump and its image can annihilate, $Z_{\rm anti}$ at long times measures the vacuum, not a pair at distance $r$.

**4. The sign is put in.** $K$ alone reverses a matter current. $K$ with charge conjugation keeps an electric current, and the same inequality then gives magnetism's sign. The choice of $\Theta$ picks the sign, not positivity.

**Repair.** For distant lumps, cut hopping at the mirror, as Bachas does with a wall. The error should be exponentially small. The theorem then covers lumps coupled through neutral, mirror-positive mediators. Gravity-like matter isn't shown to be in that class.

**Minor.** Total spin works if $K$ is replaced by time reversal and positivity is assumed for that $\Theta$. A chemical potential is harmless if nothing crosses, and fatal if $\Theta$ flips $Q$.

## Section 3: squeeze

The Fourier step and signs are right. Now take an ordinary stiffness $\tfrac\kappa2(h-h')^2$ across the mirror, with $h$ tangential and $K$-odd. Its cross term is $-\kappa hh'=+\kappa h\,\Theta h\Theta^{-1}$, the forbidden sign. So **an elementary drag field with positive gradient stiffness is excluded by hypothesis.** Only $(h+h')^2$ is allowed. That gives a staggered response, which "smooth $1/r$" leaves out.

- **Free photon.** With $\Theta$ = reflection times time reversal, Maxwell's $B^2$ has the wrong cross sign, so the photon is outside the hypotheses. With charge conjugation added it is inside, with tangential $A$ even.
- **Magnetism.** Parallel currents attract with $1/r$. The theorem never applied.
- **What remains.** A composite $K$-odd field can't have a smooth $1/r$ tail here.

Plain positivity already excludes Einstein's sign, so the squeeze adds nothing against gravity.

**Bachas's remark, settled.** What is held fixed isn't the main point. A real current enters as $e^{+\int J\cdot A}$, and his $\Theta$ keeps it. The image moment is $-m+2\hat n(m\cdot\hat n)$, so coaxial images are parallel, with the usual dipole energy $-(m_t^2+2m_n^2)/r^3$. He flips both the image and the energy, which suits a source entering as a phase. The flips cancel, so "attractive" stands. Read literally, though, his image rule makes antiparallel coaxial loops attract, and real ones repel. His $\Theta$ includes charge conjugation, so none of this supports section 2.

## Section 4: quadratic model

- **Local and commuting:** yes. **Bounded:** only on the constraint surface, without sources. With matter that can move, a ripple of wavelength $L$ gains energy density $\propto\rho^2L^2$, so nothing bounds the energy per volume. Horn one is held to a stricter standard.
- **Equivalence:** stronger than claimed. With $b=(1+c_2)/(2+c_{13}+3c_2)$ fixed in advance, the scalar speed matches too (100 points, $10^{-14}$). $\alpha_2$ is untested. It is linearised Einstein–aether theory.
- **"Stable gravitons force masses to attract":** KNOWN. The map gives $e=2q/c_{14}$, so $e>q$ means $c_{14}<2$. [Jacobson](https://arxiv.org/abs/0801.1547) section 2 says gravity repels if $c_{14}>2$. Section 4 gives spin-0 energy the sign of $c_{14}(2-c_{14})$ for general couplings, not only $\alpha_{1,2}=0$. Correct the credit. Also say "a stable vacuum": graviton stability alone doesn't give $e>q$.
- **Beyond Jacobson and Salem:** only the Gauss-law reading of Salem's $1/r$.
- **Missing:** the preferred-frame limit on $\alpha_1=-8q/e$, which forces $e\gg q$.

## The fork as a paper statement

Not yet. Nonlinear coupling without constraints, and dressed or non-commuting constraints, sit outside both horns. What can be said:

> With linear coupling and no constraint, Einstein's $1/r$ drag is excluded (Suassuna). Linearised Einstein–aether theory shows that local commuting constraints allow it for prescribed sources. Undressed, such constraints can't be sourced by the generator of matter's translations or by its Hamiltonian density.

That is a paragraph in a review. The conserved-number lemma is a useful warning, but I didn't search for earlier versions.

**Verdict:** universal theorem dead; mirror and squeeze true but off target; section 5 alive once reworded. **Chance a further round gives something specialists would use: 12 out of 100.**

**Best next calculation:** can a finite-range dressed charge include *binding* energy? **What would change my mind:** a neutral, mirror-positive model with a long-range spin force between separated lumps.
