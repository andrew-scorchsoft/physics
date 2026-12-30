# Breaking the equal-steps idea

D269 · 29 December 2026 · Claude Code agent, breaker. No specialist has checked this.

The claim attacked is in [EQUAL-STEPS.md](EQUAL-STEPS.md). Lattice spacing and time step are 1 below, so speed 1 means one link per step.

| Attack | Verdict |
|---|---|
| 1. Unitarity | **Survives.** Polchinski's sentence is right for one reading, which isn't this construction |
| 2. Hidden rotation | **Wounded.** False as stated: two bits per site give two speeds. It needs three extra conditions |
| 3. Tuning | **Wounded.** One rule for all species, but nothing protects $H$ if $H$ is the starting point |
| 4. Locality and causality | **Survives** where tested. No general proof |
| 5. Gravity | **Wounded badly.** No protection for spin 2 without gravity's own rule |

## 1. Unitarity: survives

**What they say.** [Polchinski](https://arxiv.org/abs/1106.6346), p. 2: one might continue from the Euclidean lattice, "However, a lattice propagator has an analytic structure not consistent with unitarity." [Collins, Perez and Sudarsky](https://arxiv.org/abs/hep-th/0603002), section 1.8, go further: "in none of them is the regulated theory a normal quantum mechanical model", and the lattice is "a purely Euclidean construct". [Their earlier paper](https://arxiv.org/abs/gr-qc/0403053) just assumes "real time, not an analytic continuation to imaginary time".

**The link between the two pictures (PROVED).** Let $T>0$ and $H=-\ln T$. A two-point function in lattice time is $\sum_n\rho_n e^{-E_n|t|}$, with $\rho_n\ge0$ and $t$ a whole number. By Poisson summation,

$$D_{\rm lattice}(p_0)=\sum_{m}D_H(p_0+2\pi m),\qquad D_H(p_0)=\sum_n\frac{2E_n\,\rho_n}{E_n^2+p_0^2}.$$

So the lattice propagator is a repeated sum of an ordinary, unitary one. This holds with interactions. We checked it in an interacting chain.

**The reading that's right.** Continue $D_{\rm lattice}$ to real energy and it has extra poles at $\pm E+2\pi i m$. No ordinary quantum system in continuous time has those. Use that propagator in a loop and it goes wrong: turning the contour leaves an edge term. In one loop at zero outside energy, with $E=0.7$, the lattice sum is 0.71884. The real-energy version gives $0.71884-0.02188i$. The edge term predicts exactly that imaginary part. It means decay where nothing can decay, so unitarity fails (NUMERICAL, agrees to $10^{-12}$).

**Why it doesn't hit the candidate.** Nobody has to use that rule. The loops are done in the Euclidean sum, then $T$ is diagonalised. Speeds are read off $H$'s spectrum. Operators placed between steps change the weights $\rho_n$, not the energies.

**Limits.** Positivity depends on the action. [Necco](https://arxiv.org/abs/hep-lat/0208052) says dimension-6 improvement terms violate it, and "complex eigenvalues may occur". There Polchinski's sentence is right without qualification.

## 2. Hidden rotation: false as stated

**Counterexample A: two bits per site (PROVED for the solvable model; also checked numerically).** Put two Ising spins, $A$ and $B$, on each site of a square lattice. Couple $A$ with strength $K_a$ along time and $K_b$ along space. Do the reverse for $B$. Choose $\sinh 2K_a\sinh 2K_b=1$.

- Steps are equal. A quarter-turn combined with swapping $A$ and $B$ is an exact symmetry.
- $T$ is strictly positive, and both species are massless.
- Onsager's solution gives $\sinh(E/2)=v\sin(k/2)$ with $v_A=\sinh2K_b$ and $v_B=\sinh2K_a$. So $v_Av_B=1$ and the ratio is free. At $K_a=0.7$ the speeds are 0.525 and 1.904. Exact diagonalisation at 10 sites gives 0.527 and 1.925.

In 3+1 dimensions, four free scalars that swap when the axes turn do the same. It's contrived, but it shows the rotation mustn't shuffle species.

**Counterexample B: the ground state picks a direction.** Let an extra finite variable $z$ label an axis, and couple two species to it with different strengths. The rule is symmetric and $T$ stays positive (NUMERICAL, 4 sites, one species). If $z$ orders along time, species with couplings $1+\kappa_i$ get $c_i^2=1/(1+\kappa_i)$ at leading order. That's for free-field species, and it's an argument, not a full proof. It would be a whole phase, not one tuned point.

**Where it does work.** Unequal speeds need a spin-2 term of dimension 4 (one species' energy minus another's). If the quarter-turns act on each species separately and aren't broken, they forbid it.

- Composite or strongly coupled particles are covered too, if the long-distance theory is a unitary, rotation-symmetric fixed point. We counted which rotation-breaking terms the lattice symmetry allows. The first have $(j_1,j_2)=(4,0)$ and $(2,2)$. The [unitarity bounds](https://arxiv.org/abs/1805.04405) (equation 35) put their dimensions at 5 or more and 6 or more. All are above 4, so they fade.
- That goes beyond perturbation theory, but it assumes the fixed point.
- Mass still matters. A free scalar has $c^2=M/\sinh M\approx1-M^2/6$ near rest. Heavy particles near the cutoff don't share the speed.

## 3. Tuning: one rule, but not a protected Hamiltonian

**Count.** Polchinski lists spatial gradient terms for "19 gauge multiplets". By hand that's 18 relative speeds, and couplings move them all. Equal steps set them with one structural rule, however many species there are. It also fixes the shared speed at one link per step. That beats tuning.

**But the steps must be exactly equal.** We computed one loop with a scalar coupled to a Wilson fermion. Both started with the same bare speed. With step ratio $\xi$ (NUMERICAL):

| $\xi$ | 1 | 1.05 | 1.5 | 2 | 8 |
|---|---|---|---|---|---|
| $(c_{\rm scalar}-c_{\rm fermion})/g^2$ | 0 | $4.5\times10^{-4}$ | $3.8\times10^{-3}$ | $6.3\times10^{-3}$ | $1.4\times10^{-2}$ |

Near $\xi=1$ the gap is about $0.009\,g^2(\xi-1)$. If $\xi$ were a dial, the [blurry-network](../blurry-network/README.md) limit of roughly $10^{-16}$ would need it set to about $10^{-14}$ for $g\sim1$.

**Adding a small local term to $H$** changes one species' speed by order one times its size. It brings back the forbidden dimension-4 term. So the idea is natural if the four-way sum is fundamental. It's fine-tuned if $H$ is.

**Can $H$ reveal it? Yes, but not simply at low energy.**

- For a suitable local operator, $\langle\phi_0e^{-nH}\phi_x\rangle=\langle\phi_0e^{-xH}\phi_n\rangle$ for all whole $n,x$. We checked this in an Ising chain. A term of size $\epsilon$ breaks it in proportion to $\epsilon$.
- In 1+1 dimensions, Baxter's corner matrices suggest a test on half of space: the fourth root of its density matrix acts as a quarter-turn (CONJECTURE, not tested).
- There's a low-energy fingerprint. For a massless scalar the only allowed correction is $\sum_\mu p_\mu^4$, so $E^2=p^2-\lambda\,(\sum_ip_i^4+|p|^4)$. An ordinary cubic lattice leaves the two terms independent. Here their ratio is fixed at 1.

## 4. Locality and causality: survives where tested

- **Free boson.** The couplings in $H^2$ fall by a factor $e^{1.76}$ per site in one dimension, as predicted by $\cosh\kappa=3$.
- **Interacting Ising chain in a field.** This isn't solvable. The weight of terms in $H$ falls about sevenfold per extra site, and the values agree for 6 and 8 sites. So $H$ is local with fast tails, at these couplings (NUMERICAL). The logarithm of a local $T$ needn't be local in general, and we found no theorem in one quick search.
- **Light cone.** For free bosons in $d$ dimensions, let $x_i=1-\cos k_i$ and $X=\sum x_i$. At $m=0$, $|v|^2=(2X-\sum x_i^2)/(2X+X^2)\le1$ (PROVED), and mass only lowers it. Free Wilson fermions also stayed below 1 in 400,000 random momenta. So wave packets don't beat the shared speed.
- The cone isn't strict. $H$'s tails let exponentially small signals outside it at once. Nothing is proved about the maximum speed with interactions.

## 5. Gravity: mostly stops here

- **Spin 2 isn't protected.** For a symmetric tensor field, the lattice symmetry allows 9 two-derivative terms and full rotation allows 4. If gravity's gauge rule holds exactly, only 1 term survives in both cases. That rule does the work, not the equal steps (NUMERICAL count). A non-gauge vector has the same problem: 3 against 2.
- **Positivity and equal treatment pull apart.** [Ambjørn, Jurkiewicz and Loll](https://arxiv.org/abs/hep-th/0105267), section 6, get positivity because their model "possesses a distinguished notion of (discrete proper) time". In 3 and 4 dimensions they prove it only for two steps. Their space and time links also differ. Treating every direction alike loses that proof.
- Gravity's action is unbounded below. They say this is suppressed "at least in d = 3".

## Strongest honest claim left

> Take a lattice model with equal steps and a positive one-step operator. Suppose the quarter-turn symmetry is unbroken and doesn't shuffle the light species. Suppose too that it flows to a rotation-symmetric theory. Then light scalars, spin-½ particles and gauge bosons share one top speed in ordinary real-time quantum mechanics, however strongly they interact. Corrections fade as powers of $Ea$ and $Ma$. No speed is tuned. This holds only if the four-way sum, not $H$, is the basic rule.

It corrects Collins and co-authors' "in none of them". Their general warning stands, because a generic $H$ still fails.

**Who'd care.** People who write about Lorentz violation in quantum gravity, and people building quantum simulations of gauge theories, who could use $-\ln T$ to avoid tuning speeds. Lattice theorists would probably say they knew it. It's a clarification, and doesn't meet the project's bar.

**Not opened.** Lüscher 1977 (the page came back empty). [Later work](https://arxiv.org/abs/hep-lat/0208005) says he proved positivity for Wilson fermions, but we haven't checked his conditions. Baxter's originals weren't opened either. This was an attack, not a priority search.

**Scripts.** [f_real_time.py](f_real_time.py), [f_counter.py](f_counter.py), [f_rules.py](f_rules.py), [f_tuning.py](f_tuning.py), [f_detect.py](f_detect.py).

**Verdict:** alive but wounded. **Chance a further round gives something specialists would use:** 25 out of 100.

**Best next calculation.** Two interacting species at equal steps, with $H=-\ln T$ taken directly. Measure both speeds as the size grows, then add $\epsilon$ to $H$ and show the gap return. Pair it with a proof that $-\ln T$ is local at weak coupling.

**What would change my mind.** Up: a proof of locality with interactions, or a reason in $H$ alone to pick the symmetric point. Down: a paper that already answers Polchinski this way, or an interacting model where $-\ln T$ has long-range terms.
