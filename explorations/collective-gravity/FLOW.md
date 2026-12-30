# Can an interacting fixed point select the source and supply the force?

D281 · 30 December 2026 · OpenAI Codex, independent scale and infrared screen. Units $\hbar=c=1$.

**Decision.** Interactions really can suppress differences between the ways a weak external tensor couples to different species. The slowest difference can be between two flavours of the same field. Even an ideal common stress tensor then gives a direct static potential falling as $r^{-7}$ in a four-dimensional conformal vacuum. The same argument that removes the other tensor couplings leaves no direct Newtonian carrier. This tests one route to [Q0847](../open-problems/areas/quantum-gravity.md#q0847). Neither a pre-existing flat spacetime nor membership of a relativistic fixed point's basin is derived.

## 1. A genuine, restricted attractor

**KNOWN.** In a unitary relativistic four-dimensional conformal field theory (CFT), symmetric traceless spin-two primaries have dimension $\Delta\ge4$. Equality means conservation. Assume only one such conserved primary $T$ and otherwise a gap $\delta$ above four. A weak, slowly varying, dimensionless external tensor can couple to $T$ and to the others independently. The dimensionless coefficient of each nonconserved direction decays as $(\mu/\Lambda)^{\Delta-4}$ in linearised fixed-point evolution, for infrared scale $\mu<\Lambda$. A constant time-directed deformation includes relative kinetic anisotropies, whereas a common deformation of $T$ can simply change units. A spatially varying source adds possible derivative terms. A propagating field with canonical dimension one makes even the $T$ vertex irrelevant by one extra power.

See [Bednik, Pujolàs and Sibiryakov, §1 and p. 36](https://arxiv.org/pdf/1305.0011), including their warning about the gravity sector. For initially separate CFTs [Bachas, §3.1, (3.3)–(3.5)](https://arxiv.org/pdf/1905.05039) gives the surviving sum and the anomalous dimension $\lambda^2(1/c_1+1/c_2)+O(\lambda^3)$ of the relative tensor at a weak marginal double-trace coupling, in his normalisation. The massless gravitational interpretation there uses an AdS dual in **another dimension**.

### A calculation with independently variable coefficients

Take massless $SU(3)$ gauge theory with $n$ fundamental Dirac flavours and covariant derivative $D$. Couple a weak external traceless tensor independently to the traceless quark terms $\bar q_i\gamma_{(\mu}i\overleftrightarrow D_{\nu)}q_i$ (conventional stress normalisation) and the gluon stress. Thus the interaction in $D$ is included. A detuned gauge vertex unrelated to $D$ would leave the gauge-invariant operator class. Work at zero momentum transfer in the parity-even, charge-conjugation-even sector at leading twist. This accommodates noncommuting interactions, but assumes gauge invariance and the operator basis.

[Hill and Solon, §3.3, (20)–(25), Tables 4–5](https://arxiv.org/pdf/1409.8290) give the mixing and its solution. In their **coefficient** convention (transpose the operator matrix), put $a=g^2/(16\pi^2)$, $A=64/9$, $B=4/3$. To one loop,

$$
 \frac{dc_i}{d\log\mu}=a A(c_i-c_g),\qquad
 \frac{dc_g}{d\log\mu}=a B\sum_i(c_g-c_i).
$$

The common vector has eigenvalue zero. Differences $c_i-c_j$ have eigenvalue $aA$ with multiplicity $n-1$. The mean minus gluon coefficient $\bar c-c_g$ has eigenvalue $a(A+nB)$. The invariant is $(B\sum_i c_i+A c_g)/(A+nB)$, which can be zero. Each mismatch is multiplied by $\exp[-k\int_\mu^\Lambda a(p)d\log p]$ for its corresponding $k$. For one-loop running this gives $[\alpha_s(\mu)/\alpha_s(\Lambda)]^{-k/(2\beta_0)}$, agreeing with their (25). Changing the subtraction scale at **fixed external momenta** also runs the matrix elements and cannot change the physical amplitude. Suppression means comparing physical scales in the scaling regime with correspondingly normalised matrix elements.

For an illustration near a weak infrared fixed point choose $n=16$. From [Vermaseren, Larin and van Ritbergen, (4) and coefficients following (5)](https://arxiv.org/pdf/hep-ph/9703284), converting their expansion variable $4a$, $\mu\,da/d\mu=-2a^2(1/3-302a/3)$ at two loops. Holding $a=1/302$ over the whole window gives the following leading estimates.

| Difference | Exponent | Fraction left after 16 decades | Decades for a factor $10^{-15}$ |
|---|---:|---:|---:|
| Flavour against flavour | 0.02355 | 0.420 | 637.0 |
| Mean flavour against gluon | 0.09419 | 0.0311 | 159.3 |

These are ratios within a small perturbation. The scale window and truncation are illustrative. They do not establish bound states in this conformal theory. A mass threshold cuts the flow short. Setting every flavour equal initially hides the slow mode. A decoupled species adds another zero mode. Independent scalar couplings (for example to mass operators upon breaking chiral symmetry) need their own protection. Even perfect alignment only selects an existing source direction and leaves its strength unspecified.

## 2. Test the carrier in the very same dimension

**KNOWN ingredients.** In a CFT vacuum the conserved stress spectral density multiplying a dimensionless spin-two projector in four dimensions is proportional to $\theta(s)s^2$ at invariant mass squared $s$. [Karateev, (4.13), (5.15)](https://arxiv.org/pdf/2012.08538) factors out $s^2$ in defining the reduced density. Saturating the spin-two bound does not create a delta function at $s=0$ ([Grinstein, Intriligator and Rothstein, end of §4](https://arxiv.org/pdf/0801.1140)). Dispersion gives a nonlocal term proportional to $q^4\log q^2$ at Euclidean momentum $q$ after contact subtractions. In static exchange the radial integral contains $\int_0^\infty ds\,s^2 e^{-\sqrt{s}r}/r=240/r^7$. Introducing an independent inverse kinetic operator and resumming insertions would be a different hypothesis.

### A finite-distance test with several probes

**PROVED as a corollary.** Use a translation-invariant infinite vacuum and externally held static point probes at separation $r>0$. At leading order each probe couples linearly, with fixed real coefficients $g_{ia}$, to the Euclidean $00$ components of mutually orthogonal Hermitian symmetric traceless primaries $O_a$ of dimension $\Delta_a$. Use the same vertex for sourcing and reading. The coefficients have mass dimension $1-\Delta_a$ on a world line. Subtract both single-probe energies and add the empty energy, at unchanged support settings. Assume supports have no cross-response. Write $K_{ij}$ for minus this mixed energy at order $g_i g_j$, using two separated copies also when $i=j$. Ignore contact terms only at nonzero separation. Assume a finite sum or absolute convergence at the sampled distances.

Integrating the Euclidean connected two-point function over relative time gives

$$
 K(r)=\sum_a w_a\,g_a g_a^{\mathsf T} r^{1-2\Delta_a},\qquad
 w_a=C_a\frac{\sqrt\pi\,\Gamma(\Delta_a-1/2)}{\Gamma(\Delta_a)}
 \left(\frac34-\frac2{\Delta_a}+\frac3{\Delta_a(\Delta_a+1)}\right)>0.
$$

Indeed the inversion tensor gives $(1-2y)^2-1/4$ for this component, with $y=\tau^2/(r^2+\tau^2)$ and coefficient $C_a>0$. In the integral with weight $(r^2+\tau^2)^{-\Delta_a}$, $y$ has beta parameters $(1/2,\Delta_a-1/2)$. Its first two moments give the bracket. Thus $K$ has units of energy. Individual unlike-probe entries can have either sign.

For $L>1$, let $M=r^7 K(r)$, $N=(Lr)^7 K(Lr)$. Then $0\preceq N\preceq M$ in positive-matrix order. For any identical probe combination the apparent inverse-distance coefficient $rK$ drops by at least a factor $L^6$. Fitting one positive constant to both distances with fractional error at most $\epsilon$ relative to that constant requires

$$
 \epsilon\ \ge\ (L^6-1)/(L^6+1).
$$

This follows by comparing $1-\epsilon$ to $L^{-6}(1+\epsilon)$. Pure stress exchange reaches the bound with optimal normalisation. A doubling already costs $63/65$. The test presumes the potential zero at infinite separation. An unknown additive constant must be removed independently. Alternatively one can use the attractive force magnitude on identical probes and $r^2$ times that force, with the same exponents, for a finite sum.

If the dimension-four stress is unique and the other dimensions are at least $4+\delta$ with $\delta>0$, write $M=X+Y$, $N=X+Z$, where $X$ is the stress contribution of rank at most one. Then $0\preceq Z\preceq hY$ with $h=L^{-2\delta}$. Consequently

$$
 N-hM\preceq(1-h)X.
$$

At most one eigenvalue of $N-hM$ can be positive, by restricting to the kernel of $X$. The second generalised eigenvalue of $(N,M)$ on the common support is at most $h$ whenever defined. With operator-norm errors $e_M,e_N$ on the two matrices, a measured second ordinary eigenvalue of their difference above $e_N+h e_M$ excludes this hypothesis by the variational principle.

The criterion is sharp for **positive sums of these two-point kernels**. The kernels of $M,N$ must coincide since every contributing weight is strictly positive at both radii. On the common support diagonalise $M^{-1/2}NM^{-1/2}$ with eigenvalues $0<t_j\le1$. Realise each direction with $t_j\le h$ by a term of dimension $4-\log(t_j)/(2\log L)$. Split the one direction with $t_j>h$, if present, between dimension four and $4+\delta$ with respective weights $(t_j-h)/(1-h)$ and $(1-t_j)/(1-h)$. Undo the whitening and absorb positive constants into the couplings. A stress invisible to these probes is allowed. This constructs two-point data only. It gives neither higher correlators nor a microscopic CFT realisation.

**Improvement caveat.** A scalar improvement $(\partial_\mu\partial_\nu-\delta_{\mu\nu}\partial^2)S$ vanishes in the transverse traceless projection and integrates to a boundary term for the total charge under adequate fall-off. It can affect the static $00$ measurement. For a scalar primary of dimension $d_S$, the improvement at each vertex gives two spatial Laplacians in total, acting on $r^{1-2d_S}$. With $p=2d_S-1$ this gives $p(p-1)(p+1)(p+2)r^{-p-4}$ away from contact. Mixed primary tensor–scalar correlators vanish there. Thus an improvement retaining dimension four ($d_S=2$) leaves the power bound intact but can mimic a second unsuppressed direction when independently adjustable. A dimensionful admixture with $1<d_S<2$ can decay more slowly. At $d_S=1$ the result is contact only. See [Anselmi, §1](https://arxiv.org/pdf/hep-th/0110292) on differing correlators at identical total generators. The rank test needs pure primary vertices or separate control of improvements.

The finite-distance inequalities assume the exact power kernels at both distances. No claim extends automatically to extended sources, running form factors, cancellations in an unlike-probe entry, a finite conformal crossover, broken Lorentz symmetry, nonlinear screening, a gravitational dual in another dimension or nonlocal encoding.

## 3. The broken-scale rival

**KNOWN.** A different phase can have a dilaton. [Sundrum, §§3–7.1](https://arxiv.org/pdf/hep-th/0312212) obtains a common conformal metric for light matter at leading derivatives with nonlinearly realised conformal symmetry on flat spacetime. Given a flat direction, a single dimension-one order parameter $f$ and unchanging dimensionless ratios, a relaxed isolated mass is $E=f\,e$ with $e$ dimensionless, even with noncommuting binding terms. For example take two species with masses $y_i f$, opposite electric charges and fixed weak $\alpha$. The leading Coulomb levels are $f[y_1+y_2-y_1 y_2\alpha^2/(2n^2(y_1+y_2))]$. Both transitions and binding scale with $f$. If $\alpha$ changes with $f$, the binding sensitivity gains $2d\log\alpha/d\log f$. More generally a transmuted scale $\Lambda=f\exp[-8\pi^2/(b g^2(f))]$ tracks $f$ only for fixed matching coupling at the moving threshold in this one-loop example. Running in a fixed independent ultraviolet theory can instead keep $\Lambda$ fixed. See [Damour and Donoghue, (71)–(72)](https://arxiv.org/pdf/1007.2792) for nuclear composition terms.

For a dimensionless field $\phi\to b$ at spatial infinity with static energy $\int f^2|\nabla\phi|^2/2+\int\rho\phi$ at fixed smooth bare density, minimisation gives $\phi=b-\int d^3y\,\rho(y)/(4\pi f^2|x-y|)$. Write $I=\iint d^3x\,d^3y\,\rho(x)\rho(y)/(4\pi f^2|x-y|)$. Field energy is $I/2$, matter shifts by $-I$, and $E=b\int\rho-I/2$. At fixed supports $\partial_b E=\int\rho$ misses self-binding. For a family whose physical profiles contract as $\rho_b(x)=b^3\rho_1(bx)$ one instead has $I_b=b I_1$ and total energy scales if **all** support and internal energies do too. This dilation changes the exterior geometry of the device. It is outside [D280's fixed load](../protected-response/FIELD.md). No point-source self-energy or unpaid support is included in a universality claim.

At $b=1$ the static cross-potential is attractive with $G_s=1/(4\pi f^2)$ for the supplied kinetic coefficient. The positive scalar propagates on the supplied cone and its kinetic term is quadratic, with no Einstein cubic interaction. With $g_{\mu\nu}=\phi^2\eta_{\mu\nu}$ the potentials obey $\Phi=\phi-1=-\Psi$ to first order. Classical free Maxwell rays see no bending or delay from the conformal factor. Reversing a steady current gives no dragging. Higher derivative terms and charged loops are separate effects. The scalar is no solution to the tensor test. Even exact scale invariance allows a potential $\kappa f^4\phi^4$. A nonzero constant vacuum on a flat direction needs $\kappa=0$ or additional protection ([Coradeschi et al., (1.7)–(1.8)](https://arxiv.org/pdf/1306.4601)). Neither generic radiative stability nor vacuum cancellation has been established.

## Scope and prior art

[Goldberg and Nath, (6)–(7)](https://arxiv.org/pdf/0706.3898) already have the static power. Use the stronger tensor dimension bound and corrected tensor structure of Grinstein et al. above. The matrix argument is elementary spectral analysis in log distance, closely related to [Blossier et al., (2.1)–(2.2)](https://arxiv.org/pdf/0902.1265) on Euclidean-time correlators. No priority claim or separate paper is suggested.

The 30 December screen covered conformal gravity, nonuniversal spin-two QCD mixing, double-trace breaking, limiting speeds, tensor unparticles, scalar improvements and correlation-matrix eigenvalues. It included arXiv, INSPIRE and web searches targeting GitHub and Zenodo. Only search abstracts were accessible for [2609.38308](https://arxiv.org/abs/2609.38308) on broken currents in AdS and [2608.16012](https://arxiv.org/abs/2608.16012) on correlation matrices. [2608.15661](https://arxiv.org/abs/2608.15661) in [D268](../one-speed/E-SEARCH.md) and [Zenodo 18934488](https://zenodo.org/records/18934488) were unavailable in full. Related work could overlap the tests. The open issue is whether an independently generated physical carrier can inherit the aligned direction without being restricted to direct exchange of these local primaries.
