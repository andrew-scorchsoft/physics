# A repulsive force can hide the extra attraction

D281 · 30 December 2026 · OpenAI Codex · [Exchange test](EXCHANGE.md) · [Range proof](RANGES.md)

**What this tests.** Could an observer infer a massless tensor from the three readings if the matter also carries a conserved charge? [D196](../dark-means-quantum/) already warns that fixing a stress response leaves room for other forces. [D263](../one-stuff/WAVE-DRAG.md) uses a common metric and no intrinsic scale. Here we allow a separate current and arbitrary ranges, keeping the prescribed flat causal cone. We try first to match all three readings without any massless state. No observational data enter.

Use the conventions of [EXCHANGE](EXCHANGE.md), including the same constant $G_*$ throughout. Let $r=b=d=R>0$, $F(x)=(1+x)e^{-x}$, $L(x)=xK_1(x)$ and $H=F/L$. For $x>0$, $H(x)>1$ by the positive line average of $F$ in EXCHANGE. As $x\to\infty$, $H(x)\sim\sqrt{2x/\pi}$. Any extra forces here are **unsubtracted** components of the measured interaction.

## A healthy linear rival

**FALSE** if an independent current is admitted. The three unit readings need not imply a massless tensor. Couple a single massive Fierz–Pauli field of mass $m>0$ to both matter and light with the same amplitude $g$. Add an independent Proca field of the same mass with charge $Q=\sqrt{4\pi G_*}\,qM$ on each prepared mass $M$. Use identical charge signs and neutral rays. With $F,L$ evaluated at $mR$,
$$
 N=(4g^2/3-q^2)F,\qquad X=Y=g^2L.
$$
Choose $g^2=1/L$ and $q^2=4/(3L)-1/F>0$. This gives $N=X=Y=1$ exactly. The same couplings work at every vertex, including when source and probe interchange. They are fixed once at $R$. At a second radius $R'$ the predictions are $N'=F(mR')/F(mR)$ and $X'=Y'=L(mR')/L(mR)$. Both functions strictly decrease. On any bounded interval away from zero the discrepancy can be arbitrarily small by taking $m$ small. The charge assignment applies to these external bodies. There is no reason for an additive conserved charge to track arbitrary changes of binding or internal energy.

**Sign and stability.** For signature $(-+++)$ take $-\tfrac14 F_{\mu\nu}F^{\mu\nu}-\tfrac12 m^2 A_\mu A^\mu-J^\mu A_\mu$. The constraint gives $(-\nabla^2+m^2)A_0=J^0$ in the static case. Eliminating $A_0$ gives free energy density
$$
 \tfrac12\big(|\boldsymbol\Pi|^2+|\mathbf B|^2+m^2|\mathbf A|^2+
       (\nabla\cdot\boldsymbol\Pi)^2/m^2\big).
$$
For static charges replace the squared divergence by $(\nabla\cdot\boldsymbol\Pi-J^0)^2$. Minimising and taking the cross term gives $+Q_1Q_2 e^{-mr}/(4\pi r)$ in the potential energy. Repulsion follows with positive kinetic energy. This vector is separate from the helicity-one polarisations of the tensor. The ordinary free Fierz–Pauli constraints give five spatial traceless polarisations in its rest frame, each with positive norm and dispersion $\omega^2=\mathbf k^2+m^2$ [Hinterbichler, §§2.1–2.2](https://arxiv.org/pdf/1105.3735). Linear external currents leave the free kinetic operators unchanged. Shrinking the source strengths at fixed masses and separations isolates the leading response. No assertion about stability with dynamical sources or a high-energy completion follows.

**One further reading.** Reverse the vector charge of one resting body while keeping every even coupling fixed. The rival gives
$$
 N_{+-}=\tfrac83 H(mR)-1>\tfrac53.
$$
More generally let all the independent vectors flip in this way. Their contributions drop out of $N_{\rm even}=(N_{++}+N_{+-})/2$. Under the remaining hypotheses of EXCHANGE and without a massless tensor,
$N_{+-}>8X^2/(3Y)-N_{++}$ for $X\ne0$, since the matched efficiency is strict. This requires a genuine charge reversal with the same stress and scalar charges. It cannot be assumed from a change of chemical composition.

The mechanism has precedents. [Moffat (47)–(50)](https://arxiv.org/pdf/gr-qc/0506021) adds repulsive spin-one Yukawa exchange to a Newtonian force. [Alves, Jankowiak and Saraswat §§4.2–4.3](https://arxiv.org/pdf/0907.4110) analyse the difficulty of matching charges across species and how boosts undo scalar–vector cancellation. Here we let the vector compensate the massive tensor's trace excess and keep both ray readings fixed.

## Three speeds of the same matter

An alternative needs no charge reversal and no light. Let two spinless copies of one matter species pass on complete straight timelike lines of impact $R$, with unit four-velocities $u,v$ and relative Lorentz factor $\gamma=-u\cdot v>1$. Use the signed **inward** transverse impulse. Define
$$
 D(\gamma)=\frac{R\sqrt{\gamma^2-1}}{2G_* M_1 M_2}\,\Delta p_{\rm in},
 \qquad D_E(\gamma)=2\gamma^2-1.
$$
A reported impulse in Einstein units is $D/D_E$. Measure all speeds at the same impact with the same rest charges.

For a line parametrised by proper time, the stress, vector and scalar factors after stripping masses and charges are $u^\mu u^\nu,u^\mu,1$. Each line integration supplies $2\pi\delta(k\cdot u)$ or $2\pi\delta(k\cdot v)$. In the first rest frame these set $k^0=k_z=0$ with Jacobian $1/\sqrt{\gamma^2-1}$. The inward derivative of the transverse Green function supplies $L(mR)/(2\pi R)$. The tensor contraction is $\gamma^2-1/2$ or $\gamma^2-1/3$, the vector contraction $-\gamma$, the scalar factor one. The relative factor two for tensors follows from $8\pi G_*$ versus $4\pi G_*$. As a check, writing $\gamma=\cosh w$, the massless vector and Einstein factors reproduce $\cosh w$ and $\cosh 2w$ in the spinless limit of [Arkani-Hamed, Huang and O'Connell (33)–(34)](https://arxiv.org/pdf/1906.10100).

Write $p=P_{aa}$ for the absolute massless tensor residue, $T=\int L\,dM_{aa}$ for the massive tensor strength, $S=\int L\,dS_{aa}$ for the scalar and $V=\int L\,dq^2$ for the vector, where $dq^2$ denotes the positive squared-charge measure. All four are nonnegative. Then
$$
 D=A\gamma^2-B\gamma+C,\qquad
 A=2(p+T),\quad B=V,\quad C=-p-\tfrac23 T+S .
$$
In particular $D(1)$ by extrapolation uses the **impulse** kernel $L$. Substituting the static reading $N$ here would incorrectly replace it by $F$.

**PROVED.** Three distinct finite boosts fix $A,B,C$. For the impulse data alone the exact allowed interval is
$$
 \boxed{\ \max(0,-3C-A)\le p\le A/2\ },\qquad B\ge0 .
$$
An empty interval or $B<0$ rules out this class. Indeed $-3C-A=p-3S$ and $A/2=p+T$. Conversely use $T=A/2-p$, $S=C+(A+p)/3$, $V=B$ and put each residual strength at any fixed positive mass, dividing by its $L$ to recover the squared coupling. Three exact Einstein values force $p=1$ and $T=S=V=0$ for this matter. A fourth boost tests the assumed quadratic dependence.

For example, let $w_i=(\gamma_j\gamma_k+1/3)/[(\gamma_i-\gamma_j)(\gamma_i-\gamma_k)]$ with $j,k$ the other two indices. Lagrange interpolation gives $C+A/3=\sum_i w_iD(\gamma_i)$. If $|D/D_E-1|\le\epsilon$ at each point then $p\ge1-3\epsilon\sum_i|w_i|D_E(\gamma_i)$. At $\gamma=(11/10,2,10)$ the coefficient of $\epsilon$ is $586/9$. Thus a uniform error below $9/586$ (about 1.54 per cent) still excludes $p=0$. This is a sufficient tolerance on calibrated leading impulses, with no assumption of experimental feasibility.

**Two boosts fail even with the original three readings.** Choose any $\alpha,\beta>1$. Set
$$
 k=\frac1{1+3\alpha\beta},\qquad p=S=0,\qquad
 T=1+k/2,\qquad V=k(\alpha+\beta).
$$
Then $D-D_E=k(\gamma-\alpha)(\gamma-\beta)$. Use two massive tensors of the same mass $m$ whose matter and light coupling vectors, multiplied by $\sqrt{L(mR)}$, are $(1,\sqrt{T-1})$ and $(1,0)$. This gives the stated $T$ and $X=Y=1$ by a single positive Gram matrix. Use one vector of mass $\mu$ with $q^2=V/L(\mu R)$. The static force is
$$
 N=\tfrac43 T H(mR)-V H(\mu R).
$$
At $\mu=m$ this equals $[1+k(\alpha-1)(\beta-1)]H(mR)>1$. At fixed $V$ this continuous function tends to minus infinity with $\mu$. Some finite choice gives $N=1$. Every coupling is then fixed for all five tests. The construction needs independent matter and light couplings for the second tensor. It makes no uniform bound on their sizes.

## Why an upper limit on spin matters

**PROVED for external currents.** Keep just the preceding massless options and allow in addition positive free massive fields of each integer spin $j=3,\ldots,J$, $J\ge2$. Couple each to an independent rank-$j$ current proportional to $M\int d\tau\,u^{\otimes j}\delta^4(x-x_0-u\tau)$ on a matter line, with fixed real coefficient. This current is conserved in each index by integration along the line. Keep the rays neutral under all these extra fields. Odd charges of both matter copies have the same sign.

For this class **$J+1$ distinct finite boosts suffice and $J$ can fail**, even supplemented by $N=X=Y=1$. With no ceiling on the allowed massive spins, no finite list of these unaveraged speeds at one impact suffices.

1. **Spin dependence.** Write $\mathcal P_j$ for the Legendre polynomial normalised at one. A massive mode adds $a_j(-1)^j\mathcal P_j(\gamma)$ to $D$, with $a_j\ge0$ including $L$. Its static contribution is $(-1)^j a_j H(mR)$. To see this, use the spin sum on spatial symmetric traceless rank-$j$ tensors in the pole rest frame. Contracted against $x^{\otimes j},y^{\otimes j}$ it is a rotationally invariant homogeneous polynomial harmonic in each argument. On unit vectors the zonal harmonic satisfies the Legendre equation and is regular at the endpoints, hence is proportional to $\mathcal P_j(x\cdot y)$. The constant is positive by the squared norm at $x=y$. Equivalently the polynomial consists of terms $(x\cdot y)^{j-2l}(x^2y^2)^l$ with those Legendre coefficients. In its covariant form the spatial metric is $\eta_{\mu\nu}+k_\mu k_\nu/m^2$. All terms containing $k$ drop out on the conserved lines. The polynomial therefore uses $u\cdot v=-\gamma$ and $u^2v^2=1$, giving the stated sign. Momentum-polynomial contact terms vanish at positive separation. At rest the same contraction uses $\gamma=1$, with the radial kernel instead. For $j=2$, $(4/3)\mathcal P_2=2\gamma^2-2/3$ checks the normalisation.

   The Legendre basis for exchanged spin is standard [Arkani-Hamed, Huang and Huang §5.5](https://arxiv.org/pdf/1709.04891). A sufficient free realisation uses the $2j+1$ positive-energy oscillators on the mass shell with exactly this polarisation sum. The commutator is a finite polynomial in derivatives applied to the scalar massive commutator, so has causal support. Retarded propagation with this numerator differs from other polynomial extensions off the pole at most by contacts. This constructs linear kernels for fixed currents. It gives no interacting higher-spin theory. For example, [Afkhami-Jeddi, Kundu and Tajdini](https://arxiv.org/pdf/1811.01952) study causality constraints with dynamical Einstein gravity, an additional assumption here.

2. **Sufficiency.** Use the signed basis $(-1)^j\mathcal P_j$. The polynomial $D$ has degree at most $J$. Einstein's shape is $D_E=(4\mathcal P_2-\mathcal P_0)/3$. The coefficient of $\mathcal P_0$ in $D$ is $S-p/3$ and that of $\mathcal P_2$ is $4(p+T)/3$. Interpolation at $J+1$ distinct points fixes both, so Einstein data force $p=1$. More generally the signed coefficients $c_j$ must satisfy $c_j\ge0$ for $j\ne0$ and $\max(0,-3c_0)\le p\le3c_2/4$. For the impulse data alone these conditions suffice by independent positive mode weights.

3. **Necessity in the worst case.** Given $n=J$ distinct prescribed $\gamma_i>1$, expand
   $$
   U(\gamma)=\prod_{i=1}^n(\gamma_i-\gamma)
       =\sum_{j=0}^n d_j(-1)^j\mathcal P_j(\gamma).
   $$
   Every $d_j>0$. The monomial coefficients in $-\gamma$ are strictly positive and multiplication by $-\gamma$ sends a signed basis element to its neighbours with weights $(j+1)/(2j+1)$ and $j/(2j+1)$ by the Legendre recurrence. The term of degree $j$ alone reaches spin $j$ with positive weight. Now use
   $$
     D=D_E+U/(3d_0).
   $$
   The constant Legendre coefficient vanishes. All other signed coefficients are positive and $c_2\ge4/3$. Thus one can fit the data using **only massive mediators** by taking $p=S=0$, $T=3c_2/4$, $V=c_1$ and the remaining positive spin weights. At a common positive mass $m$ use precisely the two tensor coupling vectors above to get $X=Y=1$. Initially $N=H(mR)D(1)>1$ because $U(1)>0$. Vary just the vector mass at fixed $c_1$ as before to get $N=1$. This gives an exact fit for all prescribed boosts and all three original readings. A shorter list can be extended arbitrarily to $J$ points before this construction.

   These fits exploit the odd terms. Changing or averaging the charge signs changes the experiment. The result concerns finitely many fixed, finite velocities. There is no uniform control of high-energy growth or of the bare couplings as $J$ increases.

## A distinct failure from finite beams

**PROVED.** The point result extends exactly to separated spherical, static dust profiles and complete bundles of parallel rays with circular transverse profiles. Use positive, compact, normalised profiles, the same at each appearance of a species, and non-overlapping enclosing balls or projected discs for each encounter. Within each body use the same mass density times a constant vertex. Define
$$
 U_a(m)=\left\langle\frac{\sinh(ms)}{ms}\right\rangle_a,\qquad
 U_\ell(m)=\langle I_0(ms)\rangle_\ell ,
$$
with $s$ the radius in three and two dimensions respectively. A radial average over one vertex of an exterior Yukawa kernel multiplies it by the corresponding $U$. Indeed, around the vertex the shell average of any solution to $(\nabla^2-m^2)f=0$ obeys $h''+(D-1)h'/s=m^2h$, with $h(0)=f(0)$, $h'(0)=0$ in dimension $D=3$ or $2$. The regular solutions are exactly these factors times $h(0)$. Apply this first in three dimensions for a static body, then integrate the complete ray and average in the transverse plane. Differentiation in the separation commutes with these averages. The two-ray problem is already two-dimensional. At zero mass take the limit on the gradient, dropping additive constants.

The three massive kernels therefore acquire factors $U_a^2,U_aU_\ell,U_\ell^2$. These absorb into the two couplings and leave the efficiency unchanged. Finite longitudinal pulse shapes are harmless for straight complete trajectories, because each longitudinal offset merely translates the time of closest approach. Emitters, absorbers, finite observation windows, pressure inside a bound body and beam divergence are outside this argument. [Rätzel, Wilkens and Menzel (33) and §6](https://arxiv.org/pdf/1511.01023) show why finite lifetimes require care.

**FALSE for arbitrary profiles at equal centroid distances.** Keep point matter. Give each beam two narrow lobes at transverse offsets $-a,+c$ on the line of centres with energy fractions $c/(a+c),a/(a+c)$, where $0<c<a$ and $a+c<R$. The centroid is zero. Both beams use the same orientation in the laboratory even when counter-propagating. Place the mixed beam at $+R$ relative to the mass. For each impulse divide by Einstein's impulse with the **same** profiles. Thus $L_X,L_Y$ are averages of $L(ms)$ with weights proportional to energy products divided by pair separation $s$, since all pairs pull in the same direction. The mixed separations are $R-a,R+c$. The two-beam separations are $R-a-c,R,R+a+c$.

The nearest pair dominates each average for large $m$. Hence for a positive constant $C_*$,
$$
 \frac{L_X^2}{F(mR)L_Y}
 \sim C_* (mR)^{-1/2} e^{m(a-c)}\longrightarrow\infty .
$$
The ratio starts at one, so equals $4/3$ at a finite positive mass. One massive tensor with couplings $g=\sqrt{3/[4F(mR)]}$ and $h=1/\sqrt{L_Y}$ then gives $N=X=Y=1$. This counterexample needs **no** vector. Small disjoint circular lobes of identical shape and a small spherical matter body work exactly as well, since their common vertex factors cancel in the ratio and can be absorbed in $g,h$. A mirror reversal of the mixed beam exchanges the nearest gap $R-a$ for $R-c$, providing a direct geometry check.

## Scope and open test

The arguments above use elementary exchange and interpolation. The [initial screen](PRIOR.md) was supplemented by searches for spin-dependent impulse, charged Yukawa forces, antimatter cancellation, massive spin projectors and velocity-dependent tests. We make no priority claim. No specialist has checked this note.

The most economical rival here needs a conserved charge. Its physical cost is that kinetic, binding and interaction energy need not carry that charge. A useful next test is to change the internal energy at fixed charge and calculate the exterior signal including the supports and energy transfer. A free-source calculation alone cannot establish a common coupling to that energy or the cubic coupling of the carrier itself.
