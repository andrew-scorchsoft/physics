# Interference and entanglement transfer

Independent derivation from Gravity 23 §2 and Appendix A. These are mathematical bounds under stated assumptions. I have made no priority assessment.

**Tests that could kill the argument.** Swapping the species never entangles product inputs. A qubit reference is essential. Loss to an environment could reduce the transfer, so test the bound on amplitude damping. Finally, summing separate qubit tests could overcount the entanglement available in one run. A stimulated bosonic example below shows that this last objection matters even when the glow per mode vanishes.

Write $\mathcal N(\rho)=(\|\rho^\Gamma\|_1-1)/2$ for negativity across output versus retained reference. Use arbitrary finite reference size for joint tests and take suprema as needed. The input and reference may initially be entangled. The quantity measures what can pass to species 1. It does not tell us the ability to entangle bare product inputs, a capacity in qubits or the number of independently usable Bell pairs.

## One cell, PROVED

Use $P,Q,R$ as in §2 and trace down to the packet span. Write $A=a_h$ or $a_g a_h$, $b=A^\dagger|0\rangle/\sqrt s$ with $s=1$ for a single, $s=1\pm|\langle g,h\rangle|^2$ for a boson or fermion pair respectively. Exclude $s=0$, where there is no response. In a dark cell $P=|0\rangle\langle0|$. Ordinary complete positivity gives $R=|v\rangle\langle0|$ and $Q\ge |v\rangle\langle v|$ by purifying the channel and projecting onto the vacuum environment vector. Put $x=r/\sqrt s$, $\eta=x^2$. Then $|\langle b,v\rangle|=x\le1$ and $Q_{00}\le1-\eta$.

Use the input $\sqrt{1-p}|\mathrm{vac},0\rangle+\sqrt p|\psi,1\rangle$. Compress its output partial transpose to $|b,0\rangle, |0,1\rangle$. The diagonals are zero and at most $p(1-\eta)$, with off-diagonal modulus $\sqrt{p(1-p)}x$. Its negative eigenvalue gives the lower bound
$$
z(p)=\frac{\sqrt{p^2(1-\eta)^2+4p(1-p)\eta}-p(1-\eta)}2.
$$
Balanced input gives $\eta/2$. Write $D(x)=1+2x-x^2$. The optimum is $p_*=x/D(x)$, $z_*=x^2/D(x)$. Use the increasing quadratic $f_p(z)=z^2+p(1-\eta)z-p(1-p)\eta$ for $z\ge0$. The identity $(1-\eta)z_*-\eta=-2xz_*$ gives
$$
f_p(z_*)=z_*^2-2pxz_*+p^2x^2=(z_*-px)^2.
$$
Thus $z(p)\le z_*$ for every $p$, with equality at the stated $p_*$, including $x=1$.

**Correction.** The earlier expression $x^2/(1+x)^2$ for the optimum was FALSE. I made an algebra error in the coefficient of $p$. Direct substitution and a uniform search over 100,001 points in $[0,1]$ give $p_*\simeq0.19868$, $z_*\simeq0.059603$ at $x=0.3$, and $p_*\simeq0.40816$, $z_*\simeq0.326531$ at $x=0.8$. I also corrected the slightly bright bound below. The joint tests do not use this optimisation.

The logical amplitude damping isometry $|0\rangle\mapsto|0,e\rangle$, $|\psi\rangle\mapsto x|b,e\rangle+\sqrt{1-x^2}|0,e'\rangle$ with orthogonal environment labels attains this curve. It suffices to optimise over diagonal input marginals. For any pure probe, coherently flag equal branches of that probe and its input phase flip. The input marginal is now diagonal and dephasing the retained flag gives the original negativity by phase covariance and block additivity. Dephasing cannot increase it. A diagonal marginal has a two-term Schmidt purification as above. Mixed probes obey convexity. This proves optimality on the logical domain, which can be extended by measuring the code versus its complement and resetting the latter.

## A slightly bright cell, PROVED

Let $\delta=1-P_{00}$ on the packet span. For a single $\delta\le n_h$. For independent $g,h$, $\delta\le(n_g+n_h)/(1-|\langle g,h\rangle|)$ by the smallest eigenvalue of their one-particle frame operator. For collinear packets use $\delta\le n_h$. In each case cap the bound at 1. Define
$$
e=\begin{cases}
\sqrt{\delta+n_h} & \text{single},\\
\sqrt{(\delta+n_h)(q+n_g)} & \text{boson pair},\\
\sqrt\delta & \text{fermion pair}.
\end{cases}
$$
Indeed with Stinespring vectors $u_0,u_1$ the discarded amplitude is $\langle (1-|0\rangle\langle0|)u_0,A u_1\rangle$. Move $a_h$ to the left as $a_h^\dagger$ (commute the pair up to sign), and use Cauchy–Schwarz. For a single use the same move with identity on the right. Thus $|R_{b0}|\ge y=(r-e)_+/\sqrt s$, and ordinary positivity gives $Q_{00}\le1-y^2$. With $a=(1-p)\delta$, $d'=p(1-y^2)$ the same compression gives
$$
\mathcal N\ge\tfrac12 [\sqrt{(a-d')^2+4p(1-p)y^2}-a-d']_+.
$$
In particular it is at least $y^2/(1+2y-y^2)-\delta$ by taking the dark optimiser at $y$ and perturbing one diagonal. This suffices for convergence at small glow at fixed heat. It need not be sharp.

## Counting boosted tests, PROVED

Let $M_\Gamma=V_d(\Gamma^2-1)^{d/2}$ and $C_h=(2\pi)^d\langle E^{-d}\rangle_h$, with Appendix A's orientation and preboost conventions. In a homogeneous run $\int dM\, n_{h_\Lambda}\le C_h N_T$. Hence the fraction of copies with $n_g+n_h>\epsilon$ is at most $(C_g+C_h)N_T/(M_\Gamma\epsilon)$, omitting $g$ for singles. Apply the preceding bound to every other copy. For $N_T=O(T)$ and $\Gamma=T/t_0$ in $d>1$, the fraction tends to zero even for a slowly vanishing $\epsilon$. This counts alternative tests. It does not add their negativities.

## A joint reference under exact darkness, PROVED

For a whole dark output or a dark set of tested modes, compress the Stinespring isometry onto the environment vector of its vacuum to obtain a contraction $K$. It maps the vacuum to vacuum and the orthogonal complement to excitations. Let $K'$ denote its excited block. Take a finite input subspace including the vacuum. For singular values $\sigma_i$ of the restriction of $K$ (including $\sigma_0=1$) feed the normalised probe proportional to $\sum_i\sigma_i|i,i\rangle$ in its right singular basis. Test the output partial transpose with the swap between the left singular vectors and the reference, extended by zero. This has norm one. Its partial transpose is the unnormalised maximally entangled projector on matched labels, so every other Kraus term contributes nonnegatively. The $K$ contribution is $\sum_i\sigma_i^2$. Therefore $2\sup\mathcal N\ge\sum_{i>0}\sigma_i^2$. The Schmidt number is at least $\sum_i\sigma_i^2$ since the partial transpose trace norm of a pure Schmidt-rank-$k$ state is at most $k$ by Cauchy–Schwarz, and the norm is convex.

Take spatial translation labels in a region of volume $V$ and boosts of weight $M_\Gamma$. Assume a measurable choice of allowed time shift at each boost. With $d\lambda=d^dx\,dM$, spatial Parseval and Appendix A give $\int |h_\lambda\rangle\langle h_\lambda|d\lambda\le C_h I$. Time phases common to the translated packet at fixed boost do not change this. For pairs $b_\lambda=\sqrt{2/s}\,\Pi_\pm(g_\lambda\otimes h_\lambda)$ with $\Pi_\pm$ the orthogonal symmetry projector. Bounding the $g$ projector by identity proves the same estimate for $b$ with $C_b=2C_h/s$, or use $C_b=C_h$ for singles. Define $H=\int|b_\lambda\rangle\langle b_\lambda|d\lambda/C_b\le I$. Then
$$
2\sup\mathcal N\ \ge\ \mathrm{Tr}(K'^\dagger H K')
\ \ge\ \frac{VM_\Gamma r^2}{s C_b}.
$$
The first inequality follows by increasing finite input projections, the second by testing $K'^\dagger b_\lambda$ against $\psi_\lambda$. This localised trace is well-defined even on an infinite homogeneous system whenever the tested channel is represented normally. It can itself be realised as the transmitted weight after a filter $\sqrt H$ on excited outputs preserving the vacuum coherently and resetting failures. No quantisation box or count of orthogonal boosts was assumed.

Dividing this localised lower bound by $VT$ gives growth of order $T^{d-1}$ for $\Gamma=T/t_0$. In one dimension this only gives a constant. It is a bound for a run, including switching. It is not a steady production law. In fact for the stronger persistent single-boson response of §2(b), ordinary CP gives $|\mathrm{tr}(a_h R)|^2\le1+n_h$ for each unit input by moving $a_h$ to the vacuum bra. Repeating the §2(b) Bessel argument gives $1+n_T(k)\ge\int dt\,|c_T(k;t,\Lambda)|^2/[2E_k(2\pi)^{d+1}w]$. Persistence at a fixed positive-measure band then forbids darkness even for entangling maps. No pair version follows here.

The same joint test gives a perturbation bound for pairs when the entire tested output has total glow $G<1$. Project the vacuum purification onto its output vacuum, normalise the remaining environment vector and define $K$ using that vector. For every tested packet $n_g,n_h\le G$, and discarding the nonvacuum component costs at most $e_G=\sqrt{2G(q+G)}$ for boson pairs, or $\sqrt G$ for fermion pairs by the earlier tail argument. Thus $|\langle b_\lambda|K\psi_\lambda\rangle|\ge (r-e_G)_+/\sqrt s$. Apply the singular-value test on excited inputs only, retaining all outputs of $K$. This gives $1+2\sup\mathcal N\ge VM_\Gamma(r-e_G)_+^2/(2C_h)$. A homogeneous nonzero density in infinite volume does not satisfy this total-glow hypothesis.

## Joint trade for single bosons, PROVED

For $D$ orthonormal output modes take the probe $D^{-1/2}\sum_i|\psi_i,i\rangle$, choosing phases to align the responses. The inputs need not be mutually orthogonal. Write $\rho$ for its output with reference, $G=\sum_i n_i$ for total vacuum glow, $N=\sum_i a_i^\dagger a_i$, $B=\sum_i a_i\otimes\langle i|$. With the vacuum purification and probe purification, weighted Cauchy–Schwarz gives
$$
D\bar r^2\le(1+G)\,\mathrm{Tr}\,\rho B^\dagger(1+N)^{-1}B
\le(1+G)(1+2\mathcal N(\rho)).
$$
Indeed on sector $n>0$ the witness after reference transpose is $(C^\dagger C-I)/n$, where $C=\sum_i a_i^\dagger\otimes\langle i|$ and $CC^\dagger=N$ on sector $n+1$. Its spectrum is contained in $\{-1/n,1\}$ and it vanishes on vacuum. This proof also works with unnormalised component vectors whose squared norms sum to one, replacing $D\bar r^2$ by the squared modulus of the summed amplitudes.

Apply the passive one-particle contraction $f\mapsto\langle h_\lambda,f\rangle/\sqrt{C_h}$ into $L^2(d\lambda)$, realised by isometric completion and discarding the extra modes. For the continuous version assume the channel admits these finite-mode restrictions and the smeared fields are measurable. Its total glow is $G=\int n_{h_\lambda}d\lambda/C_h\le V N_T$. Use the conjugate label space for the reference and the normalised probe field $\psi_\lambda/\sqrt{VM_\Gamma}$ with aligned phases. The map from inputs to response functions $\lambda\mapsto\mathrm{tr}(a_{h_\lambda}R)/\sqrt{C_h}$ is Hilbert–Schmidt, since each row has squared norm at most $(1+n_{h_\lambda})/C_h$. The normalised probe field is also Hilbert–Schmidt as a map from labels to inputs. Hence the trace pairing converges under finite label projections. Taking those projections in a real orthonormal label basis and retaining the corresponding output modes proves
$$
(1+V N_T)(1+2\sup\mathcal N)\ \ge\ VM_\Gamma r^2/C_h.
$$
This gives an extensive bound at bounded **total** glow. At fixed positive glow density it gives a different scaling.

## Why the distinction matters, PROVED

Let $P=I_m/d_m$ on the symmetric $m$-particle sector of $D$ modes, $d_m=\binom{D+m-1}m$, $\epsilon=m/D$. Purify it as $u_0$ and map orthogonal excited inputs to $a_i^\dagger u_0/\sqrt{1+\epsilon}$. These vectors and $u_0$ are orthonormal by unitary invariance. Every mode has response $\sqrt{1+\epsilon}$ to the corresponding input and vacuum glow $\epsilon$. Yet the maximum joint negativity is at most
$$
(1-p_0)\frac{d_{m+1}}{d_m(1+\epsilon)}
+\sqrt{p_0(1-p_0)\,d_{m+1}/d_m}
$$
for a probe of vacuum probability $p_0$. To see this, write a pure probe with reference vectors $v_0,v_i$ in the input basis. The excited Choi block after transpose is $(C^\dagger C-I)/[d_m(1+\epsilon)]$ on the $m+1$ output sector. Filtering the reference labels to $\bar v_i$ bounds its negative trace by the first term. The off-diagonal block $\sum_i a_i^\dagger\otimes|\bar v_0\rangle\langle\bar v_i|/[d_m\sqrt{1+\epsilon}]$ has rank at most $d_{m+1}$ and squared Hilbert–Schmidt norm $p_0(1-p_0)/d_m$, giving the second term. The vacuum diagonal is positive. Convexity covers mixtures. Since $d_{m+1}/d_m=(D+m)/(m+1)$, the bound is $o(D)$ if $m\to\infty$ but $m/D\to0$. This finite mode example rules out summing cell tests at small per-mode glow without further assumptions. It does not construct a relativistic law.

## Leaves open

Can a joint trade with only first moments and bounded excess heat be obtained for overlapping boson pairs at nonzero glow? Does an additional spacetime persistence assumption on pairs force a stronger rate bound? A large negativity bound alone does not establish a positive quantum communication rate.
