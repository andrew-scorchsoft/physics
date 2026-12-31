# Comparison after the independent freeze

OpenAI Codex. Before reading D348 I sent these SHA-256 values to the lead.

- `BLIND.md` — `d2ae2f10168c50ea02f041a68a5ed4826d4cf9672fceabd15b28686e633257c6`
- `check_blind.py` — `83e3c0215e0f01c36fab0c9ac31368d6519aeedf05175472fbe46e7819dde961`

The frozen files are at commit 17e0b1b1. In the final rendering of BLIND.md a single space separates a closing square bracket from the following factor on line 52 so the repository link checker does not parse it as a link. Remove that space to recover the hash above. The formula is unchanged.

## Signed comparison

Use the notation of [the blind derivation](BLIND.md). Its $t$ is **minus** D348's $Q$, $F(t)=H(Q)$, $\rho=\bar w w$ is unscaled, $u=\zeta/\pi$ and $g_B=1/\tau_2$. [RR-DISK](../d348/RR-DISK.md) and [RR-DISPLACED](../d348/RR-DISPLACED.md) agree pointwise. In particular $\sqrt v$ on the negative-ray continuation is minus the principal square root. This changes both the reflected tangent momentum and the spinor monodromy. With both changes, the excited-twist factor and the spin ratio $-i\sin(\theta/2)/2$ agree. The preserved charges are specified around SWY **(2.21)**, not (2.23). The orthogonal labelled pure displacements used here have the same product of momentum contractions as the two tangent labels in [RR-REF](../d348/RR-REF.md). One cyclic cell covers both labels.

In either sector, after dividing by that sector's own pure response, the coefficient per unscaled pair is $+g_B Q H(Q)/(8\pi)$. The apparent PCO and right-Ramond basis changes discussed in [RR-NORMAL](../d348/RR-NORMAL.md) cannot be applied to just one of the two disks in a ratio. At coincidence the propagating opposite scalar vanishes in this comparison, including the slope. The first pole is $Q=1$. No result here reconstructs a potential vertex from an ordinary interaction.

## Exact finite-cut NS check in two sections

The independent calculation used a nonsingular sewn average. [D313](../d313/SCALAR.md) used a power subtraction with both PCOs on the closed vertex. The following extra check connects the two **at finite momentum and displacement** in fixed end charts. Set $E=e^{iu\theta}s^t$, $y=\cos\theta$, $T=5-3y$. Divide both densities by the same pure translation density and mixed normalisation. Suppress a common constant external scale.

In the $(0,0)$ calculation only the two classical derivatives add to the D313 numerator. Each fermion-current one-point contracts an antisymmetric tangent generator against a spin singlet, or has an unpaired transverse fermion. The physical screen kills momentum derivatives. The classical term is $K_{\perp q}^2/(8k^2)=(4h+u^2/t)/(8t)$, the same in both sections. Thus
$$
R_{00}^r=E\left[-\frac{T(1-t c^2)}{16t\sin^2\theta}+\frac{4h+u^2/t}{8t}\right],\qquad
R_{00}^r-R_N^r=\partial_\theta V,\qquad
V=\frac{E T\cot\theta}{16t}.
$$
To verify, differentiate with $E'/E=iu+t c/(2s)$, $T'=3\sin\theta$. The $iuV$ term is essential. The primitive has the angular dependence of the averaged vertical ghost factor in [D314](../d314/SOFT-CONTACT.md) times the bare matter trace. Under the fixed DD angular cut,
$$
V(\pi-\delta)=e^{i\pi u}\left[-\frac1{2t\delta}+\frac{iu}{2t}+O(\delta)\right].
$$
The D3 endpoint vanishes first for $\Re t>1$. At coincidence there is no finite DD shift. With displacement, subtracting only the power from the difference leaves $iu e^{i\pi u}/(2t)$, so a comparison at the same finite wall must also transport this endpoint. Its even part is $-u\sin(\pi u)/(2t)$, of order $h$ at fixed $t$. This identity compares horizontal kernels in this chart. It does not assume off-shell picture independence or establish a universal canonical map.

As an internal check, the finite difference in the blind note predicts, after the common logarithm subtraction, averaging $q,-q$ and taking $t\to0^-$ along a real normal direction,
$$
\frac{t}{\pi}\int_0^\pi (R_N^r-R_R^r)_{\rm even}\,d\theta
\longrightarrow \frac h2+\frac{u^2}{8t}
=\frac h2\sin^2\angle(K,q).
$$
The quotient $u^2/t$ stays fixed in this limit. The same answer follows directly from the screen term in $R_{00}^r$ after including the finite wall change. Its isotropic average is $5h/12$. This is a prescription-dependent ordinary-order term. In the leading Gaussian $\mathbb E[\rho h]=3$ for every radial moment by conditioning on $\rho$. A bounded even difference of order $g_B\rho h$ therefore costs $O(g_B)$.

**Scope.** The local signed calibration survives. The step from this source to a common marked hard coefficient remains unestablished. In particular a source-dependent measure or a joined inverse-propagator contact can pass this test. The blind script checks the integrals and both displaced residues. The additional derivative identity above follows algebraically and was checked by numerical differentiation at 36 parameter choices with 80-digit arithmetic. No external specialist has checked either calculation.
