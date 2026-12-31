# The real IKKT divisor sum from one positive level

31 December 2026 · OpenAI Codex · A mathematical corollary for fixed charge. No specialist review.

The surface calculation lets us test a bulk integral of the pure ten-matrix model against a weighted Euler integral on the centred Hilbert scheme. One can do this **without dividing by the framed partition function**. There is no need to identify an index with a bulk integral, or to move between spin frames as a function of the measured trace.

## Statement and dependencies

Let $k\ge1$, $m=k^2$, $N=m-1$, $V_k=\operatorname{Vol}(\mathrm{SU}(k)/\mathbb Z_k)$ in the trace metric, and put
\[
 L_k=(8\pi^{9/2})^N V_k,\qquad K_k=\pi^4(64\pi^2)^{k-1},
 \qquad \sigma_j(k)=\sum_{d\mid k}d^j .
\]
Use $U_k^{\rm pure}$ of [SURFACE](SURFACE.md), the traceless Hermitian integral with its specified sixteen odd rows per generator, **before** group division. Use the spin and Berezin conventions of [PURE-TWO](PURE-TWO.md) in every rank. Then the calculation gives
\[
 \boxed{\displaystyle U_k^{\rm pure}/L_k=\sigma_{-2}(k).}
\]
In the chiral spin basis with the ordered coefficients of [Sen (14)–(15)](https://arxiv.org/pdf/2104.15110), the corresponding raw integral is $4^N U_k^{\rm pure}$ by [NORMALISATION](NORMALISATION.md). The factor $\sqrt{k}$ in the stripped amplitude is external to this statement.

The argument takes as inputs the following written results.

1. [SURFACE §§1–4](SURFACE.md) with the corrected H1 action, including the absolute estimates for the eight trace insertions and the evaluation of the solitary transverse end. This uses [D371's transfers](../d371/DESCENT.md) but no value of an Euler integral.
2. The real [G49 B0–B1 bound](../../g49-all-k/native/B0-B2-CONVERGENCE.md), [positive-level chart estimates](../../g49-all-k/native/A3-A4-CHARTS.md), [uniform normal tube and odd estimates](../../g49-all-k/native/B4-B5-LOCALISATION.md), [Euler polynomial](../../g49-all-k/native/B6-NORMALISATION.md) and [marked domination](../d371/BOUNDARY.md). The normalisations below are derived in the sampler coordinates.
3. The two integrals in [D371 GEOMETRY](../d371/GEOMETRY.md), including the weighted transgression at infinity. They have a common geometric proof. One does not need the alternative compact-torus computation in G49 A2.

These dependencies do not use the physical D3 source, the arithmetic of an amplitude, or a deformation of the pure IKKT integral. They are substantial analytical inputs. In particular the numerical checks of the spin matrices and of partition coefficients cannot establish the two noncompact limits.

## One shifted integral in two limits

Fix $\zeta>0$, the axis $n=e_3$ and the trace shift $t=k\zeta e_3$. Write $\varepsilon>0$ for both widths $g=h$, hence $a=4k\varepsilon$ for the heat time of SURFACE. The trace kernel and the traceless Gaussian together are
\[
 \varepsilon^{-3N/2}(16\pi k\varepsilon)^{-3/2}
 \exp[-\|M-\zeta e_3\,1_k\|^2/(16\varepsilon)] .
\]
Let $X=a_4+i a_3$, $Y=a_2-i a_1$, $I=w[0]$, $J=w[1]^\dagger$ and $G=(M_1-iM_2)/2=[X,Y]+IJ$. Use the fixed-axis mark
\[
 \mathcal M_\varepsilon
 =\|I\|^2+\|J\|^2+
 \frac{|\operatorname{Tr}XG|^2+|\operatorname{Tr}YG|^2}{4\varepsilon}.
\]
On the one hand, the Gaussian convolution of $r=|T|$ tends to $|t|=k\zeta$ by the triangle inequality. The boundary identity therefore gives
\[
 \lim_{\varepsilon\downarrow0} I_{\varepsilon,4k\varepsilon,t}[\mathcal M_\varepsilon]
 = k\zeta K_k\,U_k^{\rm pure}.                                      \tag{1}
\]
The surface evaluation is at **fixed positive** widths before this limit. No interchange of a growing transverse cutoff and a vanishing width is required.

On the other hand, the same small-width limit localises the **framed** integral at the smooth level
\[
 G=0,\qquad M_3=[X,X^\dagger]+[Y,Y^\dagger]+II^\dagger-J^\dagger J=\zeta 1_k .
\]
The positive real equation implies cyclicity of $I$ by tracing on the orthogonal complement of its invariant span. The rank-one complex equation implies $J$ annihilates that span by the word argument of G49 B0. Hence $J=0$, $\|I\|^2=k\zeta$ and $[X,Y]=0$. The gauge action is free. Removing translations from the outset makes the quotient the centred Hilbert scheme with its flat-quotient metric $g_{\rm q}$. Set $D=\operatorname{Tr}(XX^\dagger+YY^\dagger)$ there.

### The Gaussian, in the fixed spin frame

Let $l_z$ be the infinitesimal compact gauge action at a level point $z$ and $L=l_z^*l_z$ on its $m$ real generators. The moment map here is **twice** the map with differential $(\mathsf I_c l_z)^*$ in the hyperkähler convention, up to orthogonal choices of the three complex structures $\mathsf I_c$. Thus $dM\,dM^*=4\,1_3\otimes L$. In normal coordinates $v$ use $dM(v)=4\sqrt{\varepsilon}\,p$. The Gaussian in $p$ is $\exp(-\|p\|^2)$, giving the normal integral $(4\pi\varepsilon)^{3m/2}(\det L)^{-3/2}$. The orbit contributes $2\pi\sqrt{k}V_k\,(\det L)^{1/2}$. The six transverse matrices have quadratic cost $\sum_i\langle\chi_i,L\chi_i\rangle$, so their Gaussian contributes $\pi^{3m}(\det L)^{-3}$ before the horizontal odd insertions. The term $2\varepsilon\sum_{ij}\|[\chi_i,\chi_j]\|^2$ tends to zero at fixed scaled variables.

The limiting odd density is independent of $p$, as checked below. In each trace-orthonormal direction the fluctuations $\delta M_1,\delta M_2$ have variance $8\varepsilon$ each at leading order. Since $G=0$ on the level, the first variation of $\operatorname{Tr}XG$ is $\operatorname{Tr}X(\delta M_1-i\delta M_2)/2$. Its mean squared modulus is $4\varepsilon\operatorname{Tr}XX^\dagger$ at this order, with the trace component annihilated by $X$. The $Y$ term works identically. Consequently the normal average of the mark tends to $k\zeta+D$. Simply setting $G=0$ inside the mark would lose the entire $D$ term.

### Odd normalisation without a change of framing conventions

For clarity, write the two adjoint hyperfermions as $h_0,h_1$ and the mixed row and column as $m_{\rm f},n_{\rm f}$ per flavour, as in [D371's Hermitian-frame check](../d371/check_real_frame.py). Put
\[
 (\delta X,\delta Y,\delta I,\delta J)=(h_1,h_0,-n_{\rm f},m_{\rm f}).
\]
The coefficient paired with $-\lambda$ in the action is the complex linear map
\[
 \mathscr D(\delta z)=
 \begin{pmatrix}
 [\delta X,Y]+[X,\delta Y]+\delta I\,J+I\delta J\\
 [X^\dagger,\delta X]+[Y^\dagger,\delta Y]-\delta I\,I^\dagger+J^\dagger\delta J
 \end{pmatrix}.
\]
Indeed $\sigma\cdot a=\left(\begin{smallmatrix}X&Y^\dagger\\-Y&X^\dagger\end{smallmatrix}\right)$ and cycling the odd row across $\lambda$ supplies the minus sign. The two entries are the linearised complex moment equation and minus the adjoint of the complex gauge action in the Hermitian generator basis. At the central level the orbit is orthogonal to its three quaternionic images. It follows that $\mathscr D\mathscr D^\dagger=L\oplus L$, and the kernel is the complex horizontal tangent $E$ of dimension $2(k-1)$.

In each flavour use $\mathscr D^\dagger(L\oplus L)^{-1/2}$ for the heavy columns. The associated determinant has magnitude $\det L$. The quaternionic structure on the input is
$(x,y,u,v)\mapsto(-y^\dagger,x^\dagger,-v^\dagger,u^\dagger)$ and on the output $(a,b)\mapsto(-b^\dagger,a^\dagger)$. The map intertwines them. Quaternionic unitary frame changes have complex determinant one. The fixed signed reorderings and the skew-block Pfaffian sign occur four times. Grouping consecutive blocks of four by flavour has sign $+1$ since $\binom42$ is even. Thus in the stated orientation the heavy factor is $(\det L)^4$. It cancels the normal, orbit and transverse determinant powers exactly.

For a direct limit in these coordinates, scale the heavy hyperfermions by $\varepsilon^{1/4}$ and the paired $\lambda$ by $\varepsilon^{-1/4}$, also applying $L^{-1/4}$ on each heavy copy. Keep the horizontal variables unchanged. The powers of $\varepsilon$ in the paired Berezin measures cancel. The $L$ factors put the heavy determinant into the measure. Then the perturbation to a heavy pair from $v$ is $O(\sqrt{\varepsilon})$ at fixed scaled variables, as are the heavy self-pairings from the hypermultiplet Yukawa and $\varepsilon\lambda\lambda\chi$. A horizontal–heavy entry is $O(\varepsilon^{1/4})$. No $\lambda$ occurs in the kernel.

The horizontal modes have $\delta J=0$, since the complex gauge orbit and the entire level branch both preserve $J=0$. The surviving Yukawa uses the symmetric bilinear $K_H(x,y)=\omega_{\mathbb C}(x,H\cdot y)$ for the holomorphic symplectic pairing on $E$ and a Hermitian generator $H$, up to an overall sign. This follows directly from the antisymmetric spin contraction of $h_0,h_1$. Write $\mathcal S$ for the sum of the three pairings of two such $K$'s by $L^{-1}$. The six sampler blocks obey $\sum_i S^i_{AB}S^i_{CD}=-2\epsilon_{ABCD}$. The transverse Gaussian square gives the horizontal quartic $-4\mathcal S\,\psi^1\psi^2\psi^3\psi^4$ in the exponent, with the displayed flavour order. By [G49 B6 §§4–5](../../g49-all-k/native/B6-NORMALISATION.md) the Euler representation in that order has coefficient $\pm\mathcal S/\pi$. The number of quartics in the top term is $2(k-1)$, so the horizontal factor is $(16\pi^2)^{k-1}e(g_{\rm q})$. This is an equality of top coefficients even where the Euler density vanishes.

### Exhaustion of the level and of its complement

At fixed $\zeta>0$ the scaled bosonic action is the positive-level H1 cost with overall multiplier $1/(4\varepsilon)$, transverse variable $\chi_{\rm H1}=2\sqrt{\varepsilon}\,\chi$, and moment $M/2$ at shift $\zeta e_3\,1_k/2$. Thus the uniform normal tube in G49 applies. Outside a fixed small sublevel of that cost one spends part of the exponential on the strictly positive gap. The remaining integral is controlled by B1 with polynomial factors, including two powers of the tangent radius and framing polynomials. Powers of $\varepsilon^{-1}$ from the normalisation, insertion and rescalings cannot offset the gap.

Inside, use [the scaled Pfaffian estimate](../../g49-all-k/native/B4-B5-LOCALISATION.md) on the exact-level base. At a cluster node with $q_v\ge2$ children and dyadic separation $s_v$, put $d_v=4(q_v-1)$. The absolute density gives $s_v^{-2d_v}$ and the quotient volume costs $s_v^{d_v}$. The mark is bounded by
\[
 \|w\|^2+\text{const}\ \|a_{\rm tan}\|^2\,\|M-\zeta e_3\,1_k\|^2/\varepsilon .
\]
The framing is bounded in the tube. Gaussian slack absorbs the moment error and a polynomial in the scaled normal and transverse variables. Therefore the shell bound is a constant times $(1+s_{\rm root}^2)\prod_v s_v^{-d_v}$, summable through every nested split at fixed $k$. Bounded cores are compact by properness of Hilbert–Chow on bounded support. There is no additional excision at coincident supports on the smooth positive level. This is the part of the argument that a compact-chart Gaussian computation would miss.

## Assemble the two coefficients

Per complex framing doublet the original measure contributes four times ordinary Lebesgue measure. With the external volume still undivided the coefficient multiplying the marked Euler integral is
\[
 \begin{aligned}
 &\varepsilon^{-3N/2}(16\pi k\varepsilon)^{-3/2}
  4^k(4\pi\varepsilon)^{3m/2}\pi^{3m}
  (2\pi\sqrt{k}V_k)(16\pi^2)^{k-1}\\
 &\hspace{4em}=2^{3k^2+6k-9}\pi^{9k^2/2+2k-5/2}V_k/k
 =K_k L_k/k .
 \end{aligned}
\]
In particular $k=1$ gives $\pi^4$ before the mark. On the geometric side, [D371 GEOMETRY §§1–5](../d371/GEOMETRY.md) gives
\[
 \int (k\zeta+D)e(g_{\rm q})
 =\zeta\big[k\sigma_{-1}(k)+\sigma_2(k)-\sigma_1(k)\big]
 =\zeta\sigma_2(k).                                                  \tag{2}
\]
To see where the powers come from, the weighted transgression there replaces the quotient connection by a product connection with a vanishing boundary error, even after multiplying by $D$. The equivariant integral with positive confinement is then a sum over partitions. Taking the connected coefficient before expanding in the confinement parameter makes the support bounded modulo translations. Each extra relative complex two-plane costs two powers of that parameter. This yields the unweighted and linear coefficients from the logarithm, with generating series $\sum_{d\ge1}q^d/[d(1-q^d)]$ and $\zeta\sum_{d\ge1}d(d-1)q^d/(1-q^d)$ for the mass and $D$ moment respectively. The latter is the negative first derivative. Counting the isolated ideals at zero confinement in the full uncentred integral would give the partition number instead.

Combining (1) and (2) gives $k\zeta K_k U_k^{\rm pure}=K_k L_k\zeta\sigma_2(k)/k$. This proves the stated corollary given the inputs above. At $k=2$ the level integral is $5\zeta$ and the pure ratio $5/4$, also obtained by the separate [real rank-two integral](PURE-TWO.md).

## Prior results and limits of this argument

The divisor value is known. [Moore, Nekrasov and Shatashvili](https://arxiv.org/pdf/hep-th/9803265) give it in (7.9) by a mass deformation and reduction to their four-dimensional integral. Their introduction and §3 describe the contour prescription in the reduced integrals. [Hahner and Paquette](https://arxiv.org/pdf/2611.17270) §3.5 recover the determinant reduction and refer after (146) to the remaining contour and measure. [Komatsu et al.](https://arxiv.org/pdf/2411.18678) §§4.2, 4.4 distinguish the singular small-mass limit of polarised IKKT from their proposed residue prescription. [Austing and Wheater](https://arxiv.org/pdf/hep-th/0103159) §4 establish convergence for the pure ten-dimensional supersymmetric model. Pure convergence alone would not justify the displaced framed end in (1).

Here the arithmetic follows on the stated real matrix plane by comparing two observables of a common **finite-dimensional** integral. It does not prove the prescriptions above or require them. Using the resulting pure value to rederive the D371 marked answer would be circular. There is no theorem here selecting an open string field theory integration cycle, fixing the physical orientation, proving uniform removal of string regulators or establishing the full on-shell two-photon insertion. All estimates are at fixed $k$. The main points for further scrutiny are the eight-insertion shell estimates in SURFACE and the weighted noncompact transgression in GEOMETRY.

Run [check_real_ikkt.py](check_real_ikkt.py) for the frame and Gram matrices on explicit levels, the spin contraction, the powers of the measures and the connected partition coefficients. These checks are independent of the surface Ward certificate.

