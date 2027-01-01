# A charged measurement without a soft scalar

1 January 2027. Andrew Ward pointed to the Dot Fourier test of Liu, Minasian, Savelli and Schachner (LMSS). This independent transform checks the physical dictionary and extends the test to two finite differences. Both the modular prediction and the scalar result are known.

## What is measured

Use [LMSS](https://arxiv.org/pdf/2205.11530) (2.1–8), (3.16–25), (4.7–11), (A.1), (C.18–25). In Einstein variables $G_3=(F_3-\tau H_3)/\sqrt y$ with $y=\Im\tau$. The charge-two scalar vielbein and the square of this three-form both acquire $(c\bar\tau+d)/(c\tau+d)$. Both require weight +1 in the coefficient. Conjugation reverses weight and Fourier charge together. At fixed positive charge the two coefficients are different. The neutral $|G_3|^2 R^3$ is ineligible.

In [Agmon et al.](https://arxiv.org/pdf/2205.00609) (2.5–10), (3.1), degree zero is $\delta\tau$, two is the complex two-form and four contains the graviton. Their state charge $-1+r/4$ at degree $r$ corresponds to $-Q_{\rm IIB}/2$. Both $(0,4,4,4,4)$ and $(2,2,4,4,4)$ have degree sixteen. For generic momenta the sixteen independent multiplication supercharges already divide every such amplitude. The remaining function is bosonic. Its conjugate has complementary degrees. The integral in LMSS (3.16) saturates exactly $2+2+4+4+4$ spinors. The nonzero projection is matched to string kinematics in (3.17–18).

The sixteen charges use the whole eight-derivative momentum degree. Supergravity conserves the scalar-frame charge and the only possible lower eight-derivative vertex at five points is neutral. Thus there is no massless residue in this charged amplitude. This statement concerns the full on-shell component including local terms from cancelled poles. At fixed vacuum use the canonical one-particle supercharges normalised by the momentum anticommutator. The resulting change of component is purely kinematic. Constant factors, phases and the couplings in each leading amplitude drop out of its leading-normalised ratio. A rephasing of the supercharges must transform the external states as well. The two-derivative kinetic terms receive no instanton corrections in this vacuum.

**Physical input.** Use the protected IIB limit of the torus superparticle amplitude (3.21–25) with the four-graviton term as in (4.9–11). The common volume cancels. The charged loop has no zero-winding term. The uncharged zero-winding subtraction cannot change a nonzero Fourier mode. This uses the protected M-theory/IIB identification and completeness of the cited amplitude. Neither (3.19–20) nor the scalar recursion (4.4) is needed. See the light-cone qualification in footnote 14. Five points has the extra kinematic check in §3.2. The higher-point extension uses their proposed protected sector.

## Direct nonzero mode

Use the invariant combination (3.25), (4.11) and weights (A.1). A holomorphic numerator $(m+n\tau)^{2w}$ over $|m+n\tau|^{3+2w}$ gives $f_{-w}$. Care is needed with the complex index and winding order in (C.20–24). In the orthonormal frame $P^z=(l_1-\tau l_2)/\sqrt{v_0 y}$ the lowered component $P_z$ is proportional to its conjugate. The dual components are proportional to $(ym,n+xm)$ with $x=\Re\tau$. Thus $ym+i(n+xm)=i(n+\bar\tau m)$ gives the antiholomorphic winding numerator upon Fourier transforming the lowered Gaussian moment. The two complex choices interchange the weights. The charge rule (2.7) fixes which answer multiplies which tensor independently of the large-$y$ test.

Extract $e^{2\pi i kx}$ for $k>0$, put $z=2\pi ky$, fold the signed divisors to $n>0$, translate by $m$ and rescale the integration variable by $ny$. The periodisation has period $1/n$, hence requires $n\mid k$, and the density carries $n^{-2}$. This gives

$$
[f_w]_k=2y^{-1/2}\sigma_{-2}(k) I_w(z),\qquad
I_w=\int_{\mathbb R}\frac{e^{-izt}}{(1+t^2)^{3/2}}\left(\frac{t-i}{t+i}\right)^w dt .
$$

The Gaussian transform of $(1+t^2)^{-3/2-j}$ is $J_j=2\sqrt\pi(z/2)^{j+1}K_{j+1}(z)/\Gamma(3/2+j)$. Multiplication by $t$ becomes $i\partial_z$. Consequently $I_0=2zK_1$ and $I_{\pm1}=I_0-2(J_1\mp J_1')$. With $C_w=(3/2)_w$ for $w\ge0$,

$$
B_\pm=\frac{(3/2)I_{\pm1}}{-2zI_0}
=\frac{1}{4z}+\frac12\left(\frac{K_0}{K_1}\pm1\right),\qquad B_+-B_-=1 .
$$

The ratio $K_0/K_1=1-1/(2z)+3/(8z^2)+O(z^{-3})$ cancels the explicit $1/(4z)$ in both channels. Thus $B_+=1+3/(16z^2)+O(z^{-3})$ and $B_-=3/(16z^2)+O(z^{-3})$. The suppressed conjugate uses the same denominator.

## Conversion and extra tests

The leading scalar ratio is $4\pi i\kappa y$ by (2.47), (3.5) of Agmon et al. at charge one. Their (3.5–7) give the relative constant $16C_1^{(N)}/(\pi y)=32C_1^{(N)}/z$ at lowest momentum degree. The normalised five-to-four comparison fixes

$$
32(C_1^{(5)}-C_1^{(4)})=0,\qquad 4a_0+a_1=0 .
$$

With the separately evaluated pair (6.9–13), $a_0=-1/32$, this fixes **the physical $a_1=1/8$** in thesis (1.11). An uncompensated shift $\delta S$ of the summed [D404](../d404/LEDGER.md) mark at fixed pair subtraction changes the $1/z$ coefficient by $\delta S/(4\pi)$. The non-scalar measurement detects even a common shift. It cannot see compensating microscopic contributions.

Expand $I_w=(-1)^w(\partial_z-1)^{2w}J_w$. The first inverse-power coefficients of $C_w I_w/[(-2z)^w I_0]$ for $w=0,1,2,3,4$ are $0,0,-1,-3,-6$. Thus $G_3^4 R^2$ would fix the second difference $32a_0=-1$ independently of the disc. With $I_0$ itself, $C_1^{(4,5,6)}=(3,3,-5)/256$ interpolate to $(a_0,a_1,a_2)=(-1/32,1/8,-77/256)$. This tests the known polynomial without computing any empty surfaces. The ratios are independent of positive $k$ at fixed $z$. The topology polynomial is used only at $k=1$.

[check_lattice.py](check_lattice.py) checks the exact expansions and independently integrates the oscillatory Fourier kernel at finite $z$ for both signs and $w=2$. The microscopic measure remains a separate question. This bulk multiplet contains no D3 photon.
