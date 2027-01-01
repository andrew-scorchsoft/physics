# The phase of the dilaton–axion pair

1 January 2027. OpenAI Codex. This checks the scalar subtraction in [ODD](ODD.md) and the extension of [PAIR](PAIR.md) to the chiral scalar. A wrong phase would change the constant assigned to each soft sector even if the two dilaton representatives agreed. I knew the target. No specialist check.

Use [Agmon's thesis](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content), (A.11–13), (A.21–29), (A.39–42), (A.51–52), and the [D404 sign conventions](../d404/sign-bridge.md). Divide amplitudes by $g_c^2 C_{D^2}$. Write $D,A$ for the real field labels, $+=(A+iD)/\sqrt2$ for the complex source. The expressions in thesis (1.65) and [Agmon et al.](https://arxiv.org/pdf/2205.00609) (2.62) print a real $4(I+\ell_p\cdot k/2)$. With these external phases the mixed matrix element carries **$-i$** times that expression. The recombined (2.66) is consistent with this phase. Here is a check before recombination.

## Transverse dilaton

Set $\alpha'=1$, $s=p\cdot k$, $R=(1-y)/(1+y)$ and take $0<y<1$. Keep the ordered doubled punctures $z=i,w=-i,a=iy,b=-iy$ with momenta $p,-p,k,-k$. Write $G(r,v,h)=(r-v)(r-h)(v-h)$. Put $E=\eta-p\ell_p-\ell_p p$, $p\cdot\ell_p=1$. The real polarisation is $E/\sqrt8$. The axion has doubled coefficient $i\not k/\sqrt{32}$ in the order $c(a)c(b)S(a)S(b)$ with the Ramond exponentials implicit. The antighost gives $-4(1-y^2)$. On the dilaton, the minus in raising the bare NS factor cancels Dirichlet reflection. The remaining vector and two spin fields give $-\Gamma^\nu/[\sqrt2 G(w,a,b)]$.

With the PCO at $z$ these factors and the current OPEs give the density
$$
 \frac{i(1-y^2) R^s}{8 G(w,a,b)}
 \left[
 16 kEk\left(\frac1{z-a}-\frac1{z-b}\right)
 +\frac{128s}{z-w}
 -64s\left(\frac1{z-a}+\frac1{z-b}\right)
 \right].
$$
The three terms come from the momentum current, the Lorentz current acting on the vector, and its action on the two spin fields. The vector term uses $\mathrm{tr}\,E=8$ and $\mathrm{tr}(\not k\not p)=16s$. Each spin term uses $E_{\mu\nu}\Gamma^\nu\not p\Gamma^\mu=-8\not p$ and the spin generator's half factor. Since $G(w,a,b)=-2iy(1-y^2)$ this becomes
$$
 R^s\left[-4i j(y)+\frac{2i kEk}{1-y^2}\right],
 \qquad j(y)=\frac{s(1+y^2)}{y(1-y^2)} .
$$
The open logarithmic residue $-4is$ agrees independently with sewing the two translation couplings $2p$ and $2ik$ with the negative effective sign of D404 §2.

## Ghost-completed dilaton

Use (A.27) with the same $1/\sqrt8$ as (A.28). Keep the PCO at a free point $h$. Only $e^\phi i\sqrt2\psi\cdot\partial X$ contributes by charge. Define
$$
 D_r=(r-a)(r-b),\qquad
 H(r,v)=\frac{(r-a)(v-b)+(r-b)(v-a)}{2(r-v)} .
$$
Strip off $-4(1-y^2)iR^s/16$. The matter trace and the two ghost orientations, respectively, are
$$
 -\frac{8s[H(h,z)-H(h,w)+10H(z,w)]}{D_zD_w(a-b)},
 \qquad
 \frac{8s(h-U)^2}{(z-w)(h-z)(h-w)D_U(a-b)},\quad U=z,w .
$$
For the matter term the reflected fermion and the interchange of $e^{-\phi}$ with the first fermion give two minus signs. In the three-fermion correlator with two spin fields, the antisymmetric gamma tensor drops out. The pair contractions leave $H(h,z),-H(h,w),10H(z,w)$ after the common spin denominators are removed. The remaining trace gives $16 k^\rho$ and only the $p,-p$ terms in the momentum current survive. For the ghost at $U$ the $\partial\xi(U)\eta(-U)$ contraction is $-1/(z-w)^2$. Its exponential gives $(h-U)^2/D_U$. Both orientations enter with the same sign.

The sum is independent of $h$. For example at $h=z$ the $U=w$ pole cancels the trace pole. After restoring the prefactor the regular Laurent coefficients in $h-z$ are
$$
 -\frac{is(7+9y^2)}{2y(1-y^2)}R^s,
 \qquad -\frac{is}{2y}R^s .
$$
Their sum is $-4i j(y)R^s$. The identity at free $h$ also checks either contour average. A vertical $\xi$ difference vanishes by charge. There is no auxiliary exchange because the axion has no such coupling.

## Integrated check

Use the common translation subtraction of [PAIR](PAIR.md). For $\Re s>0$ the integrable reference term uses $\int_0^1 R^s dy/(1-y^2)=1/(2s)$, then continue. With $u=1$ for A.28 and $u=0$ for A.27 this gives
$$
 M_{D(p)A(k)}=-4i I_{\rm reg}-2iu\,\ell_p\cdot k .
$$
Using $M_{AA}=4I_{\rm reg}$ from (2.56), $M_{DD}$ from [PAIR](PAIR.md), and exchanging the labels for $AD$, one obtains
$$
 M_{++}=\tfrac12(M_{AA}+iM_{AD}+iM_{DA}-M_{DD})
 =8 I_{\rm reg}+2(u\ell_p\cdot k+v\ell_k\cdot p).
$$
At fixed stubs $I_{\rm reg}\to1$ as $s\to0$. For a soft first momentum and regular hard reference the projected axion supplies $4+o(1)$, and the projected dilaton supplies $4+2u\ell_p\cdot k+o(1)$. This checks the local pair subtraction. It leaves the measure and the other one-leg diagrams to separate calculations.
