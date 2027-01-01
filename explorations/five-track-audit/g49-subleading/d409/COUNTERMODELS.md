# Hostile tests of global cutoff and chart shortcuts

These are mathematical examples, not extra physical string vertices. They expose exactly which assumption would need to be proved in the source-fixed global calculation.

## 1. Weak convergence does not justify simultaneous cutoff removal

Take $C_R(P)=e^{iRP}$ in one dimension and a compact smooth momentum packet $h$. It tends weakly to zero, but
$$\int_{-aR}^{aR}dx\int dP\,h(P)C_R(P)e^{iPx}=\int_{(1-a)R}^{(1+a)R}\widehat h(y)dy.$$
For $a>1$ the limit is $2\pi h(0)$; for $a<1$ it is zero. Other dimensions may be multiplied by ordinary packets. With $h=e^{-P^2/2}$ this integral normalised by $2\pi$ is a Gaussian probability. At $R=16$ the values for $a=1/2,1,2$ are approximately $6.22\times10^{-16},1/2,1$. Independently tested in check_packet.py.

Even a smooth profile which stays equal to one at $P=0$ does not suffice. With $C_T=e^{-T|P|^2}$, Gaussian packet $h=e^{-|P|^2/2}$ and position cutoff $e^{-|X|^2/(2R^2)}$ in ten dimensions, the normalised response is
$$\left(\frac{R^2}{R^2+2T+1}\right)^5.$$
Taking $R$ first gives one, $T$ first zero, and $T=R^2/2$ gives $1/32$. Compact smooth packets equal to one near zero have the same limits by Gaussian concentration. $H^6$ grows as $T^{1/2}$; the sufficient uniform bound catches it. Neither example represents a physical projected open strip.

## 2. Escaping support invisible in every fixed position chart

Choose smooth compact $\chi=1$ near zero, $g_n(X)=\chi(X/n)$, $a_n=n^3$ and $K_n\ge4n^4$. Then
$$f_n(X)=\sum_{j=0}^{K_n} \frac{a_n^j}{j!}\partial_X^j g_n(X-a_n).$$
Every fixed compact region sees zero eventually; nevertheless the positive Fourier transform is
$$e^{ipa_n}\big[\sum_{j=0}^{K_n}(-ipa_n)^j/j!\big]\widehat g_n(p).$$
For $|p|\le n$ the real-axis Taylor remainder is at most $(e n^4/(K_n+1))^{K_n+1}$, so the transform converges on compact momentum tests to $2\pi\delta(p)$. One may form a *single* non-tempered smooth function from disjoint shells: let $H_{n-1}=\sum_{j<n}f_j$, replace $g_n$ in the shell formula by $g_n-H_{n-1}$ of compact support $[-R_n,R_n]$, take $a_n>10R_n$ and choose $K_n$ large enough that the Taylor error times the $L^1$ norm is below $2^{-n}$ on $[-n,n]$. With $a_n$ also exceeding all preceding shell positions, the shells are disjoint; a radial exhaustion covering the first $n$ shells has transform within $2^{-n}$ of $\widehat g_n$ on that interval. The locally finite sum vanishes near the reference chart but the distinguished exhaustion gives a nonzero delta coefficient. Arbitrary robust smooth exhaustions would fail. The construction needs extremely large derivatives and does not show that SFT produces such kernels.

For a fixed local combined kernel $F+P\cdot L$, boundedness against all translated compact position bumps and fixed compact momentum packets suffices to exclude this pathology. Uniform boundedness on the two compact test spaces gives finite derivative seminorms. Use eleven momentum packets with affinely independent means, modulate to a translated ball and invert their Fourier row matrix to obtain polynomial local distribution bounds; a lattice cover proves temperedness, as in D407 ORBIT. This reduces a broad global question to a robust compact-test bound rather than one preferred exhaustion.

## 3. Source-dependent coordinate and measure controls

An affine rechart $Y=(1+\epsilon)X$ produces the first-order divergence $e^{iPX}(d+iP\cdot X)$ with $d=10$. Gaussian position cutoff and momentum packet with inverse transform $e^{-\sigma^2 X^2/2}$ give the apparent normalised coefficient $10/(1+\sigma^2R^2)$. With the packet fixed it vanishes as $R\to\infty$; with $\sigma\to0$ first it gives ten; fixed $\sigma R=1$ gives five. The ordinary packet-first prescription is essential. A common fixed scalar mark $d_A$ multiplying the measure without its corresponding phase and Jacobian shifts D407's increment by $d_A(0)$; writing it as a divergence alone is not a genuine rechart.

D407 BOSON obtains a local translation matrix $f=1+g f_1$, with e.g. A.27 $f_{1}(X,0)=(-3L+\pi)I e^{ipX}$ through constant order in its units. A tempting extension takes $f_1$ independent of the raw translation variable $\varphi$. The horizontal derivatives $D_\nu=\partial_{X^\nu}-f^\mu{}_\nu\partial_{\varphi^\mu}$ then have first-order curvature $-g[(\partial_{X^\nu}-\partial_{\varphi^\nu})f_1{}^\mu{}_\rho-(\nu\leftrightarrow\rho)]$. For generic nonzero null $p$ the displayed local jet has nonzero $X$ curl, so naive $\partial_\varphi f_1=0$ and a flat literal position shift cannot both hold without other compensating transformations. An extension $f_1(X,\varphi)=F(X+\varphi)$ supplies the needed mixed derivative at this order. This is a local consistency diagnostic, not a contradiction in the physical SFT gauge transport or a proof of the appropriate extension. Other normal, gauge and closed-field components can compensate; see ORBIT-ATLAS for the BV generator and residual.