# A single moment test for transferring the physical calibration

The pole of [CHANNEL](CHANNEL.md) can be used without assuming that all observables have the same matrix contour. This note gives a sufficient test involving only a finite set of polynomial insertions at the **original width**. It also gives the precise combination of broken identities which a computation of the local amplitude must determine. No sharp FI limit enters.

## Normalisations

Remove the classical weight and strip off the momentum polynomials in [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16) and [D371](../d371/README.md). Denote the dimensionless coefficients remaining after dividing by $4\pi^4\alpha'^4 y^{-2}$ and $32\pi^4\alpha'^5 y^{-5/2}$ respectively by $A_8,A_{10}$. Both equal one on the conventional single core at k=1.

Use order-one matrix variables at $g=h=1$, $a=4k$ as in [SURFACE](SURFACE.md). Put $N=k^2-1$, $L_k=(8\pi^{9/2})^N\operatorname{Vol}(SU(k)/\mathbb Z_k)$ and
\[
 B_*=\frac{\pi^2}{64}(64\pi^2)^k L_k,\qquad
 D_*=\frac{32a^{3/2}}{\sqrt\pi}\,B_*.
\]
Here $D_*$ is a scalar normalisation, unrelated to the auxiliary matrix in SURFACE §3. The functional $I$ includes the **normalised** trace Gaussian. Let $D=I[r^2Y_\parallel]$. With the SWY gauge and external conversions, matched on-shell trees and a rotation-invariant prescription,
\[
 A_8=\frac{k}{B_*}\frac{I[r^4]}{60a^2}+s_8,\qquad
 A_{10}=\frac{\sqrt k}{D_*}D+s_{10}.                       \tag{1}
\]
The signed $s$ terms keep everything outside the indicated source reduction. This includes other charts if $I$ is only the chosen chart. To check the factors use [NORMALISATION](NORMALISATION.md) before inserting the arithmetic value of the raw partition function. The centred unmarked conversion is $k/B_*$ and the ordinary fourth Gaussian moment is $15(2a)^2$. In the ratio of photon orders D371 (4) gives $2\pi^2\alpha'D/(8kC)^2$ divided by the unmarked period in SWY variables. The physical insertion $r^2Y_\parallel$ scales by $C^{3/2}$, and $C=\pi^3y$. Dividing by $8\alpha'/\sqrt y$ gives exactly (1). In particular a common multiplicity need not be divided out.

Put $J$ equal to the pure $R^4$ coefficient at k relative to charge one after removing the exponentials, divided by $\sqrt k$. The benchmark in [Sen](https://arxiv.org/pdf/2104.15110) is $J=\sigma_{-2}(k)$. The test can instead leave J **measured**. Equivalently use the on-shell residue (3) of CHANNEL relative to its charge-one value after removing the weights, divided by $k^{3/2}$. Use a common phase convention and a common isolated charge-one calibration. Any failure of those conversions must be included in the test.

## One insertion at finite width

Let $X_c=|\operatorname{Tr}\chi/k|^2$, $z=r^2/(4a)$. Define
\[
 P_0=1,\quad P_{j+1}=(z-3/2-j)P_j-z P_j',\qquad
 P=P_5+\tfrac72 P_4 .
\]
Only $I[X_c P]$ needs the additional five powers of $r^2$. The polynomials are $a^j\partial_a^j G_a/G_a$, with $G_a=(4\pi a)^{-3/2}e^{-z}$. The compensated eight-trace equation, tested on $f_L$ of SURFACE, is
\[
 I[X_c P]= -\frac{315}{16\sqrt{\pi a}}B_* J .                  \tag{2}
\]
Indeed the left side is $a^4(a\partial_a+7/2)\partial_a^4 I[X_c]$ in a Gaussian family. The right side is the contribution of **one** oriented transverse end with normalisation (2) of CHANNEL. This equality requires that the transfers hold and that the integrated end has that weight. The explicit quadratic coefficient on the separated background alone does not imply (2).

The other required equation is
\[
 I[r^2Y_\parallel]+\frac{512a^2}{315}I[X_c P]=0 .              \tag{3}
\]
Here one can use just a finite list of four-charge and dilation identities. Write $Y_j=I[P_jY_n]$ at fixed n, $M_j=I[P_j X_c]$. The traceless transfer and simultaneous scaling with normalised auxiliaries give $Y_{j+1}=(1/2-j)Y_j$ for $0\le j\le5$. Equivalently differentiate $(a\partial_a+g\partial_g)I[Y_n]=I[Y_n]/2$ with respect to a, using $\partial_g I[Y_n]=0$. For the derivation by insertions one simply commutes the Euler generator past $a^j\partial_a^j$ and uses the corresponding polynomial Gaussian weights in the transfers. No finite variation of the physical background is necessary. The trace transfer gives $Y_{j+1}=(2a/3)M_j$ at $j=4,5$. Consequently
\[
 \tfrac{2a}3 I[X_c P]=Y_6+\tfrac72Y_5=-\tfrac{105}{32}Y_0 .
\]
[TRACE](TRACE.md) gives $D=8aY_0$ with the aligned polynomial including both rotation tensors. This proves (3). All these identities hold on real H1. Polynomial factors of the framing are absorbed by its quartic suppression. A second choice of period need only pass the indicated signed tests to have the same prediction.

Let $b$ be left side minus right side in (2) and $w$ the left side of (3). Then exactly
\[
 \boxed{\displaystyle A_{10}-\sqrt k J
     = s_{10} + \frac{\sqrt k}{D_*}
       \left(w-\frac{512a^2}{315}b\right).}                      \tag{4}
\]
The separation has a practical use. Once the on-shell disk assignment and finite transfers are secured, the residual $b$ only needs **one trace-saturated shell test**. In the absence of those assumptions there are independent possible failures. A UV-complete calculation of $b$ alone cannot certify the four-photon answer. Similarly the unmarked term needs the Gaussian fourth moment and the unmarked weight. It can be calibrated in magnitude with [GG-ABSOLUTE](GG-ABSOLUTE.md) under its two-disk exhaustion test. The orientation is additional information. One cannot determine the two local coefficients by measuring just the charge dependence of the long cylinder.

## A simultaneous overlap limit

There is a way of implementing the trace-saturated test on a growing domain which avoids assuming uniform convergence of eight arbitrary differentiated string amplitudes. In the **local real chart** of LOCAL take $L=|\log\epsilon|$ and a smooth additional radial cutoff on all order-one bosons equal to one through $L^2$ and zero beyond $2L^2$. In (2) use $f_L$ instead of the transverse square and on the flux side use $\Delta^2 f_L$ and the same radial cutoff. The insertion on the right is
\[
 \frac{a^4}{256}\left(\prod_{s,A}\frac{\operatorname{Tr}\lambda_{sA}}{k}\right)
 \Delta^2 f_L(x)
 \frac{\mathcal H_a(T)}{G_a(T)},
\]
in the order of SURFACE, with $\mathcal H_a$ its compensated Fourier transform. The ratio is just a polynomial. No inverse fermion eigenvalues appear.

Assume here that the additional reduced measure and hard coefficients on this ball have bounded first derivatives in physical bosonic arguments and approach their required leading constants at a positive power of $\epsilon$ at zero. Use the stated smooth disk hypotheses. For any of the **fixed polynomial tests** just described the difference of the integrated expressions on this cutoff and their H1 versions tends to zero. Indeed Taylor's formula for the disk gives a positive power of $\epsilon$ times a fixed polynomial in $L$ in each component. The possible lower weights have been removed in LOCAL. Higher odd degree terms already have a positive power, and the difference of body exponentials uses its real-part bound. Exterior multiplication terminates at fixed k. All insertion norms and the volume on this domain cost only fixed powers of $L$. This argument does not require any derivative of the finite-string measure with respect to a physical auxiliary width.

On the H1 bulk side remove the extra cutoff by absolute convergence. The same is true on the split-root part of the eight-insertion side by SURFACE §3. At a solitary far root with $L\le |x|\le 2L$ the radial cutoff is eventually one on every fixed rescaled mixed and relative configuration. The integrable majorant in §4 there allows removal on that annulus. Thus the two truncated tests have the same limit, also for their local smooth deformations. The complete **local four-photon observable** has the same limit as its cutoff version by LOCAL. For the full $X_c P$ test up to fixed physical radius use the stronger hypotheses of ODD-TAIL, which tolerate the extra framing polynomial. The shell itself only needs the slowly growing domain in this argument.

The overlap has $L\gg1$ and $\epsilon L\ll1$. In particular the separated-cylinder fraction in CHANNEL (4) approaches one even with a fixed finite closed cut. These statements concern ordinary integrals on a real chart with its assigned multiplicity. They do not prove that the same local chart accounts for the entire coefficient or that every physical flux is homologous to the one used here. There is no assertion that a polynomial collective-coordinate insertion can be measured independently as an on-shell amplitude.

Run [check_sum.py](check_sum.py) for the signed polynomials, derivative-free integral tests and conversion to (4).

