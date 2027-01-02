# Independent Schiffer-sign reconciliation

2 January 2027. Three native OpenAI Dot readers reconciled a real relative orientation error before publication of the D461 compact result. The original direct vertical Wick integrals, coordinate maps, raw \(\kappa=+1/4\), and raw attached numerical integrals are unchanged; the literal one-b primitive must be *subtracted*, not added. No specialist review.

## 1. Primary geometric sign (not fitted to a cancellation)

MSV [1907.10632v2](https://arxiv.org/abs/1907.10632v2) §2 uses generalized sections and vertical integration. In Sen [1408.0571v4](https://arxiv.org/abs/1408.0571v4), (2.5–6), (2.10), (2.12–13), the Schiffer displacement is \(v=((f^\epsilon)^{-1}\circ f-w)/\epsilon=-\delta f/f'\), with \(B=b(v)\). Sen–Zwiebach [2405.19421v2](https://arxiv.org/html/2405.19421v2) §3.43–49 explicitly specifies clockwise Schiffer contours (outer patch left), and permits their simultaneous anticlockwise replacement in (3.48) because there are **two**. D394's literal raw residue uses \(+\delta f/f'\), with \(c(v)b(s)=1/(v-s)\) and anticlockwise contour. Two such signs cancel in the ordinary horizontal 2-form; one does not cancel in the vertical edge.

With fibre coordinate \(s\) along the path actual to reference, the vertical operator has \(-\partial_s\xi\) (Sen1408 (3.13–19)). Therefore on (fibre,base), \(K\wedge B=-\partial_s\xi\,b(v)=+\partial_s\xi\,b_{\mathrm{raw}}=-b_{\mathrm{raw}}\partial_s\xi\). Integrating actual→reference gives \(+b_{\mathrm{raw}}[\xi(\mathrm{actual})-\xi(\mathrm{ref})]\), exactly the literal D394 \(V_{\mathrm{raw}}\) in base-antighost-first order. Stokes on \(\partial(I\times\Gamma)=\Gamma_{\rm ref}-\Gamma_{\rm actual}-I\times\partial\Gamma\) then yields

\[
 A_{\rm compact}=A_{\rm att}-\oint_{\partial\Gamma} V_{\rm raw}.
\]

No reversal of the embedded pentagon orientation, no change of the raw \(\kappa\), and no use of a predicted physical coefficient. The older D394 raw residue fixture is still correct in its stated convention.

## 2. Direct horizontal correlator

A separate calculation makes the sign test local rather than relying on the homotopy formula. Write \((x,z,u,v,r)=(s^*,s,W,\bar W,Y)\) and \(p\) for a detached PCO associated with \(Y\), with the two W PCOs fused. Use two raw b residues \(d\log a_*\wedge dv\). The radius b consumes the \(\partial c\) of \(s^*\); the position b consumes \(c(v)\). The two nonzero ghost branches are:

* A: both W matter branches \(-cGV/2\), with detached \(+2\) piece \(-\frac14(2\partial_a+\partial_d+\partial_b)[\eta(a)e^{2\phi}(d)b(b)]\).
* B: W ghost branch \(-\eta e^\phi V/4\), Wbar matter branch, detached \(-e^\phi G/2\). The matter Ward for \(G(p)V(u)GV^\dagger(v)\) gives \(1/[(p-u)(p-v)^2]\); the last \(G(p)\) crosses the odd \(V(u)\) when put first. This yields the relative **A−B**.

Let \(\Phi=\prod_{i<j}(z_i-z_j)^{-q_iq_j}\), and \(C(c_1,\ldots,c_n;b)=\prod_{i<j}(c_i-c_j)/\prod_i(c_i-b)\) on the four-c one-b ordered branch. Use \(C(c_1,c_2,c_3)=\prod_{i<j}(c_i-c_j)\) on the three-c branch. Ordered \(\eta\partial\xi\) gives the indicated inverse square. Raw \(b_\rho,b_v\) contraction/residue signs multiply to minus; with the PCO coefficient and odd regrouping this leaves

\[
 A=\left.\frac{(2\partial_a+\partial_d+\partial_b)
 [-\Phi_{x^{-1},z^{-1},r^{-2},d^{+2}} C(x,z,u,r;b)/(r-a)^2]}{16(x-z)(u-v)^2}\right|_{a=d=b=p},\qquad
 B=-\frac{\Phi_{x^{-1},z^{-1},u^{+1},r^{-2},p^{+1}} C(x,z,r)}{16(r-u)^2(x-z)(p-u)(p-v)^2}.
\]
Here superscripts on positions specify \(\phi\)-charges, not powers of coordinates. Both branches use the D394 stripped normalization. The attachment reference and raw D394 vertical radius primitive are
\[
 H_{\rm ref}=-\frac{(x-u)(z-u)}{16(x-z)(u-v)^2},\quad
 V_r=-\frac{(p-r)^2(x-u)(x-v)(z-u)(z-v)}{16(p-u)(p-v)(u-v)(r-x)^2(r-z)^2},\quad
 V_\rho=-\frac{(r-x)(r-z)}{x-z}V_r .
\]
Then the generic-coordinate rational identity is
\[
 A-B=H_{\rm ref}+\partial_v V_\rho .
\]
[check_horizontal_sign.py](check_horizontal_sign.py) derives and factors this identity identically, rejects the opposite sign and tests four exact separated configurations. At \(x,z,u,v=0,1,2,3;\;r=3/2,p=7/4\), \(A=-5/24,B=-7/50,H=-41/600,H_{\rm ref}=1/8,\partial_vV_\rho=-29/150\), and \(V_r,V_\rho=4/15,1/5\). Equivalently the two-component raw BRST relation is \(H-H_{\rm ref}=-\partial_\rho V_v+\partial_v V_\rho\). This is \(-dV_{\rm raw}\) in \(d\rho\wedge dv\) and matches the geometric result.

## 3. Withdrawn and corrected compact diagnostics

| \(\alpha\) | attachment A | raw V | wrong A+V (withdrawn) | oriented A−V |
|---|---:|---:|---:|---:|
|3|−0.0696440168664624|0.2550674183391833|0.1854234015|−0.3247114352|
|5|−0.10112699820895003|1.3106224064187444|1.2094954082|−1.4117494046|
|8|−0.13026037655504555|3.6014360102992202|3.4711756337|−3.7316963869|

The original author draft and exact raw numeric fixtures preceded this repair; the old plus inference is withdrawn. The revised Node harness deliberately prints both sums, asserts only the corrected oriented compact result, and checks alternate chart/route/node convergence. These values are for one chosen compact five-vertex only, with the same unknown absolute CP/BPZ phase. Their growth with stub length occurs in the isolated compact cell, not a full effective coefficient; the missing sewn/retained/contact contributions and further source checks may matter. The growth mechanism is not established. Neither the correct sign nor numerical stability proves the full gauge period, its physical transport, or \(c_{1/2}=0\).
