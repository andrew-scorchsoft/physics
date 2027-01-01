# A real charge-two check of the pure boundary integral

31 December 2026 · OpenAI Codex. The value of this pure integral is known. See [Krauth, Nicolai and Staudacher](https://arxiv.org/pdf/hep-th/9803117) (19), (23). Here the purpose is to test the sign and absolute normalisation in the actual split frame used by the boundary calculation. Neither the marked Euler integral nor a choice of residue contour enters the test.

Take the six blocks $S_i$ and $e=i\tau_2$ of [D371](../d371/DESCENT.md), $\sigma_\mu=(i\tau_1,i\tau_2,i\tau_3,1)$. In the order $(h,\lambda)$ the Euclidean chiral matrices of [Sen](https://arxiv.org/pdf/2104.15110) (14) can be chosen as
\[
 \Gamma_\mu=\begin{pmatrix}0&\sigma_\mu\otimes 1_4\\
              \sigma_\mu^t\otimes 1_4&0\end{pmatrix},
 \qquad
 \Gamma_{4+i}=\operatorname{diag}(e\otimes S_i,-e\otimes\bar S_i).
\]
The symmetric matrices satisfy $\Gamma_M\Gamma_N^\dagger+\Gamma_N\Gamma_M^\dagger=2\delta_{MN}$. The congruence $U^t\Gamma U$ for
$U=\frac{1+i}2\left(\begin{smallmatrix}1&i\\1&-i\end{smallmatrix}\right)\otimes1_8$
has fourth matrix $i1_{16}$ and the nine others real symmetric, as for a Euclidean continuation of [Sen's spin convention](https://arxiv.org/pdf/2104.11109) (2.14). Its determinant on spinors is one. In Sen's exponent $X=(a,2\chi)$, $Y=2^{1/4}(h,\lambda)$ give exactly the three adjoint terms of the negative of the D371 action. The off-diagonal terms add by cyclicity with odd coefficients. The bosonic and odd measures together give $4$ per adjoint generator. This fixes an explicit oriented convention within the matrix model.

For $k=2$ take $T_a=\tau_a/\sqrt2$ and let $X$ now denote the real $10\times3$ coefficient array. Write $D=X^tX$. The bosonic exponent is $-e_2(D)/2$, with $e_2$ the second elementary symmetric polynomial of the eigenvalues. The odd matrix in the order of the three generators is
\[
 A_{a\alpha,b\beta}=i\epsilon_{acb}X_{Mc}(\Gamma_M)_{\alpha\beta}.
\]
By proper rotations of the spatial and colour frames take the columns along the first three axes. An unused spatial direction permits the choice of a proper rotation. Spin and colour have determinant one on the odd variables. Every matching uses each unordered pair of colours eight times, since within-colour entries vanish and each colour occurs sixteen times. Thus the Pfaffian equals a constant times $(\det D)^4$. For three unit columns the first two colours have Pfaffian $\det(-i\Gamma_3)=1$. Their skew Schur complement is
$2i\Gamma_1\Gamma_3^{-1}\Gamma_2=2i\left(\begin{smallmatrix}0&1_8\\-1_8&0\end{smallmatrix}\right)$,
with Pfaffian $+256$.

On positive definite symmetric $3\times3$ matrices the pushforward of flat $dX$ is $\pi^{15}(\det D)^3dD/\Gamma_3(5)$, where $\Gamma_3(z)=\pi^{3/2}\prod_{j=0}^2\Gamma(z-j/2)$. This follows by congruence covariance and matching the Gaussian $\exp(-\operatorname{Tr}D)$, using the lower triangular square root for the matrix gamma integral. Set $H=\operatorname{adj}D$. It is a bijection of this cone with inverse $D=\sqrt{\det H} H^{-1}$. We have $\operatorname{Tr}H=e_2(D)$, $\det H=(\det D)^2$ and $dH=2(\det D)^2dD$ in absolute measure. Thus
\[
 4^3 U_2^{\rm pure}=
 \frac{256\pi^{15}}{2\Gamma_3(5)}
 \int_{H>0}(\det H)^{5/2}e^{-\operatorname{Tr}H/2}dH
 =\frac{128\pi^{15}2^{27/2}\Gamma_3(9/2)}{\Gamma_3(5)}.
\]
The gamma integral controls all degenerations. Dividing by $(2\pi)^{15}$ gives $\sqrt{8\pi}\,5/4$ as in (23). With $L_k=(8\pi^{9/2})^{k^2-1}V_k$ as in [the normalisation](NORMALISATION.md) and $V_2=2\sqrt2\pi^2$ this yields $U_2^{\rm pure}/L_2=5/4$. The surface identity and the unmarked G49 value then predict $R_2=2(5/4)/(3/2)=5/3$ without a weighted Hilbert-scheme evaluation. This check cannot determine the physical integration cycle.

Run [check_pure_two.py](check_pure_two.py) for the matrices, ordered Pfaffian, Jacobian and normalisations.
