# Two successive open conversions

Keep the massless assumptions of [THREE-BULK](THREE-BULK.md) and [THREE-CUTS](THREE-CUTS.md). On the $x_1=0$ pole take $j\to0$, with $x_2=1,y_2=j,x_3=-1,y_3=-l$. The second bulk particle becomes null tangentially on the opposite light ray. The minus residual now lies along $q_{2-}$. The $1/T$ has the second pole and the contraction with $p_2=n_2/j$ has the half factor from the first derivation. The regular vector $p_3$ also contributes through $n_2\cdot n_3$.

The order-six solution gives
\[
 L_2=z(2j^2-6jl+8l^2-2lu),\quad L_3=z(-8j^2+6jl+2ju-2l^2).
\]
The second contraction at zero is $(L_2-uL_3/l)/2=4zl^2$. The normal directions have dropped out. The double residue is nonzero for generic l and factors as $B_{1,1}B_{1,1}B_{1,2}$. With elementary conversion fixed and the last tensor unique by [LSWY (3.4)](https://arxiv.org/pdf/1503.02077), the one-bulk two-open order-eight term in its own disk units has the same multiplier b as the bulk $R^4$ amplitude.

At degree four on the tree replace $aS+b't_k$ by $a_0$, set $F=c_0$ and take constant diagonal and off-diagonal coefficients. The open constraints force both coefficients to zero and $a_0=2c_0$. The trace equation then holds since $\sum x_i^3=3x_1x_2x_3$ when $\sum x_i=0$. The row gives $L_2=2c_0 l,L_3=-2c_0j$, hence double contraction $c_0l$. The closed pair disk ratio fixes $z/c_0=\alpha'\zeta(3)/(4\zeta(2))$ by [Basu (6)](https://arxiv.org/pdf/0808.2060). Thus the double residue ratio is $\alpha'\zeta(3)l/\zeta(2)$, as for the order-three and order-two terms of $\Gamma(1-2t_s)/\Gamma(1-t_s)^2$ at $t_s=\alpha'l/2$ in [D313](../d313/RF2.md). This lower check is only at tree level since a continuum can occur at four.

In [MIXED](MIXED.md) units $t_s=\sqrt y\,t_E$. The cubic disk coefficient $2\zeta(3)y^{3/2}$ times the pure leading instanton input after removing the exponential gives
\[
 b_2=2\zeta(3)y^{3/2}\frac{2\pi\sqrt k\,\sigma_{-2}(k)}{\zeta(3)y^{3/2}}
 =4\pi\sqrt k\,\sigma_{-2}(k).
\]
This route uses no modular completion for the mixed vertex. Transferring $b_2/(4\pi)$ to the four-photon coefficient still requires the same signed measure, source and Ward identities.

## A single-leg check in the matrix model

Use [D371 DESCENT](../d371/DESCENT.md) at $C=\pi^3 y$ for both widths. Let $A^2=\sum\mathrm{Tr}\,a_\mu^2$ be the traceless tangent norm, $\chi'^2$ the traceless transverse norm and $X_c=|\mathrm{Tr}\,\chi/k|^2$. The undifferentiated identity $\langle O\rangle=4\langle P\rangle$ with $\mathcal Y=H+CO$, $H=\beta^2(U+A^2)$, $\beta^2=\alpha^2/2$ and $\langle P\rangle=-\alpha^2\langle\chi'^2\rangle/3$ gives
\[
 \langle U+A^2-8C\chi'^2/3\rangle=\langle Y(n)\rangle.
\]
The central shift permits the same identity with the spectator $r^2$ by differentiating its Gaussian.

For normal momentum squared t, assume the single-pair scalar response of D313 and the translations of [GRAVITONS](GRAVITONS.md). A single trace gives the mixed term $\alpha'tU/(8\pi k y)$, tangent term $+\pi^2\alpha't A^2/(8kC)$ and normal term $-\pi^2\alpha't(\chi'^2+kX_c)/(3k)$. The cross average vanishes by rotations. The tangent symmetric traceless part still drops out against two triplets by undotted rotations. Hence
\[
 J(t)=\frac{\pi^2\alpha't}{8kC}\langle Y(n)-8kC X_c/3\rangle .
\]
With $H$ now denoting $\pi^2\alpha'\langle Y(n)\rangle/(8kC)$, [TRACE](TRACE.md) gives $J=Ht/2$. Two such legs and the odd cross term give $H(2t-S/2)$ as required. With the two-photon spectator divided by its mean, [SURFACE](SURFACE.md) multiplies the two terms by $4/3$ and $2/3$ respectively. Thus $J=Ht$ and the rest of the mixed slope $2Ht$ must come from the joined and relative photon terms if the leading amplitudes and sources match.

[Exact checks](check_three_open.py) cover the double residue and spectator weights. The single-disk trace and the two separate traces differ at higher charge. The on-shell calculation cannot establish completeness of either model source.
