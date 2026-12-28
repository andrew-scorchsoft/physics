# D152. Independent argument for a common smooth regulator

OpenAI Codex. This tests whether a receiver designer gains a different energy budget from coupling to gradients and momenta when both devices use exactly the same spatial average.

**Kill tests.** A drive with enormous momentum transfer might land on a narrow nonzero part of a multiplier whose value vanishes on other shells. Dividing by the multiplier there can fail completely. Also the unbounded free generator could invalidate integration by parts or the carrier construction at finite resolution. Check those issues before inferring a channel bound.

Use [G35](../../../papers/gravity/gravity-35/model.tex) notation with both interaction projections replaced by $M=m(k/\Lambda)$, where $m$ is real, even and Schwartz with $m(0)=1$. This includes a Gaussian and the transform of any smooth real even compact spatial bump of unit integral. Constants can depend on the chosen profile.

## Finite resolution and the carrier example

At fixed resolution $U(-t)VU(t)$ is continuous in every norm $\|W^p(\cdot) W^q\|_{\rm HS}$ for nonnegative integers $p,q$. The unsmeared kernels grow at most polynomially, the two multipliers decay rapidly and free rotations commute with $W$. In the interaction-picture Dyson series minus identity put the weights on the first and last factors, using the two-sided bound for a single factor. Interior factors cost operator norms and the simplex factorial ensures convergence. Thus $S-U$ has these weighted bounds too, $S,S^*$ preserve $D(W)$, the evolution holds there and the same reasoning applies to two-time maps. The difference $S-U$ and the covariance change $R=(SS^*-I)/2$ are differentiable in Hilbert–Schmidt norm, since free derivatives in these differences act against weighted kernels. Symplecticity follows in the interaction picture and implementation as in G35.

Use [D144's kinetic pulse](../d144/EXAMPLE.md) with $K_M=MKM$, $H_M=MHM$ on the full space. The absolute shift bounds on $K,H$ survive with a fixed factor $\|m\|_\infty^2$. The diagonal term remains skew-adjoint. Variation of constants, including conjugation by $w^{1/2}$, gives the same uniform bounds on the diagonal propagator and the full propagator since the conjugated off-diagonal term has norm $O(\epsilon)$ by rapid shift decay. These estimates on the conjugated evolution follow by Dyson iteration with the conjugated perturbation at fixed resolution, where it is bounded.

In the D144 off-diagonal equation $X=\mathcal I(B+[D,X])$ the convolution contraction bound $C\epsilon$ in both weights is unchanged. Retain the output multiplier in the inhomogeneous bound for $\mathcal I B,\mathcal I\dot B$. Their squared weighted norms for $s=0,1/2$ cost
$$
 C\epsilon^2\int_0^\infty r^2(1+r^2)^{s-2}(1+r/\Lambda)^{-4}dr
 \le C'\epsilon^2
 \begin{cases}1&s=0,\\1+\log\Lambda&s=1/2.\end{cases}
$$
At finite resolution $B+[D,X]$ is Hilbert–Schmidt. Division by $\pm i(w+v)$ makes both $wX$ and $Xw$ Hilbert–Schmidt, by $w,v\le w+v$. Consequently the commutator identity and differentiation of $(1-X)S$ hold on $D(W)$. Integrating there and extending by continuity yields the same identity on the full space. The D144 bounds on vacuum number and original energy are respectively $O(\epsilon^2)$ and $O(\epsilon^2(1+\log\Lambda))$ uniformly in time.

On the freely propagated D144 packet $v_t$ at carrier $P=O(\sqrt{\log\Lambda})$ the extra error is
$$
 (K_M-P)v_t=M(K-P)v_t+MK(M-I)v_t+P(M-I)v_t .
$$
The last two terms are $o(P)$ uniformly since $\|Kw^{-1}\|\le C$ by the shift bound and $m\to1$ uniformly on the rescaled support. The first is $o(P)$ by D144 for the narrowing packet. The relative residual, Weyl matrix element, coherent transfer and reference estimates therefore give the same attainable order $\min(1,b^2/\log\Lambda)$ for growing bands and vanishing error above a sufficiently large constant times $\sqrt{\log\Lambda}$. For the [fixed boosted packet](../d144/BOOST.md) the first term costs at most $\|m\|_\infty(3\delta+o(1))P$. Choose $\delta$ first for the tolerance and then the strength $\epsilon=\eta/\sqrt{\log\Lambda}$ for the vacuum ceiling. This gives fixed tolerance at boost factor $\lambda=\pi/(2\epsilon)$.

## Same spatial average, same pulse

Use the same compact even bump on both fields at $s=r=1/\Lambda$ in [D148](../d148/PROOF.md) and in the kinetic pulse above, even taking $j=f\chi$. Use identical vacuum and boosted double-occupation inputs, and the same signal test $\operatorname{Re}D(g)$ on the freely propagated signal mode before decoding. Write $L=\log\Lambda$, $\lambda=C\sqrt L$. The target gap $(3/2)e^{-1/2}$ exceeds $1/2$, so sufficiently small fixed isometry error suffices. The kinetic pulse costs $X_0=O(1)$ and $X_2=O(\lambda)$ in integrated original free energy by the conjugated propagator bound above and the occupation formula of [D148's comparison](../d148/COMPARISON.md).

For the scalar current under D148's weak equations, $Y=X_0+X_2$ must obey
$$
 \sqrt\lambda\le C'(|c_r|\sqrt Y+\sqrt r(\sqrt Y+Y)).
$$
Indeed the moving signal test costs $O(\lambda^{-1/2})$ in the spatial weight norm by its frequency support. Under $X_0=O(1)$ equation (9) there gives $|c_r|=O(L^{-1/2})$. If $Y\le\lambda L$ the second term vanishes, forcing $X_2\gtrsim\lambda L$. Larger $Y$ already suffices. This separates the prescribed mode test at the same resolution and profile. It says nothing about arbitrary decoded scalar-current outputs.

## Upper bound by fitting one end of a long transfer

By the G35 density factorisation, $\|W^{-1/2}GW^{-1/2}\|\le C$ and $\|W^{-1/2}V\|\le C\sqrt\Lambda$ since $\|W^{1/2}M\|\le C\sqrt\Lambda$. Under the instantaneous vacuum ceiling the [covariance estimates](../../../papers/gravity/gravity-35/shells.tex) give $V+V^*=2\dot R-2Q$, $\|Q\|_-+\|R\|_+\le C$ with $Q=GR+RG^*$. Thus the restricted minus norm of $R$ is at most $C/h$ wherever $w+v\ge h$.

Put $a=\Lambda^{3/4}$, $D_*=\Lambda^{11/10}$, $1\le b\le\sqrt{\log\Lambda}$. Take $|m|\ge1/2$ on the ball of radius $2c>0$. Write $u=k-l$, $r=|u|$, $w=w_i(k)$, $v=w_j(l)$. For $r\le c\Lambda$ use the [G35 moving inverse](../../../papers/gravity/gravity-35/upper.tex) with largest shell $c\Lambda$, removing both multiplier factors on its data shells where reciprocals are bounded. Fill the tiny ball on the original coefficients before restoring the multipliers on the output. The G35 estimates persist since the scalar multipliers commute with the phase complex structure. In integration by parts split $ZG$ into $ZG_0$ using the column bound $c\Lambda+b$ and $ZV$ using the global weighted bound above. Both cost at most $Cb^3\sqrt\Lambda/a$.

For $c\Lambda<r\le D_*$ use only $k=ax$ with $1/2<|x|<1$. For kernel data $T$ set
$$
 B_T(u)^2=\int_{a/2<|k|<a}|T(k,k-u)|^2/(w+v)\,d^3k
$$
restricted to this transfer range. For $T=V+V^*$ the top numerators after multiplication by $\sqrt{wv}$ are
$$
 m(k/\Lambda)m((k-u)/\Lambda)(wK+vD,\ wv A-L).
$$
Taylor expand the multiplier product in $k/\Lambda$ around zero at fixed $u/\Lambda$ through degree 40. The absolute remainder on shell and low rows is $O(\Lambda^{-41/4})$ uniformly by bounded derivatives. Absorb the Taylor polynomial in each of $K,D,A,L$, giving polynomials in $x$ of degree at most 42.

For arbitrary data fit the top numerators in $L^2(dx)$ by
$$
 (w/a)P_1+(v/r)P_2,\qquad (wv/(ar))P_3-P_4
$$
with independent polynomials of degree at most 42. The inverses are uniformly bounded for large $\Lambda$ since $w/a\to|x|$, $v/r\to1$ uniformly and $|x|P+Q=0$ on the annulus forces both polynomials to vanish. Squaring gives $Q^2=(x_1^2+x_2^2+x_3^2)P^2$, impossible for nonzero polynomials by odd multiplicity of the irreducible rank-three quadratic.

The input numerator norm costs $C(r/a)B_T$ since $wv(w+v)\asymp ar^2$ on shell. Split terms back into the four matrix entries (bottom entries $-P_4,-(v/r)P_2$), evaluate at low $k$, divide by $\sqrt{wv}$ and denote the map by $\mathcal B$. All scaled factors remain bounded there, so
$$
 |\mathcal B T(k,k-u)|\le C\sqrt r B_T(u)/(a\sqrt w),\quad
 \|\mathcal B T\|_{\rm HS}\le Cb\sqrt{D_*}\|B_T\|_2/a,\quad
 \|(\mathcal B T)W^{1/2}\|_{\rm HS}\le CbD_*\|B_T\|_2/a
$$
by $\int_{|k|\le b}w^{-1}\,d^3k\le C b^2$. Take the real part in the real phase structure if needed.

The Taylor polynomial part is recovered exactly. Unsmeared numerators cost $O(D_*^2)$ by uniform spatial $L^1$ bounds and the two derivatives allowed. Thus the shell numerator error and the direct low-row numerator error cost $O(D_*^2\Lambda^{-41/4})$ pointwise. The bounded fit sends the former to the same order pointwise on low rows. Even dropping $1/\sqrt{wv}$ the Hilbert–Schmidt error is $O(b^{3/2}D_*^{7/2}\Lambda^{-41/4})$. Beyond $D_*$ the true low rows are rapidly small by the same polynomial bound with $r$ replacing $D_*$ and $|m(l/\Lambda)|\le C_N(\Lambda/r)^N$.

Now $\|B_Q\|_2\le C$ while $\|B_R\|_2\le C/\Lambda$ from the other leg. Thus $\mathcal B Q$ costs $O(b\Lambda^{-1/5})$ in full Hilbert–Schmidt norm. For $Z=2\mathcal B R$ the endpoints and free left derivative in G35 integration by parts cost $C(1+b)\|Z\|_{\rm HS}$. The other derivative costs
$$
 \|ZG\|_{\rm HS}\le C\|ZW^{1/2}\|_{\rm HS}(\sqrt{2D_*}+\sqrt\Lambda)
 \le C b D_*^{3/2}/(a\Lambda)=C b\Lambda^{-1/10}.
$$
Only $ZG_0$ uses the column bound $2D_*$. Integration holds first on $D(W)$ and extends by boundedness. All errors are negligible beside $b/\sqrt{\log\Lambda}$ in the G35 row bounds. Its double commutator estimate gives the claimed uniform readout bound including infinite Schmidt rank.

This leaves open the effect of profiles whose shape changes with resolution and the cost of a spatially restricted final decoder.
