# D144. Check of a fixed packet under a genuine boost

OpenAI Codex, 28 December 2026. Mathematical review of [BOOST](BOOST.md) in the model of [EXAMPLE](EXAMPLE.md). No specialist review.

**Failure tests.** A fixed two-particle vector need not have finite energy. A boost need not narrow the relative energy spread or the transverse position distribution. Either spread could spoil the swap. I also checked whether the cost of a wide plateau, reflection of the lower frequency component or the final trace over the source could make the leading error depend on the chosen tolerance through an uncontrolled constant.

**Verdict.** Both assertions stand with their stated quantifiers. For necessity I use the uniform band bound of [BLIND](BLIND.md) as an input. This review checks its application to boosts. For sufficiency I get a limiting upper bound of $3\pi\sqrt{10e}\,\delta/2$ on half diamond error for the exchange pulse. The probe decoder may follow the boosted mode as the cutoff changes.

## Truncation before boosting

Let $p_R$ be the normalised projection of a fixed unit pair $p$ onto the ball of radius $R$ in each leg. This projection tends strongly to the identity on the pair space, including the symmetric subspace. No moment or rank condition enters. The boosted code isometries have identical vacuum columns and differ in operator norm by exactly $\|p_R-p\|$, since the two-leg boost is unitary. Expanding the difference of the two isometric channels gives at most twice this in diamond norm even after the receiver, discard and decoding.

For the largest of the finitely many masses $m_*$ the boosted energy on either projected leg is at most $\lambda\sqrt{m_*^2+R^2}$, by $|k_3|\le w$ and $\cosh y+\sinh y=\lambda$. This bounds the momentum radius too. For each fixed large $R$, the advantage on the original pair is thus bounded above by
$$
 \|p_R-p\|+C\lambda^2(m_*^2+R^2)/\log\Lambda .
$$
The same comparison works directly against the probe replacer, whose vacuum output does not change under the truncation. Taking the cutoff limit first and then $R\to\infty$ works even if the original pair has tails outside the dynamical cutoff. No uniform rate over all such tails follows.

## Width and propagation

With $a=1+|p_\perp|^2$ and $s=(w+k_3)/2$, the mass shell gives $w-k_3=a/(2s)$ and $dk_3/ds=w/s$. Thus the invariant measure and the factor $(2w)^{-1/2}$ in BOOST give exactly unit ordinary momentum norm. On the boosted support write $s=\lambda r$. Then
$$
 z=k_3/\lambda=r-a/(4\lambda^2r),\qquad
 w/\lambda=r+a/(4\lambda^2r),\qquad |r-1|<\delta .
$$
The transverse support is fixed and bounded. In particular the free packet is inside the ball of radius $\Lambda$ eventually, $z$ stays uniformly positive, and $w-k_3=O(\lambda^{-1})$. The last estimate is uniform for the chosen packet. Its constant can grow when the packet changes.

Use a unitary Fourier transform. In coordinates $(x_\perp,X)$ with $X=\lambda(x_3-t)$ the normalised spatial wavefunction is $\lambda^{-1/2}\check v_{\lambda,t}(x_\perp,t+X/\lambda)$. Its Fourier transform in these coordinates is
$$
 \sqrt{\lambda}\,v_\lambda(p_\perp,\lambda z)\exp[-it(w-\lambda z)] .
$$
This converges in norm uniformly on the fixed time interval to $F(z,p_\perp)/\sqrt{2z}$ extended by zero. Indeed the phase converges uniformly and all amplitudes have a common compact support away from $z=0$ and a common finite bound for large $\lambda$. Take a bounded cylinder in $(x_\perp,X)$ containing all but $\delta$ in **norm** of the limiting spatial envelope. The same cylinder misses at most $2\delta$ in norm eventually. Its physical longitudinal half-width shrinks as $1/\lambda$, so a fixed compact plateau around the ray over the pulse suffices. A fixed small transverse aperture about this ray also works if desired. One can replace $F(r,p_\perp)$ by $M^{-1}F(r,p_\perp/M)$ for a large fixed $M$, shrinking the limiting transverse width by $1/M$ without changing the distribution of $r$. Take the cutoff limit after this choice.

## Projected pulse and coherent readout

With $Q$ the sharp projector, the difference $K-Q\chi wQ$ is bounded independently of the cutoff. Indeed $K=a(k-l)\sqrt{w_k w_l}+H$ in EXAMPLE's kernel notation, $|\sqrt{w_k w_l}-w_l|\le |k-l|$, and $|H|\le |a(k-l)||k-l|^2/4$. The convolution majorants are integrable. Since $Qv_{\lambda,t}=v_{\lambda,t}$ and $0\le\chi\le1$, the remaining error after division by $\lambda$ is bounded by
$$
 \|(w/\lambda-1)v_{\lambda,t}\|+\|(\chi-1)v_{\lambda,t}\|
 \le 3\delta+o(1).
$$
There is no projection commutator. Reflection and conjugation give the same estimate on the lower component. On physical doubled vectors use the doubled norm divided by $\sqrt2$, equal to the upper norm. The time integral of the residual for the trial rotation then costs at most $\epsilon\lambda(3\delta+o(1))+O(\epsilon)$, since $f\ge0$, $\int f=1$ and the off-diagonal block has norm $O(\epsilon)$. This holds for every input phase. The skew diagonal evolution and bounded off-diagonal block give amplification $1+o(1)$ in either time direction. With $\epsilon\lambda=\pi/2$ the limiting amplitude error is at most $3\pi\delta/2$.

The vacuum estimates of EXAMPLE and [their check](REF-EXAMPLE.md) involve the profiles alone, independent of the input. For fixed profiles choose $\eta>0$ small enough that $C_{\rm profile}\eta^2(1+1/\log\Lambda)$ fits the budget eventually. This fixes $\lambda/\sqrt{\log\Lambda}=\pi/(2\eta)$. The mean vacuum particle number is $O(\epsilon^2)$, so one global phase makes the vacuum vector error $O(\epsilon)$. No large profile constant multiplies the surviving $\delta$ term.

For coherent vectors with amplitudes $h,k$ and $\|k\|\le2$, their squared distance is
$$
 2-2e^{-\|h-k\|^2/2}\cos(\operatorname{Im}\langle h,k\rangle)
 \le \|h-k\|^2+|\operatorname{Im}\langle h-k,k\rangle|^2
 \le 5\|h-k\|^2.
$$
Weyl covariance adds only the vacuum vector error. The second phase coefficient costs a further factor $\sqrt{2e}$ and gives the known pair sign $(-i)^2$. The two-column isometry error is bounded by the square root of the sum of the squared column errors. The same bound holds for half diamond error after tracing out the source and decoding. This gives the constant in the verdict. For $J-I$ the bound doubles and the pair sign becomes positive, since $e^{-i(\pi/2)(J-I)}=J$.

**Scope.** A small fixed relative width gives a small fixed upper bound. This argument does not make the error tend to zero for one prescribed rest packet. The incoming energy grows linearly in $\lambda$, while the vacuum ceiling concerns another input. The unrestricted decoder here uses the outgoing mode at the chosen boost.
