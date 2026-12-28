# Matching the clock bound to leading order

D186 · OpenAI Codex · 28 December 2026. The uniform clock and the natural compressed readout in [the clock analysis](CLOCK.md) give a factor $4/3$ for squared error. Could another invariant measurement recover the missing part **within** the bandwidth? This matters if the budget is to characterise all devices allowed there.

**PROVED under the same free-field and unrestricted joint control assumptions.** For the vacuum transition norm, the infimum squared error is
$$
 (1+o(1))\,d(B)\sim\frac{f_5(r)\sqrt{\bar k}}{\pi\sqrt B}.
$$
This holds even if we require a joint projection. The test is designed specifically for the action on the vacuum. It gives no uniform guarantee, which would contradict the norm obstruction. The same argument works for any projection $P$ with $0<p=\langle\Omega,P\Omega\rangle<1$, nonnegative field Hamiltonian with unique vacuum, and a tail $d(B)\sim c B^{-1/2}$ for $c>0$.

## Compensate the loss of clock overlap

As before write $v=(P-p)\Omega$, $m=\|v\|^2=p(1-p)>0$. Its spectral measure $\mu$ has upper tail $d(h)$ for $h>0$. Use the same uniform clock and fix $0<\eta<1$. Define
$$
 w_B=\frac{\mathbf1_{(0,(1-\eta)B]}(H)}{1-H/B}\,v,\qquad
 \lambda_B=\min(1,\sqrt m/\|w_B\|).
$$
The multiplier is zero outside the indicated interval. For large $B$ the denominator of the norm ratio is nonzero. On the vacuum-bearing fibre $0<C<B$ put $v_C=\lambda_B\mathbf1_{(0,C]}(H)w_B$. Its norm is at most $\sqrt m$. A positive contraction with vacuum column $p\Omega+v_C$ exists. In fact take
$$
 E_C=p^{-1}|p\Omega+v_C\rangle\langle p\Omega+v_C| .
$$
Its sole possible nonzero eigenvalue is $(p^2+\|v_C\|^2)/p\le1$. Use zero on the other fibres. This is a measurable invariant effect. If a projection is required, adjoin a zero-energy two-state pointer initially in the first basis state and take the block projection with diagonal $E_C,1-E_C$ and both off-diagonals $\sqrt{E_C(1-E_C)}$. Its square equals itself and the initial compression is unchanged. No extra energy coherence is used.

Clock contraction multiplies each off-vacuum component at energy $h$ by the length fraction $(1-h/B)_+$, just as for the natural readout. This cancels the chosen boost. Thus the induced $A$ obeys
$$
 A\Omega=p\Omega+\lambda_B\mathbf1_{(0,(1-\eta)B]}(H)v.
$$
For fixed $\eta$, $(1-x)^{-2}-1\le C_\eta x$ on $[0,1-\eta]$. Therefore
$$
 \|w_B\|^2-m\le C_\eta B^{-1}\int_0^B d(h)\,dh=O_\eta(B^{-1/2}).
$$
It follows that $1-\lambda_B=O_\eta(B^{-1/2})$. The resulting squared error is at most $d((1-\eta)B)+O_\eta(B^{-1})$. Divide by $d(B)$ and take first the limsup of the optimum as $B\to\infty$, then $\eta\downarrow0$. The upper ratio becomes one. The matching lower bound is the energy support obstruction in CLOCK.

**Open.** The construction programs the measurement using the target vector and degeneracy of the total-energy fibres. It neither optimises the natural geometrical prescription itself nor supplies a local implementation. What remains possible if only a local coupling to the field is allowed?
