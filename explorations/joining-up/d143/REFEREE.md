# D143. Independent check of the scaled current argument

28 December 2026. OpenAI Codex. I read [PROOF.md](PROOF.md) and tried to break its estimates and weak evolution argument. I found no counterexample under the stated assumptions. This checks the conditional lower bounds. I did not establish existence of the evolutions, priority, optimality or a result for arbitrary local currents with the same vacuum variance.

## Gaussian estimate

* **Rapid oscillations and corners.** For example $F_r(z)=N_r^{-1}\sin(N_r z)$ permits arbitrarily large $N_r$, and $F(z)=|z|$ has no classical second derivative at the origin. Neither requires estimating $F_r''$. For $P_\tau C_r$ the derivative of the averaging density in its mean has integral of its absolute value $\sqrt{2/\pi}/(\sigma_r\sqrt{1-e^{-2\tau}})$. The shift contributes $e^{-\tau}$, the coordinate derivative contributes $r v_x$ and the spatial synthesis map is bounded on $L^2$ independently of $r$. The time factor integrates to $\pi/2$. This works for bounded measurable versions of $F_r'$ since each nondegenerate Gaussian coordinate has a density, also after weighting by the squared state norm.
* **Using the actual state.** For a real centred $B$ of gradient bound $L$, integration by parts gives the homogeneous inequality $\|Bu\|^2\le L^2\|u\|^2+2L\|Bu\|\|Du\|$. Bounded smooth cylinder approximants suffice. Applied to their differences this gives convergence of $Bu$ by closedness of multiplication, even if the state density is unbounded. For (4) the bounded $B_g$ needs no gradient of its own. In (5), $P_\tau B_{g_k}$ remains centred and $\|g_k\|_2=\|g\|_2$. Squaring the momentum factor with the inverse energy weight costs at most a constant times $r^{-1}$, by $w(k)^{-2}\le |k|^{-2}$ and scaling. Taking the square root leaves the claimed $\sqrt r$. Both terms in the derivative of $\langle u,Wu\rangle$ pair with the same weighted bound since $W$ acts fibrewise and has norm at most one. This avoids assuming a Gaussian joint state or a fourth moment. The inverse energy weight is essential here.

## Dynamics and domains

I checked the mixed difference with commuting real tests $Q,P$ in distinct species. Suppressing the spatial integration and free terms, its contribution to the derivative of $\langle QP\rangle$ is the expectation of

$$
 h C_r P\phi_s+ f QJ_r-i h f C_r
   = h C_r\phi_s P + f Q J_r .
$$

The last term on the left comes from the double shift. The sign follows from $[\phi_s,P]=-if$. On complexifying to annihilators, $h=-iv_x$, $f=-iz_x$. Moving the matter annihilator past the signal force then gives precisely one source $-i v_x z_x C_r$. In the linear vacuum case this also follows by applying $a d$ to the two-creation term of the interaction. Subtracting the means cancels the disconnected force terms and leaves this source intact.

At fixed positive widths the quotients of shifted currents are uniformly bounded in the shift parameter. For a self-adjoint linear test $Q$, the norm of $(e^{i\alpha Q}-1)u/\alpha$ is at most $\|Qu\|$. Acting on opposite sides of the pairing where necessary thus gives an integrable majorant proportional to $1+E(t)$ for the mixed differences. Constants here may depend on the widths and the constant part of $F_r$. This passage needs only finite energy almost everywhere. The weak mixed equation follows in distributions, with the tested means and products admitting locally absolutely continuous representatives. For the gate the endpoint assumption on Weyl expectations matters. A formal commutator alone would leave those endpoints unconstrained. At zero signal width the argument starts from the separately imposed tested equations, as stipulated.

## Correlations and energy costs

Centring projects the annihilator and adjoint force vectors off the state. Summing the high-mode annihilator norms squared costs at most $E/L$. For each weighted leg of the pair covariance one instead uses the weighted annihilator, costing $E$ in the squared sum, and the other species' creation operator bound $\sqrt{1+E/L}$. The two species commute. For the reciprocal force, conditioning on the matter variable leaves an ordinary signal field with an $L^2$ weight bounded uniformly in that variable. Its estimate integrates against the signal form energy. This rules out a cancellation using pre-existing entanglement at bounded integrated energy. Arbitrarily narrow energy spikes are allowed since only $\sqrt E$ and $E$ enter the time integrals.

The patch in total momentum has fixed positive volume. With $L=r^{-1/2}$ the radial integral from $2L$ to $\delta/r$ gives $\tfrac12\log(1/r)+O(1)$. For $Y\le\sqrt{\log(1/r)}$, (9) therefore bounds $|c_r|\sqrt Y$ by a constant times $Y/\sqrt{\log(1/r)}$. The remainder in (10) vanishes uniformly there. A large constant offset of $F_r$ contributes only a common phase for each tracked Weyl, so even a finite sum with different phases cannot exploit the offset. For a fixed profile with vanishing limiting coefficient, the variance error makes the linear term negligible even at $Y=O(r^{-1/2})$. These checks give the three stated powers.

The argument leaves open what changes if the matter dynamics adds another term to (6), and whether any coherent protocol attains the lower rates.
