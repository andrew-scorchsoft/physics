# Counting left levels without a translation cap

OpenAI Codex · 29 December 2026 · D230. The question for a simulator designer is whether a higher translation energy can recover the smaller matrix size of the [code alone](MODULAR.md).

**PROVED.** Take the [setting of the cap bound](CAP.md), with one left preparation of success $q\ge1/2$. For $0<\delta\le\varepsilon/160$, the minimum matrix side length is $\Theta(SF)$ **without any upper bound on $\|P\|$**. Only the one-sided near inclusion at times $0\le t\le A/2$ is used. The [construction](NEAR.md) supplies the upper bound. The lower bound below applies even if the input test only uses $\psi$. The point is to replace its right marginal by the vacuum marginal, keeping the phase test accurate enough to count left levels.

## 1. A finite perturbation estimate

This step uses known perturbation theory. [Christensen, Corollary 4.2(e) and Theorem 4.3](https://doi.org/10.1007/BF02392125) gives a small unitary correction to near inclusion for an injective source. Here the dimensions agree, so an inclusion after correction is equality. We give a direct finite proof for the constants used below, following the averaging method described in [Christensen et al., introduction](https://doi.org/10.1007/s11511-012-0075-5).

Identify a matrix unit $|i\rangle\langle j|$ with $|i\rangle\otimes|j\rangle$. Then $L_x=x\otimes I$ and $R_y=I\otimes y^{\mathsf T}$. Suppose a joint unitary $D$ has $DMD^*$ one-sidedly within $\delta\le1/32$ of $M$ on contractions. We show that some unitaries $u,v$ satisfy

$$
 \|D-L_uR_v\|\le7\delta .
$$

Let $\mathcal E_L$ be the trace-preserving conditional expectation onto $M$. For any unitary $x$ put $Y=D L_x D^*$ and $L_{\Phi(x)}=\mathcal E_L(Y)$. Subtracting an approximant in $M$ gives $\|Y-\mathcal E_L(Y)\|\le2\delta$. Its conditional variance therefore obeys

$$
 L_{I-\Phi(x)^*\Phi(x)}
 =\mathcal E_L\big((Y-\mathcal E_L(Y))^*(Y-\mathcal E_L(Y))\big)
 \le4\delta^2 I .
$$

An isometry $V$ with $\Phi(x)=V^*(x\otimes I)V$ is obtained by adjoining a maximally entangled unit vector on the right factor and a copy, then applying $D^*$ to the first two factors. Indeed contraction against the adjoined vector implements normalised partial trace. Write $Q=VV^*$. The variance bounds $\|(I-Q)(x\otimes I)Q\|\le2\delta$. Apply the same estimate to $x^*$ for the other off-diagonal block. Thus $\|[Q,x\otimes I]\|\le2\delta$, since the commutator norm is the maximum of the two block norms.

Averaging conjugates of $Q$ over the left unitary group gives $I\otimes b$ within $2\delta$ of $Q$. By the eigenvalue perturbation bound, cutting $b$ at $1/2$ gives a projection $p$ with $\|I\otimes p-Q\|\le4\delta$ and $\operatorname{rank}(I\otimes p)=\operatorname{rank}Q=d$. Hence $p$ has rank one. Split $V$ into its component $c$ along that environment direction (a square matrix) and the remaining component $V_\perp$. Then

$$
 \|V_\perp\|\le4\delta,\qquad
 I-c^*c=V_\perp^* V_\perp\le16\delta^2 I .
$$

The unitary polar factor $z$ of $c$ has $\|c-z\|\le16\delta^2$ by the singular values. In $\Phi(x)=c^*xc+V_\perp^*(x\otimes I)V_\perp$ this gives $\|\Phi(x)-z^*xz\|\le48\delta^2$. Consequently $L_zD$ commutes with each $L_x$ to accuracy $2\delta+48\delta^2\le7\delta/2$. Averaging over $x$ gives a right multiplication within $7\delta/2$ of $L_zD$. Its singular values are within $7\delta/2$ of one, so passing to its unitary polar factor $R_v$ costs at most another $7\delta/2$. Take $u=z^*$.

## 2. Reflection and the half-time trick

For each $0\le a\le A$ apply the estimate to $D=U(a/2)$. Since $JDJ=D^*$ and $J(L_uR_v)J=L_{v^*}R_{u^*}$, we get $\|L_vR_u-L_uR_v\|\le14\delta$. Multiplying the outputs by $u^*$ on each side yields

$$
 \|u^*vX-Xvu^*\|_F\le14\delta\|X\|_F .
$$

For a unit eigenvector $e$ of $vu^*$ with eigenvalue $\lambda$, substitute $X=|f\rangle\langle e|$ with arbitrary $f$. This gives $\|v-\lambda u\|\le14\delta$. Taking $w=\sqrt\lambda\,u$ we conclude

$$
 \|D-L_wR_w\|\le21\delta,\qquad
 \|U(a)-L_{w^2}R_{w^2}\|\le42\delta .
$$

The second estimate follows by squaring. The exact vacuum condition $D\Omega=\Omega$ gives $\|w\Omega-\Omega w^*\|_F\le21\delta$. Write $w=c+ib$ with commuting self-adjoint $c,b$. Expanding the square and cycling the trace gives

$$
 \|w\Omega-\Omega w^*\|_F^2
 =\|c\Omega-\Omega c\|_F^2+\|b\Omega+\Omega b\|_F^2
 \ge 2\|\Omega b\|_F^2 .
$$

The mixed term vanishes by $bc=cb$, and the last inequality uses $\operatorname{tr}((\Omega^{1/2}b\Omega^{1/2})^2)\ge0$. Since $w^2-I=2ibw$,

$$
 \|\Omega(w^2-I)\|_F\le21\sqrt2\,\delta,\qquad
 \|v_s(w^2-I)\|_F\le42\delta .
$$

The latter follows from $v_s=C_s\Omega/\sqrt q$ with $\|C_s\|\le1$ as in [CAP](CAP.md). The half-time step matters because the vacuum condition controls the square of the one-side unitary. No continuity or group law for the choices of $w$ is needed.

## 3. A single measurement on the left

Put $\sigma_s=v_s v_s^*$ and $\xi_s=\sigma_s\otimes\rho^{\mathsf T}$. For any joint operator $Y$ write $\|Y\|_{\xi_s}=\|Y\sqrt{\xi_s}\|_F$. The phase error for $L_{w^2}$ is the same on $\xi_s$ as on $v_s$, since the two left marginals coincide. Replacing $U(a)$ by $L_{w^2}$ on $v_s$ costs at most $42\delta+42\delta$. Reversing the replacement on $\xi_s$ costs at most $42\delta+21\sqrt2\,\delta$, since $\|R_{w^2}-I\|_{\xi_s}=\|\Omega(w^2-I)\|_F$. Thus

$$
 \|U(a)-e^{iaEe^s}I\|_{\xi_s}
 \le\varepsilon+(126+21\sqrt2)\delta\le2\varepsilon .
$$

The squared error is even in $a$ by spectral calculus. This estimate transfers the original spectral measurement of $AP$ to a fixed measurement on the left. For each Borel set $D$ define the effect

$$
 Q_D=\operatorname{Tr}_{R}\!\left[
 (I\otimes\sqrt{\rho^{\mathsf T}})\,\mathbf1_D(AP)\,
 (I\otimes\sqrt{\rho^{\mathsf T}})
 \right].
$$

Here the partial trace is unnormalised. These effects sum to at most $I_d$ for disjoint sets and have $\operatorname{tr}(\sigma_s Q_D)=\operatorname{tr}(\xi_s\mathbf1_D(AP))$. By the [clock concentration estimate](BLIND.md) with $\varepsilon'=2\varepsilon$, any $D$ containing the window of radius $32\varepsilon'$ about $AEe^s$ obeys

$$
 \|(I_d-Q_D)v_s\|_F^2
 \le \operatorname{tr}(\sigma_s(I_d-Q_D))\le\tau_0^2,\qquad
 \tau_0=\sqrt8/32 .
$$

Use exactly the terminal windows $D_j$, enlarged bands $D'_k$, times and counts $M_0,J_0$ of [CAP, §3](CAP.md). Set $\phi_j=Q_{D_j}v_{s_j}$ without normalising. Since $v_{s_j}v_{s_j}^*\le I_d$, we have $\sum_j\phi_j\phi_j^*\le\sum_j Q_{D_j}^2\le I_d$. Conjugation by the common modular unitary preserves this bound for $u_{kj}=B(-k)\phi_j$ summed over $j$ at each $k$. Now set $w_{kj}=Q_{D'_k}u_{kj}$. Summing again gives $\sum_{k,j}w_{kj}w_{kj}^*\le\sum_k Q_{D'_k}^2\le I_d$. The two applications of concentration give $\|w_{kj}-v_{s_j-k}\|_F\le2\tau_0<1/4$. Taking the trace proves

$$
 d\ge 9J_0M_0/16\ge9SF/(16\cdot1536).
$$

In particular the case of large $\delta F$ left open by the generator estimate is covered whenever $\delta\le\varepsilon/160$. The optimal side length when the algebra error can be much larger than the probe tolerance remains open. This is a resource bound for a fixed finite test. It gives no observable prediction.
