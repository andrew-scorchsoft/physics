# Referee read: zero modes (section 6) and the second derivation (section 3)

2 January 2027. Script: [b_zero_mode_level.py](b_zero_mode_level.py), exit 0.

**A: REPAIRABLE.** Claim stands; reason incomplete, one power wrong.
**B: REPAIRABLE.** Numbers stand; one inference too strong.

## A. Does removing the $L_0=0$ Ramond states cancel the wall?

**(i) The source says this. KNOWN.** In 1907.10632, sewing inserts $\mathcal G$ and fixes the gap-filling vertex at $s=0$ (section 2). Section 5 allows "sewing two punctures on the same Riemann surface"; the last two terms of (5.5) are those extra boundaries. The sum is over full bases (A.9), with $\mathcal G=(X_0+\bar X_0)/2$ on picture $-3/2$, no $b_0$ and no $L_0$ restriction. But (5.5) is a BRST identity, not the wall itself.

**(ii) Right for one state, not for the level.** Write $|c\rangle=ce^{-3\phi/2}S_\alpha$. The level is $\beta_0^n|c\rangle$, $c_0\beta_0^n|c\rangle$.

- On $|c\rangle$ all three terms start at $w$. The $b$ term is **not** $w^2$: $\partial_w(w^2\eta)=2w\eta$.
- $X_0\beta_0^n|c\rangle=0$ for all $n$. PROVED.
- **$X_0$ does not annihilate the level:** $X_0c_0|c\rangle\propto\gamma_0ce^{-\phi/2}S$ and $X_0c_0\beta_0|c\rangle\propto ce^{-\phi/2}S$.
- Neither image contains $c_0$, so $b_0X_0=0$ on the whole level. PROVED. The $t$ contour supplies $b_0$ throughout the propagator region, so the $L_0=0$ two-form vanishes, ghost towers included.

If $X_0$ killed the whole level, so would the $L_0=0$ part of (5.5) vanish, against (i).

Zero momentum is right: all ten directions are Dirichlet, so $\partial X$ has no neck zero mode. Whether a limit $L_0=h\to0$ commutes with the $t$ integral is UNRESOLVED; note $\int_0^\infty he^{-hT}dT=1$.

**(iii)** PROVED, given matching at $q_2=1$: deleting these states deletes zero from the propagator integral, so it cannot cancel the wall. NOT proved: that the wall survives in the amplitude. The states return as external $\theta$ legs. Changing vertices is a symplectic field transformation (1703.06410, section 5.4, KNOWN). Its BV $\Delta$ term includes an $L_0=0$ trace, the Berezinian of a redefinition like $\theta\to(1+a\,\delta\tau)\theta$. So a compensating shift is allowed; I did not compute it.

**Replace** "There, with $\mathcal X_0$ on the neck, ... but a finite part has not been checked." **with:**

> There the $t$ contour puts $b_0$ on the neck beside $\mathcal X_0$, and $b_0\mathcal X_0=0$ on every $L_0=0$ Ramond state at zero momentum. On $ce^{-3\phi/2}S_\alpha$ and its $\beta_0$ descendants $\mathcal X(w)$ has no constant term. $\mathcal X_0$ is non-zero on two states containing $c_0$, but $b_0$ annihilates their images ([check](../precursor-review-20270102/b_zero_mode_level.py)). So the $L_0=0$ part of the two-form already vanishes. The boundary term in (5.5) has no $b_0$ and need not vanish. This shows only that deleting these states from the propagator leaves the wall unchanged, not that the wall survives in the full amplitude. The same states return as external collective-coordinate legs, and a change of vertex can be accompanied by a redefinition $\theta\to(1+a\,\delta\tau)\theta$ whose Berezinian shifts the one-mark term. The printed $16\Delta V=16\pi$, (2.65), contains no $L$ and so, if correct, cannot cancel $16L$, but we have not recomputed it with the vertices used here.

## B. Second derivation of the ratio

Confirmed (PROVED by algebra, given the disc inputs): $F_t=-8\pi\cot u$ solves the equation and gives $-8J$ against $-J$; the edges are $+16\cot u_0[T_{\max}-T_*(u_0)]$; $12J\to24L-12\pi$, and $4(\pi-2u_0)$ brings it to $24L-8\pi$. Ten matter less two ghost states is 8, and $b,c$ counting gives each the same vertex factor.

1. **"This fixes $F_t$" is FALSE as stated.** Adding $d(\epsilon t\sin2u)$ changes $F_t$ by the reflection-odd $\epsilon\sin2u$. It needs $F_u$ independent of $t$ (section 4 table).
2. The auxiliary loop has no $dT$ part, so that phrase is wrong.
3. $H_V$ for the second representative was not sewn from discs; its 12 comes from the table.

**Replace** "With reflection antisymmetry this fixes ... $F_u$ independent of $t$." **with:**

> If $F_u$ is independent of $t$ at the ground level, as the table in section 4 shows, reflection antisymmetry gives $F_t=-8\pi\cot u$, hence $-8\cot u dT=-8\cot^2u du$ on the interface, against $-\cot^2u du$ for the auxiliary loop: ratio $+8$. The argument does not determine $F_u$; without this input $F_t$ is fixed only up to a closed one-form.

**Replace** "For the second representative the same argument would give $-12J$ and miss" **with** "For the second representative, whose $H_V$ we have not sewn separately, the table's $F_t$ gives $-12J$, and the argument would miss".
