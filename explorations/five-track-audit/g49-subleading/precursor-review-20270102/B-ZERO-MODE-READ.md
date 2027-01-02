# Referee read: zero modes (section 6) and the second derivation (section 3)

Fresh reader, 2 January 2027. Script: [b_zero_mode_level.py](b_zero_mode_level.py), exit 0. The two existing ratio scripts also pass.

**A: REPAIRABLE.** The conclusion about the propagator stands; the reason given is incomplete and one power is wrong.
**B: REPAIRABLE.** The numbers stand; one stated inference is too strong.

## A. Does removing the $L_0=0$ Ramond states cancel the wall?

**(i) The source says what is claimed. KNOWN.** In 1907.10632, section 2, sewing generates section segments with $\mathcal G$ inserted, and these fix the boundary of the gap-filling vertex at $s=0$. Section 5 extends this to "sewing two punctures on the same Riemann surface". The last two terms of (5.5) come from these extra $s=0$ boundaries. The sum is over full bases (A.9), with $\mathcal G=(X_0+\bar X_0)/2$ on picture $-3/2$ (1.9), no $b_0$ and no $L_0$ restriction. But (5.5) is a BRST identity. Its boundary term is not itself the wall. The wall is part of the gap-filling vertex.

**(ii) The OPE statement is right for one state, not for the level.** With $L_0=0$ and no momentum, the picture $-3/2$ states are $\beta_0^n|c\rangle$ and $c_0\beta_0^n|c\rangle$, where $|c\rangle=ce^{-3\phi/2}S_\alpha$.

- On $|c\rangle$ the matter and $c\partial\xi$ terms start at $w$. So does the $b$ term, **not at $w^2$**: $\mathcal X$ contains $\partial(\eta e^{2\phi}b)$, and $\partial_w(w^2\eta)=2w\eta$. There is still no $w^0$ term.
- $X_0\beta_0^n|c\rangle=0$ for every $n$. PROVED by power counting: the lowest possible powers are $w^{n+1}$, $w$ and $w^n$, and $n=0$ is the case above.
- **$X_0$ does not annihilate the level.** $X_0c_0|c\rangle\propto\gamma_0|ce^{-\phi/2}S\rangle$ and $X_0c_0\beta_0|c\rangle\propto|ce^{-\phi/2}S\rangle$, both non-zero. All other $c_0$ states give zero.
- Neither image contains $c_0$. Hence $b_0X_0=X_0b_0=0$ on the whole level. PROVED. The $dt$ contour supplies this $b_0$ throughout the propagator region, so its $L_0=0$ two-form vanishes, ghost towers included.

This matters. If $X_0$ killed the whole level, the $L_0=0$ part of (5.5) would vanish too, contradicting (i). The two claims agree only because (5.5) has no $b_0$.

Zero momentum is right: one D-instanton has Dirichlet conditions in all ten directions, so $\partial X$ has no zero mode on the neck, even with closed-string momentum. For separated instantons the stretching term is non-zero, but so is $L_0$. I did not check that a limit from $L_0=h\to0$ commutes with the $t$ integral. It need not: $\int_0^\infty h e^{-hT}dT=1$. UNRESOLVED.

**(iii) What follows.** PROVED, given matching at $q_2=1$: deleting the $L_0=0$ states deletes zero from the propagator integral, so it cannot cancel the wall. NOT proved: that the wall survives in the amplitude. The same states return as external $\theta$ legs. Changing the vertices is a symplectic transformation of the fields (1703.06410, KNOWN). In BV language its $\Delta$ term includes the $L_0=0$ trace, which is the Berezinian of a redefinition such as $\theta\to(1+a\,\delta\tau)\theta$. Sixteen such modes shift the one-mark term by a multiple of $16a$. So a compensating shift is the expected structure, not a remote loophole. Its value is not computed.

**Replace** "There, with $\mathcal X_0$ on the neck, ... but a finite part has not been checked." **with:**

> There the $t$ contour puts $b_0$ on the neck beside $\mathcal X_0$, and $b_0\mathcal X_0=0$ on every $L_0=0$ Ramond state at zero momentum. On $ce^{-3\phi/2}S_\alpha$ all three terms of $\mathcal X(w)$ start at order $w$, so there is no constant term; the states $\beta_0^n ce^{-3\phi/2}S_\alpha$ are annihilated too. $\mathcal X_0$ is non-zero on two states containing $c_0$, but their images are annihilated by $b_0$ ([check](../precursor-review-20270102/b_zero_mode_level.py)). So the $L_0=0$ part of the two-form already vanishes. The boundary term in (5.5) has no $b_0$, so this does not make it vanish. This shows only that deleting these states from the propagator leaves the wall unchanged. It does not show that the wall survives in the full amplitude. The same states return as external collective-coordinate legs, and a change of vertex or interface can be accompanied by a field redefinition $\theta\to(1+a\,\delta\tau)\theta$, whose Berezinian shifts the one-mark term. Only the vertex, the wall and this measure together can be independent of the choice. The printed value $16\Delta V=16\pi$, (2.65), contains no $L$ and so, if correct, cannot cancel $16L$, but we have not recomputed it with the vertices used here.

## B. Second derivation of the ratio

Confirmed (PROVED by algebra, given the disc inputs):

- $\partial_uF_t=8\pi\csc^2u$ gives $-8\pi\cot u$, and the wall is $-8J$ against $-J$.
- Parts give $\int H_V=-8J+16\cot u_0[T_{\max}-T_*(u_0)]$, with the stated sign.
- $12J\to24L-12\pi$; adding $4(\pi-2u_0)$ gives $24L-8\pi$.
- Ten matter states less two ghost states is 8. Every state has the same vertex factor: $b,c$ counting leaves only the $c\partial X\,\widetilde c\bar\partial X$ term.

Defects:

1. **"This fixes $F_t$" is false as stated.** One may add $d\chi$ with $\chi=\epsilon t\sin2u$. This changes $F_t$ by $\epsilon\sin2u$, which is reflection-odd. The argument needs $F_u$ independent of $t$ at the ground level, which comes from the section 4 table.
2. The auxiliary loop has no $dT$ part, so "the $dT$ parts have ratio $+8$" is wrong wording.
3. $H_V$ for the second representative was not sewn from discs. Its 12 is read from the table, and (2.93) was shown for the transverse case only.

**Replace** "With reflection antisymmetry this fixes ... $F_u$ independent of $t$." **with:**

> If $F_u$ is independent of $t$ at the ground level, as the table in section 4 shows, reflection antisymmetry then gives $F_t=-8\pi\cot u$, hence $-8\cot u dT=-8\cot^2u du$ on the interface, against $-\cot^2u du$ for the auxiliary loop: ratio $+8$. The argument does not determine $F_u$, and without this input $F_t$ is fixed only up to a closed one-form.

**Replace** "For the second representative the same argument would give $-12J$" **with** "For the second representative, whose $H_V$ we have not sewn separately, the $F_t$ in the table gives $-12J$; the same argument would".
