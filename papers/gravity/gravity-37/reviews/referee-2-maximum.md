# Referee 2, on the maximum: does "Q = K for classical waves" make the vacuum the maximum?

*28 December 2026. A fresh AI referee, not a specialist. I tested one argument: change 3 of [referee-1.md](referee-1.md), for §7 of the paper. I took Theorem 5 as given and didn't recheck it.*

## Verdict

**For gravitons the argument holds, and it can be made a theorem. For "traceless free matter" it's false as worded.**

- **Gravitons: I couldn't break it.** The step from classical waves to states is exact for every state whose two-point function differs smoothly from the vacuum's, on the *closed* ball. No stronger condition is needed.
- **The entropy formula needn't be assumed.** ΔS_out = Δ⟨K⟩ − S_rel follows from finite-mode density matrices, with no infinities subtracted.
- **A conformally coupled scalar is a counterexample.** It's traceless free matter, and with S = ⟨A⟩/4G + S_out a classical wave of it beats the vacuum. §8 of the paper knows this, but §7 and the abstract don't say it.
- **"The edge follows the wave as an operator" is a real assumption.** Drop it and the vacuum loses.
- **S_rel can be infinite for a state in the class.** The formula survives, with ΔS = −∞. The words "finite relative entropy" and "smooth two-point function" aren't interchangeable.

This isn't a breakthrough. It turns an argument into a theorem at leading order, for a definition of S that is itself an assumption. Nobody has checked my proof yet, so it needs a fresh referee.

## The six steps

| Step | Finding |
| --- | --- |
| 1. Smooth difference = sum of classical waves | **True, and provable.** The sum converges absolutely in every C^m norm. Constraints, gauge, all l and data that don't vanish at the edge are covered. |
| 2. Forms and operators | **Fine.** Only second moments enter, so non-Gaussian states and mean values are covered. Ordering changes both states by the same number. |
| 3. ΔS_out | **Provable** as a limit of finite differences. It lies in [−∞, ∞). |
| 4. The operator edge, ⟨A⟩ and ⟨V₄⟩ | **Nothing beyond Q**, given the definition. ⟨V₄⟩ is enough. |
| 5. Uniqueness | **True on the ball's algebra.** Lower semicontinuity extends the bound, not the formula. |
| 6. Fixed V₃ | **Consistent.** The same reasoning gives Theorem 2's gain. |

**Step 1, the edge.** Smooth on the closed ball is enough, because smooth data there can be extended past the edge. The constraints looked like the danger, since an extended tensor field needn't stay transverse. They aren't, because the field can be rebuilt from two unconstrained functions by an explicit formula. I proved that formula by hand for every l and checked it exactly for l = 2 to 5. Smooth only in the *open* ball isn't enough: the edge's shift uses the field and its slope at r = R.

**Step 1, the least you need.** For K and S_rel alone, it's enough that w = Σ c_j u_j⊗u_j with Σ|c_j|K(u_j) finite. Then the separate parts of the area may diverge, and only their total means anything.

**Step 4, in detail.**
- The first-order area is zero as an operator, because only l ≥ 2 waves exist and the background is round.
- The mean second-order metric, with l = 0 and 1, is inside Q already. Theorem 5 holds for any h₂ that solves the equations, so its choice can't matter.
- A mean second-order shift of the edge costs nothing, because the edge is stationary.
- ⟨A⟩ − c⟨V₄⟩ is linear, so fixing the mean of V₄ is exact. V₄ has no first-order part either, so its fluctuations only matter at higher order.

## The counterexamples

**1. A conformally coupled scalar.** Take φ ∝ r², φ̇ = 0. It's a classical wave, so S_out doesn't change. Then −ΔA/4G = 2π∫βT₀₀ with the traceless stress tensor, and that's K − (π/3)∮φ². In units of R²φ(R)², K = 36π²/35 and the edge term is 4π²/3. So ΔS = +32π²/105 without the Wald term, and −36π²/35 with it.

**2. An edge placed by averages.** Lemma 2 says that an edge at X from its stationary place has 𝓔 higher by μX²/f per unit solid angle. If the edge sits at its *mean* place in some gauge, ΔS gains the change in the variance of X. For weak noise of zero mean that's first order, and S_rel is second order. So the vacuum isn't even stationary.

**3. A smooth state with infinite S_rel.** This one shows a limit of the class, not a failure.
- On the ball each mode is thermal, so a little of its noise can be removed. Take away c·u⊗u, with u in a narrow band of modular frequency.
- Put it back as a random displacement of ±√c·u. The two-point function is again exactly the vacuum's, but the four-point function isn't.
- Do that for one u in every (l, m), with the same modular profile. The relative entropy per mode is the same number D > 0, so the total is infinite.

## Text to paste

I'd stand behind this. It replaces the paragraph **"The maximum."** in §7. It compiles with the paper's `style.tex`. It's long, so the proof could go in an appendix.

```latex
\textbf{The maximum.} Here $S=\av A/4G+\Sout$, with no other terms. ``The edge follows the wave as an operator'' means this. For a classical wave $u$, $\mathcal E_2(u)$ is a quadratic form in $u$, once the edge has moved to its stationary place $X[u]$ and $h_2$ has been solved for. In a quantum state we put the two-point function into that same form. So $X$ is averaged as $\av{XX}$, not as $\av X\av X$.

\emph{The class.} Take states $\rho$ of the ball's gauge-invariant algebra with finite second moments. Let $w$ be the two-point function of the linearised Weyl tensor (and of the photon field, if there is one) in $\rho$, minus the vacuum's. We ask that $w$ and all its derivatives extend continuously to the closed ball in both arguments. The state needn't be Gaussian, and the field may have a mean value, which is part of $w$. Every Hadamard state on a neighbourhood of the closed diamond is in the class.

\emph{The entropy.} $\Sout$ is infinite, so we use differences. Let $\mathfrak A_n$ run over the algebras of finitely many modes, smeared with smooth functions supported inside the ball. On each one $\rho$ and the vacuum are density matrices with finite entropy. We define $\Delta\Sout=\lim_n[S(\rho|_{\mathfrak A_n})-S(\mathrm{vac}|_{\mathfrak A_n})]$, and $\Srel$ as the limit of the finite relative entropies, which is Araki's when $\rho$ is a normal state.

\thm{Theorem \refstepcounter{thmc}\label{thm:max}\thethmc\ (the maximum).} \emph{Take free gravitons in $D=4$, with $\Lambda$ and $f$ as in Theorem~\ref{thm:main}, and also free photons if $\Lambda=0$. For every state in the class $\Delta\av K$ is finite, the limit $\Delta\Sout$ exists in $[-\infty,\infty)$, and}
\begin{equation}
\Delta\Sout=\Delta\av K-\Srel(\rho\,\|\,\mathrm{vac}).\label{sout}
\end{equation}
\emph{At equal $\av{V_4}$, with the edge following the wave as an operator, the order $G^0$ part of $\Delta S$ is}
\[
\Delta S=-\Srel(\rho\,\|\,\mathrm{vac})\le0,
\]
\emph{with equality only if $\rho$ is the vacuum on the ball's algebra.} \lab{PROVED, given Theorem~\ref{thm:main} and the definitions above; \new.}

\emph{Proof. (i) $w$ is a sum of products of classical waves.} The commutator is the same in both states, so $w$ is real and symmetric. A smooth transverse-traceless $E_{ij}$ on the ball is fixed by $a=x^ix^jE_{ij}$ and $b=x^ix^j(\mathrm{curl}\,E)_{ij}$, which have no $l=0,1$ part, and any smooth pair without $l=0,1$ occurs. To see that, let $\ell=x\times\nabla$ and, for a function $\Psi$,
\[
\mathsf T_{ij}[\Psi]=\ell_i\partial_j\chi+\ell_j\partial_i\chi-(x_i\ell_j+x_j\ell_i)\nabla^2\Psi,\qquad \chi=(2+r\partial_r)\Psi .
\]
$\mathsf T$ is transverse and traceless, $x^ix^j\mathsf T_{ij}=0$ and $x^j\mathsf T_{ij}=-\ell_i(\ell^2+2)\Psi$. So $x^ix^j(\mathrm{curl}\,\mathsf T)_{ij}=\ell^i(x^j\mathsf T_{ij})=-\lambda\mu\Psi$ on each $l$, because $\ell^2=-\lambda$. Hence $E=-\mathsf T[(\lambda\mu)^{-1}b]-\mathrm{curl}\,\mathsf T[(\lambda\mu)^{-1}a]$. Dividing by $\lambda\mu$ keeps functions with $l\ge2$ smooth, up to the edge too. So data on the closed ball are four free smooth functions, $a$ and $b$ for the electric and the magnetic part of the Weyl tensor. (For photons use $x\cdot E$ and $x\cdot B$ with $l\ge1$.)

Now $w$ is a smooth function of two points of the closed ball. Extend it smoothly past the edge in each argument, make it periodic in a box, expand it in a Fourier series and project out $l=0,1$. Pairing terms with $2(e\otimes e'+e'\otimes e)=(e+e')^{\otimes2}-(e-e')^{\otimes2}$ gives
\begin{equation}
w=\sum_jc_j\,u_j\otimes u_j,\qquad \sum_j|c_j|\,\|u_j\|_{C^m}^2<\infty\ \text{ for every }m,\label{nuclear}
\end{equation}
where the norm is that of the four functions and each $u_j$ is a real classical wave, smooth on a neighbourhood of the closed diamond. For $\Lambda\ne0$ use the conformal map to the flat diamond, under which the Weyl tensor of the wave is a massless spin-2 field.

\emph{(ii) The area.} The first-order term $\mathcal E_1[h]$ is zero as an operator, because $h$ has only $l\ge2$ and the background is round. A mean second-order shift of the edge costs nothing at this order, because the edge is stationary. The mean second-order metric, with its $l=0$ and $1$ parts, solves the linearised Einstein equation with a source quadratic in the wave, and $\mathcal E_1$ of it depends only on that source. A change of operator ordering adds the same number in both states. So $\Delta\av{\mathcal E}$ at order $G$ is $\sum_jc_j\,\mathcal E_2(u_j)$, and Theorem~\ref{thm:main} for each $u_j$ makes it $-4G\sum_jc_jK(u_j)=-4G\,\Delta\av K$. This converges, because $K(u)$, summed over all $l$, is at most a constant times $\|u\|_{C^1}^2$, and it doesn't depend on how $w$ was split. Photons add $-4GK$ of their own by~\eqref{matter}, because $T=0$. Since $\av{\mathcal E}=\av A-c\av{V_4}$ exactly, with $c$ a number, $\Delta\av A=\Delta\av{\mathcal E}$ at equal $\av{V_4}$. No condition on the fluctuations of $V_4$ is needed.

\emph{(iii) Classical waves on a finite algebra.} Let $K_n(u)$ be the relative entropy on $\mathfrak A_n$ between the vacuum displaced by $u$ and the vacuum. It's a positive quadratic form in $u$, and $\Delta\av{K_n}=\sum_jc_jK_n(u_j)$ for the finite modular Hamiltonian $K_n$. If $u$ is supported inside the ball, $K_n(u)$ increases to $K(u)$, because $K$ is the modular Hamiltonian and relative entropy is monotone and continuous along increasing algebras~\cite{lx}. If $u$ reaches the edge, multiply it by a cut-off $\chi_\delta$ that falls from 1 to 0 like a logarithm between the distances $\delta$ and $\delta^2$ from the edge. The weight $\beta$ vanishes there, so $K(u-\chi_\delta u)=O(1/|\ln\delta|)$. For fixed $n$, $u$ and $\chi_\delta u$ agree on $\mathfrak A_n$ once $\delta$ is small. So $K_n(u)\le K(u)$, and the triangle inequality for $\sqrt{K_n}$ gives $\sup_nK_n(u)=K(u)$. In particular $K$ needs no extra term at the edge. (For a massless scalar this is Corollary~5.6 of~\cite{lm}.)

\emph{(iv) The entropy.} On $\mathfrak A_n$ everything is finite, and $S(\rho|_{\mathfrak A_n})-S(\mathrm{vac}|_{\mathfrak A_n})=\Delta\av{K_n}-\Srel^{(n)}$ is an identity for density matrices. It holds for non-Gaussian $\rho$ too, because $K_n$ is quadratic and only sees second moments. By (iii) and dominated convergence in~\eqref{nuclear}, $\Delta\av{K_n}\to\Delta\av K$. $\Srel^{(n)}$ increases to $\Srel\in[0,\infty]$. That's~\eqref{sout}. Adding (ii) gives $\Delta S=-\Srel$. If $\Srel=0$, then $\rho$ and the vacuum agree on every $\mathfrak A_n$, and so on the ball.\done

\textbf{What the theorem doesn't say.}
\begin{itemize}
\item \textbf{Wider states.} If states $\rho_j$ in the class tend to any state $\rho$ in the sense of expectation values, then $\limsup\Delta S(\rho_j)\le-\Srel(\rho\,\|\,\mathrm{vac})$, because relative entropy is lower semicontinuous~\cite{hs}. So no limit of such states beats the vacuum. For a state that's singular at the edge the area and $\Sout$ needn't change by finite amounts separately, and $-\Srel$ is then a definition, not a result.
\item \textbf{$\Srel$ can be infinite in the class.} A state can have exactly the vacuum's two-point function and differ from it in the four-point function of infinitely many modes. Then $\Delta\av A=0$ and $\Delta S=-\infty$.
\item \textbf{Not every traceless field.} For a conformally coupled scalar the vacuum's $K$ and $2\pi\int\beta T_{00}$ differ by $\frac\pi3\oint\varphi^2$ over the edge. Without the Wald term $-\frac\pi3\oint\varphi^2$ in $S$, the classical wave $\varphi\propto r^2$, $\dot\varphi=0$ beats the vacuum, by $\frac{32\pi^2}{105}R^2\varphi(R)^2$. With it, $\Delta S=-\Srel$ again.
\item \textbf{The operator edge is needed.} If the edge sits at its average place in some gauge, $\Delta S$ gains $\frac{1}{4Gf}\int\sum_l\mu\,\Delta\bigl(\av{X_l^2}-\av{X_l}^2\bigr)\D\Omega$, by Lemma~2. For a state of zero mean this is first order in a small change of state and $\Srel$ is second order, so some state then beats the vacuum.
\end{itemize}
States that match the vacuum inside the ball and differ outside tie with it. The same steps with Theorem~\ref{thm:mis} in place of Theorem~\ref{thm:main} give $\Delta S=-\Srel-\Delta\av{Q-K}$ at fixed $V_3$, which is~\eqref{dS}. For a squeeze inside the ball $\Delta\Sout=0$, so $\Delta S=-\Delta\av Q$ there, as in Theorem~\ref{thm:sq}.
```

Two new references:

```latex
\bibitem{lx} R. Longo and F. Xu, ``Relative entropy in CFT'' (2017), \arx{1712.07283}, Theorem 2.2.
\bibitem{hs} S. Hollands and K. Sanders, ``Entanglement measures and their properties in quantum field theory'' (2017), \arx{1702.04924}, properties (h1), (h2) and (h6) of relative entropy.
```

**Other places that must change with it**

- **Abstract.** After "So at leading order", use: "$\Delta S=-\Srel\le0$ for every state that differs smoothly from the vacuum, if the edge follows the wave as an operator. The vacuum (the conformal vacuum if $\Lambda\neq0$) is then the only maximum among them, as a state of the ball. In flat space this includes free photons."
- **"Traceless free matter"** in the abstract, §7 and the README should be "free photons", or carry the Wald-term exception. The first-order statement below eq. (10) is right as it stands. Massless free fermions should work the same way, but I haven't written that proof.
- **§3, after eq. (2).** Point to the new theorem for what ΔS_out means.
- **§8, "The edge must follow the wave as an operator".** This is now part of the theorem's definition. A definition of the edge operator beyond this order is still missing.

## Numerical checks

[Script](referee-2-maximum-checks.py). It uses one l = 2 channel on a radial lattice, starting from the global vacuum, so it doesn't assume K. It takes about 15 seconds.

| Check | Result |
| --- | --- |
| ΔS_out/Δ⟨K⟩ for weak noise in a wave with φ(R) ≠ 0 | 1.0000 for field and momentum at 320 sites, so K has no edge term |
| The same at finite strength (c = 1) | 0.4628 and 0.8302, the same at 160 and 320 sites, so S_rel is finite and cut-off free there |
| 60 random squeezes reaching across the edge, fixed V₄ | ΔS is negative every time, from −43 to −10⁻⁹, although Δ⟨K⟩ and ΔS_out take both signs |
| 4, 8 and 16 modes inside the ball | S_rel,n rises: 0.1006, 0.1134, 0.1188, towards 0.1213 for the whole ball |
| Theorem 2's formula against −Δ⟨Q⟩ on the lattice | +0.005646 for both at ε = −0.02, with ΔS_out = 0. The same squeeze *loses* 0.0053 at fixed V₄ |
| Largest gain at fixed V₃, S_rel(vac‖thermal state of Q) | 4.46 up to l = 200. The paper says about 4.5 |

For finitely many l at fixed V₃, ΔS = −S_rel(ρ‖τ) + S_rel(vac‖τ), where τ is the thermal state of Q. So the framework says exactly which state wins there, and by how much.

The test is sensitive. My first version used the wrong radial form of K, which leaves out (π/R)∫φ². It gave ΔS > 0 at once.

## What's weak

- **S = ⟨A⟩/4G + S_out is an assumption.** So is having no extra term for the area's fluctuations or for edge modes.
- **The operator edge is a definition.** It says how to average, at second order. It isn't derived from a construction of the edge in quantum gravity, and the vacuum's own ⟨XX⟩ diverges when summed over l.
- **"At order G⁰" means the state is fixed first and then G → 0.** Nothing bounds the next term, and it needs three-point functions, which this class doesn't control. "+O(√G)" should go.
- **It rests on Theorem 5 and on K being the modular Hamiltonian** for waves supported inside the ball. I took both as given.
- **Λ ≠ 0 is less explicit.** I used the conformal map for the waves and didn't write out the metric for each one.
- **Not covered:** states that are singular at the edge, such as a vacuum of the diamond alone; whether the formula, not only the bound, extends to them; and interacting matter.
- **The numerics cover one l at a time**, mostly l = 2. The sum over l is covered only by the proof.

**What I opened:** Longo and Xu (Theorem 2.2), Hollands and Sanders (list h1 to h7), Longo and Morsella (Corollaries 5.5 and 5.6, which give the scalar version of step iii, including waves that reach the edge) and Longo, [1901.02366](https://arxiv.org/abs/1901.02366) (Theorem 5.4, the same for a wedge). I didn't search for an earlier version of the theorem. Someone should before it's called ours.
