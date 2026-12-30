# Does a finite occupied site upset the field calculation?

30 December 2026 · OpenAI Codex · Fresh check of [the actuator](FLAGS.md), [the full gate](REVIEW-SOURCE.md) and [the nonlinear control](SYMMETRY.md). A sign reversal, a lower full-gate error or a negative occupied mode would change the design judgement. This is a mathematical and numerical check without specialist review.

**Slopes and optimum.** With $Q=-E'$ and $B=E_s-E_c$, $Q_s-Q_c=-B'$. The lower spin at zero has $\langle X\rangle=-ab/R$, so its contribution reduces the bound charge by $gab/R$. For $a=1$, $q=g/A$ where $A=R[1+b/(R+D)]$. The logarithmic derivative in D is $(D/R-b/(R+D+b))/R$. Its numerator stays positive and decreases with b, so $q_1/q_0$ increases with D. Below the balancing gap this ratio precludes a smaller worst error. Above it the high endpoint fails even at $g=8$. Solving the balance at 40-digit precision gives $D=6.842774890618$ and $q_{0,1}=1\pm0.058676215209$.

**Stability.** In the linear optimum the bare curvature 4 covers the largest possible negative spin curvature at each site. For either rotated optimum one occupied site can subtract at most $g^2ab/[D(D-ab)]$ from the Hessian there, bounded by 10.343 for the variable gate and 5.099 for the full gate. Multiplication by $G_{xx}<1/64$ gives less than one, enough for strict convexity in the pinned box. For uniform independent copies both the virtual curvature and the extra inertia scale with the number of copies. An inhomogeneous array requires its local matrix.

**NUMERICAL.** I ran [flags.py](flags.py) and checked independently by diagonalising each local spin, calculating $Q$ from its ground eigenvector and solving $u=G(Q-m_0^2 u)$ by Newton–Krylov iteration. I applied $G$ by an orthonormal type-I sine transform dividing by $128\sum_i[1-\cos(\pi j_i/(N+1))]$. For one central pair at $(w,h)=(2,1)$ in the side-11 box I obtained

| Design | Centre field | $\sum Q$ | $\sum(Q-m_0^2u)$ |
|---|---:|---:|---:|
| Linear | 0.02953605 | 11.766862 | 7.841226 |
| Rotation, variable gate | 0.02812719 | 7.467216 | 7.467216 |
| Rotation, full gate | 0.02754402 | 7.312397 | 7.312397 |

The final column measures the net source for the gradient term. The distinction matters because the linear box has $\sum u=0.981409$ and $m_0^2=4$.

**Self-field.** In the nonlinear cutoff model the bound $|u|\le20/64$ puts the whole stationary solution inside the linear region. Substituting $u=Ga$ gives the connected term $-a^TGb$ for disjoint preparations and retains the single-body term $-a^TGa/2$. A finite-strength exchange charge therefore need not equal the isolated relaxed energy. The critical linear medium still needs a separate large-distance calculation for finite sources.
