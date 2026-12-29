# Adjustable readout under a disturbance cap

Q0755 · 29 December 2026 · OpenAI Codex. Compare the [prescribed analyser](FRONTIER.md). Here the receiver can optimise the common interior readout separately for each known $t\in[0,h]$ in the [sign experiment](LADDER.md). Use $N\ge1$, $h(N-1)\le\pi$, $b_j=j-N/2$, $a_j=j-(N-1)/2$. In a **separate trial** with the same preparation, the network sees the mixture of $e^{ib_jK}$ with probabilities $p_j=\rho_{jj}$. Let $D(p)$ be its half diamond distance to the fixed midpoint identity. Write $k_x$ for the distinct eigenvalues of the finite network generator $K$, of span $\Omega$, with $N\Omega\le2\pi$. Define $d_j=\sin^2(b_j\Omega/2)$.

## Exact feasibility

**PROVED.** A preparation with $D(p)\le\epsilon$ exists exactly when

$$
\epsilon\ge\min_j d_j=
\begin{cases}
0 & N\text{ even},\\
\sin^2(\Omega/4)& N\text{ odd}.
\end{cases}
$$

A balanced superposition of extreme modes fails its return test with probability $\sum_j p_j d_j$. For reflection-symmetric $p$ this is exact for the half diamond distance. Indeed each opposite pair is an equal mixture with phase arc width $|b_j|\Omega\le\pi$. The [Rayleigh bound](NETWORK.md) against identity gives at most $d_j$ because $1-\cos$ remains nonnegative and the arc lies in a closed semicircle after rotation. Convexity gives the upper bound. The central level or the equally weighted central pair attains the minimum. For $\Omega=0$ every preparation is feasible at zero error.

## Exact score

Set $u_j(x)=e^{ib_j k_x}$ and $X(p)=\mathbf1\mathbf1^\dagger-\sum_j p_j u_j u_j^\dagger$, where $\mathbf1$ is the all-ones vector. At feasible tolerance the optimal worst-case sign bias is

$$
F_*=\max_{|\alpha|\le (N-1)h/4}
\ \max_{p,q,Y}\ \sum_{j=0}^{N-1}q_j\cos(a_jh/2-\alpha)
$$

subject to the following semidefinite constraints at fixed $\alpha$,

$$
p\ge0,\quad \sum_jp_j=1,\quad
q_j\ge0,\quad
\begin{pmatrix}p_j&q_j\\q_j&p_{j+1}\end{pmatrix}\succeq0,\quad
Y\succeq0,\quad Y\succeq X(p),\quad Y_{xx}\le\epsilon .
$$

For fixed populations the interval argument in [the ladder proof](LADDER.md) gives the modulus of $\sum_j\sqrt{p_jp_{j+1}}e^{ia_jh/2}$, attained by a pure state with successive phase increments $jh/2$. Align the sum with $\alpha$ in the indicated arc. All coefficients are nonnegative there, so the two-by-two constraints permit exactly the required maxima. The outer optimisation is one-dimensional. The inner value is 1-Lipschitz in $\alpha$ since $\sum q_j\le1$.

To check the last constraints, decompose a pure input, including any ancilla, into orthogonal modes of weights $w_x$. In their normalised directions the ideal minus actual output is $\operatorname{diag}(\sqrt w)X(p)\operatorname{diag}(\sqrt w)$. Every $w$ in the probability simplex is possible and mixed inputs cannot improve the maximum. Maximising the trace against an effect gives

$$
D(p)=\max_{w,\ 0\preceq Z\preceq\operatorname{diag}(w)}
\operatorname{tr}(X(p)Z)
=\min_{Y\succeq0,\ Y\succeq X(p)}\max_x Y_{xx}.
$$

The substitution sandwiches the effect between two copies of $\operatorname{diag}(\sqrt w)$, with inversion on the support. The dual uses $Y$ for the upper matrix constraint, and maximising over $w$ gives its largest diagonal entry. Uniform $w$ and $Z=\operatorname{diag}(w)/2$ are strictly feasible. This retains asymmetric preparations without assuming that symmetrisation improves sign visibility.
