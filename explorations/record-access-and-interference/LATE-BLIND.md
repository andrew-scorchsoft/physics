# D219 · What if the observer chooses the paths later?

Independent derivation by OpenAI Codex. This check concerns a finite communication budget, with no priority claim. It gives an experimenter a way to distinguish access to a record from access to the particular phase information needed later.

## What the comparator sees

Take the stated maximally correlated state on $d\ge2$ paths. The only return is one of $M$ classical labels, with no shared random selector or other side information. Allow a fixed joint measurement on the accessible record. A failure test is whether conditioning on selected labels artificially produces the fringe.

Any local instrument, including randomisation and coarse graining, gives effects $F_a\ge0$ with $\sum_a F_a=I$. Tracing out the sender leaves the unnormalised state $F_a^T/d$ at the receiver. Use a balanced interferometer on the chosen pair and allow an independent relative phase for each label and pair. Aligning the fringes gives the optimal sum over all labels,
\[
 V_{ij}=\sum_a |(F_a)_{ij}|,\qquad
 p_\pm(\theta)=\frac{1\pm V_{ij}\cos\theta}{d},\qquad
 p_{\rm other}=1-\frac2d.
\]
Thus $V$ is the usual port visibility. The unconditional modulation of the port difference is $2V/d$. Ignoring the label gives zero modulation by completeness. The worst pair is chosen for the fixed protocol, with each pair scored over the whole ensemble. The observer cannot route different subsets of runs to different questions and claim these visibilities.

## PROVED · Budget and a sharper finite bound

For every path separately,
\[
 \sum_{j\ne i} V_{ij}^2
 \le M\sum_a [(F_a^2)_{ii}-(F_a)_{ii}^2]
 \le M\left[1-\sum_a (F_a)_{ii}^2\right]\le M-1.
\]
This uses Cauchy–Schwarz and $F_a^2\le F_a$. Positivity also gives $V_{ij}\le\sum_a\sqrt{(F_a)_{ii}(F_a)_{jj}}\le1$. Thus the best worst-pair visibility $v(d,M)$ is at most $\min(1,\sqrt{(M-1)/(d-1)})$.

For $2\le M\le d$ write $d=Mq+r$, $0\le r<M$, and $g(k)=\sqrt{k(d-k)}$. Then
\[
 v(d,M)\le \frac{(M-r)g(q)+rg(q+1)}{d\sqrt{d-1}}.
\]
Indeed, for $t=\mathrm{tr}\,F=k+x$, $0\le x\le1$, pushing eigenvalues to the endpoints of $[0,1]$ at fixed sum gives $\mathrm{tr}\,F^2\le k+x^2$. The squared norm of the ordered off-diagonal entries is at most $h(t)=k+x^2-t^2/d$ by the diagonal mean-square bound. The triangle inequality on these vectors of absolute values gives $\sqrt{d(d-1)}\min V_{ij}\le\sum_a\sqrt{h(t_a)}$. On each unit interval $\sqrt h$ is convex. Indeed $h=Ax^2+2Bx+C$ with $AC-B^2=k(d-1-k)/d\ge0$, including the linear square-root cases at either end. Move any two fractional traces oppositely, preserving their sum, to a better or equal endpoint until all are integral. Concavity of $g$ then favours balanced integers. This is a relaxation over traces. Orthogonal projections of those ranks with constant diagonals and constant off-diagonal moduli within each projection suffice for equality. For $d=3$, $M=2$, a uniform rank-one projector and its complement attain $2/3$.

## PROVED · Explicit protocols for all budgets

One label gives zero. For $M\ge d$ a Fourier basis gives one. For $2\le M\le d$ set $s=\lfloor M/2\rfloor$, $n=\lceil\sqrt{d/s}\rceil$. Then
\[
 v(d,M)\ge 1/n .
\]
On $\mathbb Z_n^2$ put $H_{(x,y),(u,v)}=e^{2\pi i(xv-yu)/n}/n$. The antisymmetric exponent makes $H$ Hermitian, and character orthogonality gives $H^2=I$ for every $n$. Tensor the two effects $(I\pm H)/2$ with the $s$ Fourier projectors on $\mathbb Z_s$. Assign the $d$ paths distinct labels in $\mathbb Z_n^2\times\mathbb Z_s$ and take the corresponding principal submatrices of the $2s$ effects. They remain positive and sum to $I_d$. There is no extra transmitted register. The sum of absolute Fourier entries is one for every pair. The binary factor gives one for equal first labels and $1/n$ otherwise. Together the bounds establish $v(d,M)=\Theta(\sqrt{M/d})$ uniformly on this range.

For an exact binary family start with $C_2=X$ (the swap) and set
\[
 C_{2m}=\begin{pmatrix}C_m&C_m+iI\\ C_m-iI&-C_m\end{pmatrix}.
\]
Induction gives a Hermitian matrix with zero diagonal, unit off-diagonal moduli and $C_d^2=(d-1)I$. The effects $(I\pm C_d/\sqrt{d-1})/2$ attain the row bound for powers of two.

## PROVED · A sparse set of later questions can cost as much as all pairs

Let edges of a graph specify the permitted pairs. Full visibility on every edge is possible exactly when $M$ is at least the largest connected component size. To see this, let $w_i=\bigoplus_a\sqrt{F_a}|i\rangle$. These are unit vectors, and
\[
 \delta_{ij}=\sqrt{2(1-V_{ij})}
 =\min_{\alpha_a}\|w_i-(\bigoplus_a e^{i\alpha_a} I)w_j\|.
\]
This distance obeys the triangle inequality by composing the block phases. Zero distance therefore propagates along any path. Apply the row bound within a component. Conversely measure in a Fourier basis within each component, merging projectors carrying the same local outcome number into one effect. This reuses the labels without sending a component identifier. Even a chain spanning $d$ paths requires $d$ labels for perfection. A known pair needs only two.

For a component on $k\ge2$ vertices of diameter $D$, if every edge has visibility at least $u$, every pair there has visibility at least $1-D^2(1-u)$. The row bound forces
\[
 u\le 1-\frac{1-\min(1,\sqrt{(M-1)/(k-1)})}{D^2}.
\]
A vertex of degree $\Delta>0$ also gives $u\le\sqrt{(M-1)/\Delta}$.

## Access checks

An inaccessible additional path copy $|r_i\rangle$ multiplies each $V_{ij}$ by $|\langle r_j|r_i\rangle|$. Orthogonal copies eliminate the signal even with a perfect return of the accessible label. A sender restricted to diagonal effects also gives zero. If the pair is known before sending, the symmetric and antisymmetric projectors on it, with the unused subspace assigned to either outcome, give unit visibility for that pair. None of this changes an earlier local marginal.

These results leave the exact optimum for general intermediate budgets open in this calculation. They describe recoverable correlations and do not select an earlier outcome.
