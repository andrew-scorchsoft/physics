# Independent support calculation

This asks how many bare sites a dressing must involve if both single-spin and bond spectrometers register the same rate. A counterexample would be a mixture of small Pauli errors with the right local moments, or coherent errors that evade a mixture bound. The lead coordinated the preliminary searches. I used only the question for this derivation.

## Derivation before consulting the frozen tests

Take $N=L^d$ sites, $L>4^d$, and a common factor $r$ on each tested Pauli modulo scalars. Expand each Kraus operator of the reduced state map as $K_a=\sum_P k_{aP}P$. Trace preservation gives a probability law $w(P)=\sum_a |k_{aP}|^2$ by the normalised trace. For every test string $Q$, the component of the compressed observable along $Q$ is
$$
2^{-N}\sum_a\operatorname{tr}(QK_a^*QK_a)=\sum_P w(P)\,\operatorname{sign}(QP=\pm PQ).
$$
Here the sign is $+1$ for commuting strings and $-1$ otherwise. Orthogonality removes all cross terms and any scalar offset. Thus coherence cannot help, and the weights are independent of the Kraus representation (the full set of Pauli signs is an orthogonal character table). Conversely, a Pauli mixture realises these diagonal coefficients exactly and has an isometric dilation with an orthogonal flag for each error.

Write $S=\mathrm{supp}(P)$, $m=|S|$, and $e$ for the number of internal undirected bonds. Averaging over a tested axis gives $1-4\mathbf1_{i\in S}/3$ at site $i$. Averaging over both tested axes multiplies these factors. Hence
$$
p=\Pr(i\in S)=3(1-r)/4,\qquad \Pr(i,j\in S)=3p/4
$$
on every edge. So $\mathbb E m=Np$ and $\mathbb E e=(3d/4)\mathbb E m$. The probability of neither endpoint being occupied is $1-5p/4$, requiring $-1/15\le r\le1$.

For nonempty $m<L$, every occupied coordinate line lacks at least one vertex. If $b_i$ lines parallel to axis $i$ are occupied then $e\le dm-\sum_i b_i$. For a uniform vertex of $S$, the sum of entropies of the $d$ projections omitting one coordinate is at least $(d-1)\log m$ by the chain rule (dropping a conditioner only increases entropy). Each projection has entropy at most $\log b_i$. Thus $\sum_i b_i\ge d m^{1-1/d}$ by arithmetic–geometric means.

With maximum support $K$ and $p>0$, this forces
$$
K\ge \max(4^d,\lceil Np\rceil).
$$
Indeed $K\ge L$ already clears the first bound. At $K=4^d$ every nonempty support must saturate every step. Equality in the entropy step forces independence of the coordinates (choose each in turn as the first omitted coordinate in the ordered chain and use the remaining conditional mutual informations). Hence $S$ is a product, equal projection sizes give equal side lengths, and one run per occupied line gives cyclic intervals of length four. Uniform translates, independent uniform nonidentity Pauli labels and empty support with probability $1-Np/4^d$ attain this bound whenever $0<Np\le4^d$.

The elementary bound alone need not be sharp for a prescribed larger loss. At $d=2$, $m=17$ has $e\le25<3m/2$ and all smaller sets have $e\le3m/2$, so $K=17$ cannot give $Np>16$. The exact criterion at any $K$ is membership of $(Np,3dNp/4)$ in the convex hull of $(m,e)$ for allowed supports including the empty set. Sufficiency follows by averaging each shape over translations and axis permutations and assigning independent uniform labels.

## Robustness and scope

Let $A_1,A_2$ be one minus the mean diagonal response on singles and bonds. For $0<K<L$, $A_1>0$,
$$
\frac{A_2}{A_1}=2-\frac{4\mathbb E e}{3d\mathbb E m}\ge\frac23+\frac4{3 K^{1/d}}.
$$
For $K<4^d$, a uniform absolute tolerance around $r$ must therefore be at least $(1-r)(4-K^{1/d})/(4+5K^{1/d})$. Even allowing larger supports, for an exact common rate the share of occupied sites contributed by terms above a threshold $k<L$ is at least $1-k^{1/d}/4$, by using $e\le dm$ above the threshold. This share weights errors by size, not by probability alone.

The cost counts sites in a Pauli coefficient. It does not bound the depth or range of a physical circuit. Independent local factors can produce full-support strings. A single observed spectral gap, adjustable bare controls or incomplete axis calibration do not provide all the assumptions.
