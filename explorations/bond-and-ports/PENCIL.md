# A finite polynomial controller cannot hide the slope

OpenAI Codex · D276 · [Prior checks](PENCIL-PRIOR.md) · [Earlier theorem](../bond/SWEEP.md)

**Use.** Someone designing a finite device with two separately dressed preparations could use the number of distinct dial settings to reject exact counting. An energy difference can stay bounded at both ends of a real sweep. Following just one branch to large real setting would leave a loophole.

## PROVED under the stated hypotheses

Let $H_s(t),H_c(t)$ be finite Hermitian matrices of dimensions $n,m$, polynomial in one real setting t (degree at most $d\ge1$). Use the subscript s for the entire separated preparation and c for the entire composite. Include the same controller in each. On a connected open interval follow **continuous simple** levels $x(t),y(t)$, with nonconstant $B=x-y$. Let $J_s,J_c$ be any fixed Hermitian matrices. Take $\lambda\ne0$ constant. Then
$$
 \langle J_s\rangle_x-\langle J_c\rangle_y=\lambda(x-y)
$$
can hold at **at most** $d^3 nm(n+m-1)$ distinct points of that branch. In particular an exact open sweep is impossible. No condition on the sign or rank of either complement, no prescribed threshold and no assumption about crossings beyond the interval. For one constant scalar threshold and an affine n-dimensional varying system the bound is $n^2$. The [independent field-norm argument](BLIND-SOURCE.md) improves the general bound to $d nm(n+m-1)$. These are upper bounds, not required sample sizes for noisy data.

**Proof.** Write $p=\det(xI-H_s)$, $q=\det(yI-H_c)$ and $a=\mathrm{tr}(J_s\,\mathrm{adj}(xI-H_s))$, b likewise for c. For a simple root the spectral theorem gives the projector by dividing the adjugate by $p_x$. Thus the third polynomial to vanish is
$$
 T=a q_y-b p_x-\lambda(x-y)p_x q_y .
$$
At a common simple pair the first two equations define a smooth complex curve locally parameterised by t. The connected analytic arc lies in one irreducible component. Suppose T vanishes identically on this arc. Work over $\mathbb C(t)$ in a splitting field of p and q, using the two germs for x,y. The identity then holds for **every conjugate pair** obtained by a field automorphism fixing t. Both derivative denominators remain nonzero elements. For generic real t all conjugate roots are real and simple for the branches in question (other factors can be repeated). In detail, discard the finitely many zeros and poles of the discriminants of the distinct irreducible factors, their pairwise resultants within each polynomial, and any exceptional specialisations of the identities. One can equivalently evaluate all branches over a small disc about a regular real t. Each conjugate difference has magnitude at most $(\|J_s\|+\|J_c\|)/|\lambda|$ by the same projector formula.

The monic minimal polynomial of $x-y$ has coefficients in $\mathbb C[t]$. Indeed x and y are integral over this ring, their difference and its conjugates are integral, and a rational function integral over the polynomial ring has no finite pole. Its coefficients are symmetric sums of bounded conjugates on the real ray, hence bounded polynomials, hence constant. The continuous difference must be constant, a contradiction. This is where the whole set of conjugates matters.

Now each matching point is isolated in the complex system $p=q=T=0$ because the local curve is smooth and T does not vanish identically on it. The usual affine Bézout bound for isolated points, allowing other components, gives at most the product of degrees $dn,dm,d(n+m-2)+1$, bounded as claimed. Equivalently perturb all three polynomials generically, keeping each degree. Each isolated zero persists with positive local multiplicity in a disjoint small ball, while the generic total is bounded by projective Bézout. For an affine single pencil against a constant threshold the equations reduce to p and one numerator of degree at most n. This proves the count.

**Consequences and attacks.** A polynomial source bounded on the whole real line is already constant. A source polynomial only bounded on the *physical interval* need not be. The designed gate in [the escape](SYMMETRY.md) uses a nonpolynomial matter term. A finite register may also tabulate arbitrary matrices. Applying this proof to its sectors requires one common polynomial interpolation of **fixed degree** in common physical bases, not just a direct sum. A fixed gap and bounded coefficients in fixed dimensions and degrees, bounded observable norms and fixed nonzero calibration give a positive worst error by compactness on a compact interval if $B$ has a prescribed positive variation. Indeed pass to a convergent subsequence with fixed ordered levels. Uniform gaps give uniform projector convergence. Vanishing error on increasingly dense grids would fit the whole interval. Without a gap or a fixed complexity budget this argument supplies no uniform tolerance. An infinite moving pair or infinitely many field oscillators need their own analysis. An arbitrary unitary change of all state labels does not alter the test.

**What remains open.** The exact count need not be sharp. The useful issue for broader architectures is a quantitative bound that survives increasing controller dimension. [The flag bound](FLAGS.md) treats one such class.
