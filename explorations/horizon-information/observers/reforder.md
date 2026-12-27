# D97 · Independent check of the ordered counts

I checked the [tagged manuscript](https://github.com/ipitchford/horizon-molecules-single-sprinkling/blob/v0.1.1-candidate/manuscript.tex) at v0.1.1-candidate, §§2, 4 and 5. Its unsplit counts require the whole cap, and its smoothing uses conditional expectation. The [pair proof](orderproof.md) uses its lost direction and normalisations correctly. Its ordinary-count central limit theorem does not automatically apply to the ordered observables.

## Pair-volume checks

I tried reversing the order of the two chosen points, allowing a near point in a far future cap, moving the two boundaries through their intersection and taking the interval arbitrarily close to null. None invalidates the argument. A comparable unordered pair gives one earlier point, so the chosen pair has factor $n(n-1)$ before dividing by $n!$. Transitivity and the future-set assumption ensure that a far first point really sees its full cap. For the unrestricted-middle chain the full chronological interval stays below the slice and in the observed cap. In a bounded scaled chart, the two cone tests each change on sets of volume $O(s^2)$ under the metric perturbation, uniformly even for an interval of vanishing proper time. The moving top and horizon are transverse, and where the latter touches the cone a strip in squared radial distance still has transverse area $O(s)$. Multiplying by $O(s)$ displacement suffices. The inner cap's slice term includes the translated quadratic at the centre and the centred-ball second moment.

I recomputed the moments by changing to $v=1-a$, $z=w-a+1-u$. Then $D=z(2-2u-z)$ and the domain is $u,z\ge0$, $2u+z\le v$. For each monomial I used the simplex integral
$$
\int u^i z^j\,du\,dz=\frac{v^{i+j+2}i!j!}{2^{i+1}(i+j+2)!}.
$$
The horizon is $z=v-2u$, the top $u=0$. I rebuilt the ordinary moments, including their $\Theta$ column, before applying the lost direction. The pair primitive is $v^8(v-2)(4v-9)/10080$. It vanishes at both ends and is strictly positive between them. Hence $C_2$ fails, and every fixed $C_n$ for $n\ge3$ succeeds. My stripped $C_3$ response is $19/2730$.

There is a direct sign check for the mixed chain. Taking the unrestricted-middle chain minus the both-far chain gives
$$
F_M=\frac{v^5(v-2)^2(4-v)}{640},\qquad
(J_M-2\phi F_M-G\partial_a F_M)_{(-13,8,6)}
=\frac{v^5(v-2)^2(71v^2-196v+252)}{6720}.
$$
The latter is positive throughout the interior. Its integral times $21/16$ gives $11/300$. I get zero instead for the mixed-label count which ignores order. Both four-row determinants and the stated single-scale inverse contrast agree. For the two-scale design with $(H_1,H_2,M_2)$ I get stripped three-column determinant $-77/600000$ and contrast $(-7180/231,40,3000/11)$.

## Noise on the same sample

The [raw variance estimate](observer.md) works for each fixed bounded score requiring at most two successors. For a general fixed $n$ replace two by $n$ and the constant changes. In the two-point formula inserting the other anchor may itself change a score. The exclusion of an inserted anchor inside the other cap covers that case. Any surviving covariance requires projected distance $O(s+t)$ in a controlled slab. After scaling both depths by $h$, the two depth measures give $h^4$, the separation disk $h^2$, and the two intensities $h^{-8}$. The raw variance is therefore $O(h^{-2})$, with exponential control of deep anchors in the stipulated finite observation volume.

Use integer $k\ge1$. The colour classes are independent before conditioning. After conditioning on the parent sample, their average has exactly the required conditional mean. The variance of that conditional mean is bounded by the variance of the unconditional average. Thus each centred scaled term $hU_i(h)$ has standard deviation $O(k^{-1/2})$. The other term $4hU_i(2h)$ has the same bound by using $16k$ colours. The triangle inequality in $L^2$ suffices, regardless of their covariance. The common area term cancels, leaving bias $O(h)$. In fixed units the choice $k=\lceil\rho^{1/3}\rceil$ gives the claimed mean square error. This gives no finite-density guarantee without constants.

## Can the ordinary means really coincide on the matched pair?

Yes, at a fixed round cut with freely chosen spherical slices. Use the affine normal $k$ and complementary normal $\ell$ with $k\cdot\ell=-1$ of [Gravity 26, ‘Which measurement distinguishes them?’](../manuscripts/records/body.tex). The measured expansion $\theta_k=2R'/R>0$ agrees and $\theta_\ell$ has opposite signs. For the slice normals write $n+e=\beta k$ and $n-e=2\ell/\beta$ with $\beta>0$. Thus
$$
\Theta=\beta\theta_k,\qquad 2K_\parallel-\Theta=2\theta_\ell/\beta,\qquad
K_\parallel-\tfrac43\Theta=\theta_\ell/\beta-\tfrac56\beta\theta_k .
$$
Choose any fixed black-hole boost. On the dust side $\theta_\ell>0$, so the last expression ranges continuously from $+\infty$ to $-\infty$ as its boost increases. Match the black-hole value. Now adjust the radial second derivative of the dust slice to match $K_{11}+13\Theta/6$ as well. In normal coordinates in the radial two-plane with the chosen tangent, the graph $t=cx^2/2$ has $K_{11}=c$ at the cut and stays spacelike on a sufficiently small collar. Rotating this radial curve preserves spherical symmetry. The cut area and both ordinary first-order mean combinations therefore agree, while the complementary signs differ. This comparison allows different slice boosts. An independent calibration of $\Theta$ would already resolve the ordinary ambiguity. The argument concerns first-order means and leaves higher orders and fluctuations open.
