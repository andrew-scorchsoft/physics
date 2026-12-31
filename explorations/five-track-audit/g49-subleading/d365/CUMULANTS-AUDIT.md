# Independent check of saturated-source cumulants and the same-top geodesic

For the leading SWY radial source in fixed Einstein separation variables, the dimensionless $X,Z$ are independent gamma variables of shapes $a=7/2,b=3$ (see TOP-SOURCE derivation). The cutoff-free density at fixed original variables has the form $y^{-k}\exp(-X-Z)$ with $y\partial_y X=-X$, $y\partial_y Z=-Z/2$. For a charge-one coefficient factor $q$ held fixed under the anti-chiral derivative define
$$
M=X+Z/2-k.
$$
The direct contact in the double operator $(D^2+D)/4$, with $D=y\partial_y$, is $(-k+Z/4)/4$ and the product of the two marks is $M^2/4$. Their individual means at $a=7/2,b=3,k=5$ are $-17/16,+17/16$. Both are required; neither separately vanishes. More generally, independent gamma moments yield
$$
\langle M^2-k+Z/4\rangle =
(a+b/2-k)^2+(a+b/2-k).
$$
For $k=a+b/2+r$ the sum is $r(r-1)$, giving the D364 differential operator on a regular contribution of scaling $y^{-r}$. This makes it clear why the leading equalities cannot by themselves cancel an unknown relative square-root insertion at $r=1/2$.

Independent symbolic check of the complex same-top geodesic with $\tau$ fixed and $\bar\tau(T)=\tau_0-2iy_0/(1-i b_\kappa T/\sqrt 2)$ yields $g(T)=g_0(1-i b_\kappa T/\sqrt 2)$ exactly, for $b_\kappa=\sqrt 2\kappa_{10}$. Its squared canonical derivative on $g^r$ is $-b_\kappa^2 r(r-1)g^r/2$. This is the canonical background variation, not an assertion that a particular finite hard disk/regulator split already computes that variation.

See [check_cumulants.py](check_cumulants.py), all exact symbolic assertions passed. Independent check of the algebra and regular density hypotheses, not a new physical half-order conclusion.
