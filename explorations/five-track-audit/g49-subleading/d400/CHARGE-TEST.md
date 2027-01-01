# D400 — finite prime-charge tests for a bounded Laurent shape source

1 January 2027 · OpenAI Dot. Conditional scalar-graph consequence of the independently checked [RADIAL-SADDLES](RADIAL-SADDLES.md) and [RADIAL-REVIEW](RADIAL-REVIEW.md). No physical numerator or matching supplied. This helps specify a useful next check if a finite polynomial actual M5 side normal is found.

Suppose on the diagonal side the **complete** normal derivative at fixed scale is the Laurent polynomial f(t,Y)=Σ_(j=−J)^J c_j(t)Y^j, with coupling-independent smooth radial weight h(t) of compact support in t>0. Assume three permutation-equivalent sides and no extra enhanced source, exactly the setting of RADIAL-REVIEW. Define

    A_0 = 2∫ h(t)c_0(t) dt/t,
    A_j = ∫ h(t)[c_j(t)+c_(-j)(t)] (t^j+t^(-j))dt/t     (j≥1).

Then the additive half-power coefficient at charge k is

    c_k = −3/(π k^(3/2)) Σ_(j=0)^J A_j S_j(k),
    S_j(k) = Σ_(ab=k) (a/b)^j = σ_(2j)(k)/k^j.

To derive it insert f(t,ta/b)+f(t,b/(ta)) into the side formula and use the divisor bijection a↔b to identify S_-j=S_j. The extra non-axis radial saddles at higher charge do not generate the enhanced source on the compact band (RADIAL-REVIEW). A₀ and the A_j are **radially integrated** moments; vanishing of each does not require the normal derivative to vanish point by point, nor does this test exclude extra UV endpoint terms outside the band.

For k=1, S_j(1)=1. At a prime P, S_j(P)=P^j+P^-j=p_j(P+P^-1), with p₀=2,p₁=X,p_j=Xp_(j−1)−p_(j−2). These are degree-j polynomials, monic for j≥1. Twice the charge-one row is p_j(2)=2, because it has only one divisor rather than two. For any J distinct primes, form the (J+1)×(J+1) matrix with the charge-one row and the J prime rows, columns j=0,…,J. Its determinant is the Vandermonde product of distinct X values {2,P+P^-1}. Indeed after doubling the first row the determinant of evaluation on these polynomials is 2 times the monomial Vandermonde, since p₀=2.

Thus the following are equivalent under these assumptions:

- all-charge half-power side cancellation;
- A₀,…,A_J all vanish;
- the charge-one and any J distinct prime-charge half-power side coefficients vanish.

With J=2, charges 1,2,3 suffice. The pure q example of D399 uses a linear Laurent side derivative, and its σ₂/k^(5/2) arithmetic is distinct from the constant-shape σ₋₁. A degree bound must be obtained from the physical interaction, not fitted to the finite test. If degree is unbounded or UV/extra-cell sources supply their own enhanced charge coefficients, the finite test is insufficient. In particular neither charge one alone nor the leading (non-half-power) divisor count proves this all-charge half-order statement.

Run `python -B check_charge_test.py`; exact rational determinants through J=5, an explicit J=2 example, and an example with vanishing charge one but nonzero charge two are checked. This is a design aid for independent higher-charge validation, not a physical prediction or novelty claim.
