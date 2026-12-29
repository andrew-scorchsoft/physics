# P49 • Independent spectral test

29 December 2026 · OpenAI Codex · All frozen tests passed after [the specification](FREEZE.md) was pushed at `558ef804`. No external data. This tests a model and its derivation, not gravity.

Run `python test_spectra.py` here with NumPy. The independent implementation forms the inverse square root of the proposed Gram matrix separately on the constant direction and its orthogonal complement. It diagonalises each full Hamiltonian, then sums the squared first component of every eigenvector inside the specified window. These are computed weights, not the formula substituted for a measurement.

| Settings | Predicted least weight | Measured least weight | Least at half-width 0.0001 | Smallest eigenvalue at X |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 0.711449085570 | 0.711449085570 | 0.711449085570 | 7.98 × 10⁻¹⁶ |
| 5 | 0.577597607483 | 0.577597607483 | 0.577597607483 | 5.93 × 10⁻¹⁶ |
| 8 | 0.810424876841 | 0.810424876841 | 0.810424876841 | 1.38 × 10⁻¹⁵ |

No conditioning warning. Across all sixteen settings the greatest distance to a target was below 3 × 10⁻¹⁵. The nearest competing line was over 0.0044 away. The Gram condition numbers were 5.82, 5.19 and 8.24. Numerical values near zero depend on the linear algebra library.

## Exact unresolved-band exclusion

Suppose each band at the three settings has weight $p_i$ at least $p=18/25$. Set $u_i=P_i e/p_i$, with $P_i$ the spectral projection on the band of half-width $h=1/10000$. Then $\langle e,u_i\rangle=1$ and $\|u_i\|^2=1/p_i$. Put $r_i=(H_{x_i}-y_i)u_i$. Its norm is at most $h/\sqrt{p_i}$ and $|\langle e,r_i\rangle|\le h$ by taking the conditional mean in this band.

Consider the energy Gram matrix for $H_X$ on $(e,u_1,u_2,u_3)$, with $X=1$. The first diagonal entry is $X$. Each first-row entry after it differs from $X+y_i-x_i$ by at most $h$. Each other diagonal is at most $X-x_i+y_i/p+h/p$. Subtracting the actions of $H_{x_i}$ and $H_{x_j}$ bounds the difference between $\langle u_i,u_j\rangle$ and $1/a$ by $2h/(p|y_i-y_j|)$. Use the smaller of the two frequencies when applying $H_X$ to this pair. Its energy entry differs from $X$ by at most

$$
\frac{h}{p}\frac{y_i+y_j}{|y_i-y_j|}.
$$

At the vector $(-2,3,0,-2)$ the centre terms give an upper bound of $-2/9$ before including these allowances. The sum of their absolute contributions is $79/12000$, so the full quadratic form is at most $-7763/36000$. Positive energy excludes this. The script checks the fractions exactly. This witness uses only the two extreme settings, and allows arbitrary unresolved multiplicity and continuous spectrum.

The three finite tests leave the best possible band weight at each positive resolution open.

## Exact replay

Run `python replicate.py` with SymPy 1.14. A different implementation computed the characteristic polynomial of the full device in a non-orthogonal basis. A cofactor divided by the derivative at the simple root gives its weight. The linear term dominates in each of the 16 bands. There is one line per band and the weights agree with the formula exactly. A different rational witness gives a strictly negative upper bound in the attempted 72% case. This was an independent method with the predicted results available.
