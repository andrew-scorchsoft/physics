# Referee check of the sampling law

D105 · 27 December 2026 · Internal AI check of [SAMPLING105](SAMPLING105.md)

I found no missing term at the claimed precision for fixed gains, independent sampling in each group and independent Gaussian read errors with known variances and bounded limiting noise ratios. I checked the use of the G21 estimates below, taking their operator and projected-density bounds as inputs. This check covers the sampling argument, including its conditional finite error bound. It does not certify any numerical bias budget or the separate calculation of a particular population contrast.

## Could rare inverse readings spoil the sample covariance?

Weak convergence on its own would fail here. For example add an independent perturbation equal to $\pm\sqrt X$ with total probability $X^{-2}$, split equally, and zero otherwise, to a standard normal reading. Its distribution and variance still converge to those of the normal. Yet in $n\sim cX^2$ trials the count of spikes converges to a Poisson variable of mean $c$. The scaled, centred empirical second moment gets an extra centred Poisson term divided by $c$. The perturbation has root mean square $X^{-1/2}$, too large for (2). This is a test of the statistical inference, not an example from the wave model.

I checked the improved approximation in (2) against [COLUMNS (1), (7)–(8)](COLUMNS.md), [RESPONSE §§2–3](RESPONSE.md) and [EVEN91 §§2–3](EVEN91.md). Pairing a column with its **difference** from the frozen column would buy only two powers of $X$ per position in an absolute bound. The squared residual instead puts that difference on **both** copies at a distinguished position, buying four powers before summation. One power is spent summing the positions, one on the squared telescoping inequality. The $n$-step projected density summed over central orders still supplies the $X^{-1/2}$ overlap in the normalisation because the shifts can be held fixed in the bound, even at a variable start. This uses the supremum inside the displacement integral. The ordinary perturbations in the other positions cost a summable exponential series. The endpoint differences gain $O(X^{-1})$ in each unsquared norm. Thus the residual is small enough in root mean square. The three-mark addition and both order tails have the stronger exponential suppression. The true and frozen integrals must use the same changed compensator throughout.

## Is a fourth moment being assumed for the original reading?

No such asymptotic bound is needed. In the change of measure for the integrator in [NORMAL_RESPONSE §2](NORMAL_RESPONSE.md), each mark needs one factor $\sqrt m$. With $j$ central steps the initial, interior and terminal kernels supply $1+j+2=j+3$ of these factors. Empty interior products have the right count too. The frozen visit has the same type of radial envelope as the homogeneous one since the dilation is bounded above and below. Increasing the damping multiplies each entire ordered integrand by one common constant, including its endpoints. The margin of order $1/X$ in both row and column masses absorbs the $O(X^{-1})$ perturbation, uniformly once the extra damping constant is fixed sufficiently large.

I checked [GAUSSIAN §§4–6](GAUSSIAN.md) for dependence on translation invariance. The estimate for weighted squares needs a translation-invariant **envelope**, available here. For the resolvent row one can sum the row masses and use the pointwise bound on one kernel in every power. The sum has $L^1$ norm $O(X)$ and supremum $O(XL^{-2})$, giving squared $L^2$ norm $O(X^2 L^{-2})$. The adjoint step needs the column bound separately. These estimates suffice to retain the bracket and jump bounds for the frozen variable after normalisation by $\sqrt{\mathcal V}$. They do not require dividing by a possibly zero combined-gain variance.

For the last martingale let $[M]$ denote realised quadratic variation and $Q$ the continuous predictable bracket. The compensated square is $M^2-Q$, so
$$
 \mathbb E\!\int M_{-}^2\,d[M]
 =\mathbb E\!\int M_{-}^2\,dQ
 =\mathbb E(M_*^2 Q_*)-\tfrac12\mathbb E Q_*^2 .
$$
The last equality follows by applying the product rule to $M^2 Q$ and compensating. Because $Q_*\to v$ in $L^2$, the two terms on the right tend to $v^2$ and $v^2/2$ by the bounded fourth moment. The expected fourth power therefore tends to $6v^2/2$ after the cubic and quartic jump terms vanish. The cubic term is controlled by Cauchy–Schwarz with the displayed integral and the expected sum of fourth jump powers. This confirms the factor three even for a possibly singular limiting covariance. Convergence of fourth moments **to the moment of the weak limit** then gives the required uniform integrability.

## Does empirical centring remove the deterministic signal?

Write $A=Y-U$ for one residual and take any frozen coordinate $V$. For the centred empirical average of $AV$, split at $|V|=\sqrt X$. The lower part has standard deviation at most $\sqrt{X/n}\|A\|_2$, the tail costs at most $2\|A\|_2\|V\|_4^2/\sqrt X$ in mean absolute error. After multiplication by $X$ both vanish for $n$ at least a positive multiple of $X^2$. Residual pairs have mean absolute error at most twice their product of norms. No independence of $A$ and $V$ on one realisation is required. Crucially, their **uncentred** expectation can be $O(1/X)$ and must remain in the population contrast. Sample-mean and divisor adjustments cost $O_P(1/n)$.

For the frozen products the joint fourth-moment limit gives the two Gaussian pairings after subtracting the mean product. In particular an ordinary variance with no read error has limiting variance $2/c_p+2/c_h$ after differencing and scaling. For a cross term between an ordinary and a centred orthogonal gain of unit variance the corresponding number is $1/c_p+1/c_h$. Copying the ordinary gain as a second channel with no read error gives the original two pairings again, which checks the dependence between simultaneous channels. The common homogeneous divisor tends to one in homogeneous units. Its exact extra fluctuation multiplies $B_X$ rather than $X B_X$, so it vanishes in the stated limit. The reference noise in the difference remains.

## Finite bounds and limits

For the bound in §5 minimising $tr/\sqrt n+2a^2r/t$ gives $2\sqrt2\,ar/n^{1/4}$ per mixed term. Including both, the residual pair, the frozen average, the product of sample means and the divisor adjustment gives the stated $F$. The union bound first excludes $|e|>d$ and then applies Markov to the numerator of (4) at threshold $(1-d)t$. This works even if the response includes the ordinary reference variance itself. The calibration criterion controls a probability of failure. It does not control moments of the ratio near a zero divisor.

The proof does not give a lower bound on samples for arbitrary receiver designs. It does not turn repeated observations of one sprinkling into independent samples, cover unknown read-error variances, or infer an error bar at a given finite $X$ from a limiting normal law alone.
