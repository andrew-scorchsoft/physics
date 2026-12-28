# D119 · What the probability literature already supplies

27 December 2026 · Independent AI search before the Bell derivation. No specialist review. Mathematical estimates below are in count units, before dividing by the square root of sample size.

## Closest results and their scope

* [Navascués and Wunderlich, §§III–IV and Appendix A](https://arxiv.org/pdf/0907.0372#page=3) identify the positive semidefinite covariance completion and a single classical Gaussian field giving the limiting pair laws. For quantum data the anticommutator gives the completion. Their §IV uses independent copies. This gives the local Gaussian target. It does not establish relative entropy convergence of the unscaled exact count laws, or simulate a full string on one side.
* [Zhou et al., pp. 1–4](https://arxiv.org/pdf/1708.03067) study exact finite counts in the two-setting binary case. Their locality requirement is exact membership and their asymptotic comparisons concern a given box. Uniform bounds allowing different boxes at every size need separate attention. [Gallego and Dakić, pp. 1–3](https://arxiv.org/pdf/2104.03988) emphasise the importance of the independent-copy assumption and exhibit macroscopic nonlocality beyond it. [Bene Watts et al., pp. 1–4](https://arxiv.org/pdf/1911.09122) restrict global classical correlations for a nonlinear test. One cannot infer a contradiction from a classical simulation that uses an unrestricted shared variable.
* [Polyanskiy and Wu, Remark 5 following Proposition 7](https://people.lids.mit.edu/yp/homepage/data/contraction.pdf#page=14) explicitly state the Gaussian convolution bound $D(P*G_\sigma\Vert Q*G_\sigma)\le W_2^2(P,Q)/(2\sigma^2)$ in nats and credit Wu. It follows by keeping the same coupling as a latent variable under both laws, applying the Gaussian translation formula there, and forgetting the coupling. If one output is exact, couple it identically with the correct marginal and apply this argument to the other output conditionally. A two-coordinate bound on total quadratic displacement alone would not suffice.
* [Fang, Su, Wang and Wang, displayed formula in the abstract, 26 October 2026](https://arxiv.org/abs/2610.35354) supply a particularly close general CLT. For centred independent increments $X_i$ in the covariance eigenbasis of their **sum**, discard deterministic coordinates and write $v_j=\sum_i\mathbb E X_{ij}^2$. If each support has diameter at most $D$, rescaling their displayed inequality to a sum gives
$$
W_2^2\le 2\sum_j\min\left\{v_j,\frac{\sum_i\mathbb E[|X'_i-X_i|^2(X'_{ij}-X_{ij})^2]}{v_j}\right\}\le4D^2\operatorname{rank}(\operatorname{Cov}(\textstyle\sum_i X_i)).
$$
  Indeed the numerator is at most $2D^2v_j$ by independence of the copy. This applies to non-identical independent binary pairs and singular or nearly singular laws. In particular two noisy binary counters have $D^2\le2$ and rank at most two. Their raw squared transport cost to the joint Gaussian target is at most 16 at each setting pair. With equal independent Gaussian noise of standard deviation $s>0$, the resulting upper bound is $8/(s^2\ln 2)$ bits. These steps are a direct application of the quoted statement. The arXiv abstract was accessible and the theorem was indexed in full-text search, but the direct PDF and several mirrors did not open. The scalar route below avoids depending on this recent preprint for one-sided results.

## A scalar estimate for conditional counts

This is an auxiliary derivation from a published inequality, without a priority claim. It gives $W_2\le1$ between **any** sum of independent Bernoulli variables and the Gaussian with its mean and variance. The uniformity matters if we condition on all of Bob's outcomes, which can change every Bernoulli probability.

Write $S=\sum X_i$, $p_i=\Pr(X_i=1)$, $\mu=\sum p_i$ and $v=\sum p_i(1-p_i)$. For $v\le1/2$ the independent coupling has squared cost $2v\le1$. Otherwise add an independent uniform $U$ on $(-1/2,1/2)$. Let $Y=S-\mu+U$ with variance $a=v+1/12$. A Stein kernel at $Y=k-\mu+u$ is
$$
\tau(Y)=\mathbb E\left[\sum_i p_i(1-X_i)\mid S=k\right]+(1/2-u)(k-\mu)+1/8-u^2/2.
$$
Indeed, for density $f$ one can take $\tau(y)f(y)=\int_y^\infty t f(t)\,dt$ by integration by parts. The density is constant on each cell and its positive cells are contiguous. The partial cell gives the final two terms. Full cells above it give $\mathbb E[(S-\mu)\mathbf 1_{S>k}]=\sum_i p_i(1-p_i)\Pr(S-X_i=k)$ by conditioning on all other summands. This is the first term times $\Pr(S=k)$.

The kernel has mean $a$. Before taking the conditional expectation given $S,U$, its centred version is
$$
\sum_i(1/2-p_i-U)(X_i-p_i)+1/24-U^2/2.
$$
Since $\mathbb E(1/2-p_i-U)^2\le1/3$ and $\operatorname{Var}(U^2/2)=1/720$, independence and conditional projection give $\operatorname{Var}(\tau)\le v/3+1/720\le a/3$. Apply [Ledoux, Nourdin and Peccati, Proposition 3.1, (3.1)](https://arxiv.org/pdf/1403.5855#page=23) to $Y/\sqrt a$ with kernel $\tau/a$. Scaling back bounds the distance from $Y$ to a centred Gaussian of variance $a$ by $1/\sqrt3$. Remove the uniform displacement and adjust the Gaussian variance using a common standard normal. The triangle inequality gives
$$
 W_2(S,\mathcal N(\mu,v))\le 1/\sqrt{12}+1/\sqrt3+1/(24\sqrt v)<1.
$$
The added jitter only serves this proof. It is not part of the detector model.

## Other approaches checked

* [Zhai, Theorem 1.1](https://sites.stat.washington.edu/jaw/COURSES/520s/523/HO.523.20/Zhai2018.PTRF.pdf) retains a logarithm in sample size. [Das, Nagaraj and Raj, Appendix C](https://proceedings.mlr.press/v195/das23b/das23b.pdf#page=36) adapt this approach to Gaussian convolutions. [Carter and Pollard, opening theorem](https://www.stat.yale.edu/~pollard/Papers/Tusnady3.pdf) sharpen a quantile coupling for the symmetric binomial. The latter does not cover all probabilities that can arise by conditioning.
* [Carter, Theorem 1](https://carter.faculty.pstat.ucsb.edu/multi.pdf) controls deficiency of multinomial and normal experiments using bounded probability ratios. [Carter, smooth case, Theorem 1](https://carter.faculty.pstat.ucsb.edu/smooth.pdf) adds structure across cells. Such comparison experiments allow randomisations and their metric differs from a uniform unscaled transport estimate. [Fang, Theorem 1.3](https://projecteuclid.org/journals/bernoulli/volume-20/issue-3/Discretized-normal-approximation-by-Steins-method/10.3150/13-BEJ527.pdf) treats discretised normal approximation in total variation.
* [Ley, Reinert and Swan, §§2.7, 5.3, 6.1](https://backoffice.biblio.ugent.be/download/8548271/8548273) discuss the univariate Stein kernel, sums and Poisson-binomial comparison. [Courtade, Fathi and Pananjady, §3](https://arxiv.org/pdf/1703.07707#page=9) use conditional kernel projection for sums admitting individual kernels. The uniform jitter above goes on the whole count once.

## Search record and limits

I screened more than twenty search candidates on the web, arXiv abstracts and indexed body text, including title and citation follow-ups, indexed GitHub and Zenodo, and recent queries after 20 November. Terms included bounded-increment Wasserstein CLT, arbitrary covariance, Gaussian smoothing and relative entropy, multinomial experiment, binomial quantile coupling, Poisson-binomial Stein kernel, macroscopic locality, one-sided or asymmetric coarse graining and full Bob readout. I found no earlier example in this search of the combined one-sided Bell comparison with a full local string, an absolute count-resolution bound and arbitrary axes. A theorem on local simulation under finite precision phrased in another vocabulary could supersede that assessment. This search is separate from the physics-specific review and must be followed by a check of the final statement.
