# How much direction can one wave reveal?

D80 · Consequence of the [joint response](RESPONSE.md) for the cube · [Prior work](PRIOR_RESPONSE.md)

Use $Q=4(z^2-y^2)$ and density $\rho(1+bQ/X)$ in the logarithmic band. A scalar reading with the original windows has exactly the same law for the two signs of $b$. The receiver can extract more information if it keeps track of where the signal arrived. Each gain below is a deterministic linear weighting of the same output field on the same points. It requires transverse coordinates and signed measurements.

## An exactly centred design

Choose $0<q<1$ and a positive integer $n$. In the open part of the transverse square with $Q>q$, choose $n$ disjoint small balls whose antipodes are also disjoint from each other and the originals. This is possible near the positive $z$ axis. From a nonzero smooth bump on each ball subtract its image under transverse inversion $(t,x,y,z)\mapsto(t,x,-y,-z)$. Normalise the resulting $f_i$ to unit squared integral under $d\nu=p^4d^2\zeta/\int p^4$. With $J(y,z)=(z,y)$ use $f_i\circ J$ for the other $n$ gains. Their supports lie in $Q<-q$.

All $2n$ readings have **exactly zero mean at finite density**. Indeed central inversion preserves the apparatus, order and intensity and negates each gain. The construction does not require a subtraction of the continuum mean or knowledge of $b$. Normalisation uses only the nominal pulse. A common multiplier on all gains has no effect on the decision.

Form
$$
 E_+=\sum_{i=1}^n S_b(f_i)^2,\qquad
 E_-=\sum_{i=1}^n S_b(f_i\circ J)^2.
$$
Choose the sign of $E_+-E_-$, randomising ties. At fixed $b\ne0$ the limiting probability of a correct choice satisfies
$$
 \lim_{T\to\infty}P_b(\text{correct})\ \ge\
 I_{(1+e^{-\gamma |b|q})^{-1}}(n/2,n/2),                    \tag{1}
$$
where $I_x(a,b)$ is the regularised incomplete beta function. This $I$ is distinct from the longitudinal integral in LOCATION.

To see this, divide all readings by the same homogeneous standard deviation. Disjoint supports imply a diagonal covariance in the limiting joint Gaussian, hence independence in that limit. For $b>0$ the variances in the two groups are at least $e^{\gamma b q/2}$ and at most $e^{-\gamma b q/2}$ respectively. Couple each square with its variance times an independent squared standard normal. Thus success has probability at least $P(e^{\gamma b q} U>V)$ with independent chi-squares $U,V$ of $n$ degrees of freedom. Changing variables in the two gamma densities gives $V/(U+V)\sim\mathrm{Beta}(n/2,n/2)$. Exchange the groups for $b<0$. The limiting tie probability is zero, so weak convergence suffices. The individual variances within a group generally differ.

For example with $R=4$, $|b|=1$, $q=1/4$ and eight pairs, the lower bound is about **95.31%**. For one pair it is about **68.84%**. These values come from (1), not measured success rates. The [calculation](check_response.py) also checks the ordinary variance ratio and the two overlapping gains in RESPONSE.

## A sharp upper bound in the Gaussian experiment

Fix the alternatives $b=\pm b_0$, $b_0>0$, with equal prior probabilities. Consider $2n$ linearly independent gains modulo $\nu$-null functions whose span is invariant under $J$. Work in the centred limiting Gaussian experiment of RESPONSE with a common normalisation. The **supremum** of the correct-decision probability over these designs and all decisions is the right side of (1) with $q=1$ and $|b|=b_0$. The same supremum holds if we require odd gains under transverse inversion $(t,x,y,z)\mapsto(t,x,-y,-z)$.

Let $K=e^{\gamma b_0}$. Whiten the covariance at $-b_0$ and orthogonally diagonalise that at $+b_0$. The variances are now $1$ and $\lambda_i$. The original pointwise variance-density ratio $e^{\gamma b_0 Q}$ confines all generalised eigenvalues to $[K^{-1},K]$ by the Rayleigh quotient. The exchange acts on the gain span by an invertible map interchanging the covariance forms. Therefore the eigenvalues occur in reciprocal pairs with multiplicity, pairing any units together.

Start instead with $n$ coordinates of ratio $K$ and $n$ of ratio $K^{-1}$, all independent, with variances one at the negative sign. For a ratio $\lambda$ on the same side of one as its assigned extreme $k$, replace its extreme observation $Y$ by
$$
 \sqrt a\, Y+\sqrt{1-a}\,Z,\qquad a=(\lambda-1)/(k-1),
$$
with independent standard normals $Z$. This simulation gives the target experiment under either sign without knowing which is true. No decision based on the simulated data can outperform the optimal decision based on the extreme data. This is the standard comparison of statistical experiments by randomisation.

Rescale the extreme coordinates to have variances $K^{1/2}$ and $K^{-1/2}$ interchanged under the two hypotheses. The determinants are equal. Comparing Gaussian likelihoods amounts to choosing the group with larger energy. Its exact success probability is (1) at $q=1$. Conversely the smooth odd pairs approach this value as $q\uparrow1$ by (1). This proves sharpness. The statement uses swap-invariant spans and the limiting Gaussian laws. Weak convergence alone gives no such upper bound against arbitrary density-dependent decisions on the original point samples.

## Amplitude and the order of limits

For fixed $b\ne0$ and fixed $q>0$, increasing the number of pairs sends the right side of (1) to one by concentration of the two chi-squares. This means one can pick a **finite** design for any target error, then take the limit in $T$. It does not justify a prescribed growing number of readouts at finite density.

In the limiting Gaussian family one can also estimate amplitude with $\widehat b=\log(E_+/E_-)/\gamma$. With $q_n=1-1/n$ for $n\ge2$, the coupling above gives
$$
 |\widehat b-b-\gamma^{-1}\log(U/V)|\le |b|/n.
$$
Indeed each true limiting variance differs from its corresponding extreme by a factor in $[e^{-\gamma|b|/(2n)},e^{\gamma|b|/(2n)}]$. Hence $\sqrt n(\widehat b-b)$ tends to a normal of variance $4/\gamma^2$ by the chi-square central limit theorem and the delta method. This is a second limit, after the wave limit for each design.

For comparison the Gaussian information for $b$ in any $2n$ centred channels with fixed parameter-independent gains is at most $n\gamma^2/4$ even with known common scale. Drop linear dependencies, which are independent of $b$ by positivity of the weight. Whiten at the parameter of interest and diagonalise the covariance derivative, fixing that transformation locally. Its eigenvalues are in $[-\gamma/2,\gamma/2]$ by the weighted Rayleigh quotient for $Q$. The score is a sum of half these eigenvalues times independent centred squared standard normals, giving the bound. The limiting designs approach that information per channel. This calculation cannot bound information in unresolved fine structure of the finite-density distribution.

## Practical limit

An explicit eight-pair example uses radius $0.02$ discs about $(y,z)$ with $y\in\{-0.105,-0.035,0.035,0.105\}$ and $z\in\{0.31,0.365\}$. Use $\exp[-1/(1-r^2)]$ inside each disc with $r$ the fraction of the radius, zero outside. Subtract the antipodal copy, normalise and reflect as above. The discs satisfy $Q\ge4(0.29^2-0.125^2)>1/4$. All 32 discs are disjoint.

There is a cost even before choosing a bump. Writing $B=\max_i\|f_i\|_\infty$, normalisation and disjointness imply $n\le B^2\nu(Q>q)$. Two integration orders give $\nu(Q>1/4)\simeq0.00328546$, so at least one of eight unit-norm gains must exceed 49 in magnitude somewhere. The common scale can be reduced at the expense of absolute signal level.

The pulse is very small near $|z|=1/2$ or $|y|=1/2$. Moving a gain there and normalising can require a very large multiplicative factor, or leave a very small output after a common rescaling. Independent detector noise, finite precision, occupancy and bounded spatial resolution could change the optimal design completely. The next useful calculation needs a declared noise and resolution model. No instrumental or astronomical performance is claimed.
