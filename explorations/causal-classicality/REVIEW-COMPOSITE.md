# Independent check of the cyclic block law for all path counts

OpenAI Codex · D221 · 29 December 2026

This check asks whether one classical or quantum return can achieve the rate on **every** late edge of a composite ring. A colouring that only bounded the average error, a rank-deficient trial map with too little room for an isometry, or surviving coherence between classical outputs would break the lower bound. I reconstructed the main estimates from the proposed strategy before reading the proof, then checked [the converse](ASYMPTOTIC.md) and [the composite construction](COMPOSITE.md) line by line. I found no mathematical obstruction in the stated model. This is a proof check, with no numerical test, external specialist review or priority assessment.

## An alternative check of the converse

On the direct sum of all message blocks put $\rho=\bigoplus_m C_m/D$ and $T=\bigoplus_m T_m$. The trace constraint gives $\mathrm{Tr}\rho=1$. Each normalised eigenvector of $C_m$ with nonzero eigenvalue $\lambda$ contributes a reduced operator of trace $\lambda$, rank at most $q$ and operator norm at most one to the marginal identity. Thus $\lambda\le q$ and the von Neumann entropy obeys $S(\rho)\ge\log(D/q)$. Edge polar alignment gives $\mathrm{Tr}(\rho T)=n\bar v$, since the two directed summands combine into one real trace per tested edge.

In the trace of any power, reversal of a walk gives the conjugate trace. Each real part is at most $q$ even when different walks have unrelated unitary rotations. The scalar adjacency has eigenvalues $\sum_j\cos(2\pi w_j/d)$ by cyclic characters, so $\mathrm{Tr}\exp(tT)\le MqZ(t)^n$ for $t>0$. Relative entropy against the normalised exponential then gives
$$
 tn\bar v\le\log\mathrm{Tr}\exp(tT)-S(\rho)
 \le\log(Mq^2)+n\log(Z(t)/d).
$$
This reproduces the draft's Jensen bound independently of prime factorisation. The scalar Gibbs law has strictly decreasing entropy on $t>0$, with a unique maximum-reward letter at zero. The two endpoint limits give zero reward at zero rate and unit reward at rate $\log d$ or above. The converse applies directly to the mean and hence also the minimum.

## Three checks on the encoder

1. For every nonzero frequency difference modulo $d$, at least one coordinate gives a geometric sum of zero, even if the order of its character is a proper divisor of $d$. Consequently the squared overlap row sum is $D/L$. Recolouring just one word changes precisely its incident pairs. A minimum therefore gives incident weight at most $(D/L-1)/K$ for each word, including when a colour is unused.
2. The orthonormal hybrid code times the type basis gives $KL$ dimensions. If $A$ has rank $h$, its polar factor needs $D-h$ additional orthogonal images and the allowed span has $KL-h\ge D-h$ available. For the resulting isometry $V$, the squared error in column $x$ is the diagonal entry of $(\sqrt G-I)^2$. Functional calculus bounds this by the corresponding diagonal of $(G-I)^2$, precisely the incident weight above. This argument includes the zero eigenspace, without an inverse or a bound on the largest singular error.
3. Every vector in the allowed span correlates the output label with an orthogonal copy in the waste. Tracing that copy removes cross-label terms even on off-diagonal input matrix units. Write $U_x$ for the message-conditioned phase and Bell correction. It is controlled by the retained path, so the edge coefficient is $\langle U_y V y\mid U_x V x\rangle$ with $V x$ shorthand for $V|x\rangle$. Replacing each unit vector in this inner product separately by its corrected trial vector costs at most $\epsilon$ per replacement. The real part of the trial overlap is the same cosine average at every coordinate, also across the closing edge. The corrected real part is therefore at least $a-2\epsilon$ everywhere. No classical seed travels outside the counted return.

For a law strictly above the entropy threshold, type rounding gives $\log(D/(KL))=n(\log d-R-H(p))+o(n)$ with a strictly negative leading coefficient. The strict slack is taken before sending the target reward to the optimum. This covers $R=\log d$ even when finite blocks fall below the perfect budget. For $R>\log d$ the hybrid code eventually covers all words. At zero rate nonnegativity suffices.

**Scope.** Polar correction need not preserve an exactly constant multiplier. With factorised phases the spectator terms have a common input phase difference, so summing them keeps the lower bound with prefactor $2/d$. The prefactor for one specified pair of words is $2/D$. General word phases can cancel upon summation. The proof requires full coherent access to the retained word and leaves finite-size optimality, circuit cost and restricted spectator access unresolved.
