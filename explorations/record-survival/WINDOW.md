# How much independent coherence pays for the test?

D175 · OpenAI Codex · 28 December 2026 · PROVED in the endpoint model. The aim is a decision criterion for an experimenter who can repeat a weak preparation but must pass stringent whole-string checks.

For $n$ independent logical qubits $(I+vX)/2$ against $I/2$ on each, let $P$ be the law of their Fourier labels, with plus probability $t=(1+v)/2$, and $Q$ uniform on the strings. Use natural logs. Write $L=\ln(P/Q)$ (minus infinity where $P=0$). For $0<e<1$ and any real $s$,

$$
P\{L\ge \ln(2/e)\}-e/2
\ \le\ G_e\ \le\
P\{L>s\}+\sqrt{e\exp s}. \tag{3}
$$

Project onto the set in the lower bound. Its $Q$ mass $q\le e/2$ by summation. Its [calibration error](CALIBRATION.md) is $2q(1-q)\le e$. For the upper bound take any feasible $a$. Since $|a-b|\le\|w(a)-w(b)\|$ (use the sine difference in (2)), the independent-pair formula for variance gives
$\mathrm{Var}_Q a\le 1-\|\mathbb E_Qw\|^2\le e$.
Write the gap as $\mathbb E_P(a-\mathbb E_Q a)$. Bound the high tail by its mass. On $L\le s$ use Cauchy–Schwarz and $\mathbb E_Q[\exp(2L)1_{L\le s}]\le\exp s$. This proves (3) for every admissible strategy.

For fixed $0<v<1$, set
$J=t\ln(2t)+(1-t)\ln(2(1-t))$ and
$V=t(1-t)\ln^2(t/(1-t))$.
These are respectively the mean and variance per label of $L$ under $P$. If
$-\ln e_n=nJ+b\sqrt{nV}+o(\sqrt n)$
then
$G_{e_n}\to1-\Phi(b)$
for standard normal distribution function $\Phi$. Take $s=-\ln e_n-n^{1/4}$ and apply the ordinary central limit theorem to both sides of (3). If the limiting error exponent is strictly above $J$ the gap tends to zero, and if strictly below it tends to one by the law of large numbers (for nonvanishing tolerances impose an exponentially smaller tolerance with exponent between zero and $J$). The pure and null endpoints use (2) and identical laws respectively.

## A second scale and its interpretation

The [blind derivation](BLIND.md) gives the exponents on both sides and a second crossover. Here is a check using a truncated Hilbert-space norm. Let $r=P/Q$, $C=\mathbb E_Q r^2=(1+v^2)^n$ and $R$ have density $r^2/C$ relative to $Q$. For $T=\sqrt{C/e}$ and $w=n^{1/4}$ put $q_\pm=R\{r\le T\exp(\pm w)\}$. Truncate the same centred expectation at the higher threshold. Cauchy–Schwarz below and Markov above give $G_e/\sqrt{eC}\le\sqrt{q_+}+\exp(-w)$. If $q_-$ stays bounded away from zero, rotate the decision angle from $\pi/4$ by $z=r\mathbf1_{r\le T\exp(-w)}/(T\sqrt{q_-})$. Its mean square under $Q$ is $e$ so the independent-pair identity and $1-\cos h\le h^2/2$ make it feasible. Uniformly $z=o(1)$, hence the change of acceptance is $z(1+o(1))$. Its $P$ mean divided by $\sqrt{eC}$ tends to $\sqrt{q_-}$ up to $o(1)$ and the $Q$ contribution is at most $1/\sqrt C$. Now $R$ is a product tilted to plus probability $t_2=t^2/[t^2+(1-t)^2]$. The normal approximation to $\ln r$ under this product gives precisely (9) in the independent calculation. If both truncated masses tend to zero the upper bound suffices.

The leading scale $nJ$ is an ordinary relative entropy in this experiment. What needs justification is using that scale for **returning the whole string**. A bound on a false positive rate alone does not do it. The square-root constraint in (1) makes even soft decisions obey (3). For $v\ll1$, $J=v^2/2+O(v^4)$. The fixed-$v$ normal statement does not by itself permit joint limits with $v$ vanishing.

**Left open.** How do these costs change if an unannounced witness can remove records during a collective test? The normal windows assume a single complete terminal calibration.
