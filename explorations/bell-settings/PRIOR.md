# How much randomness do Bell settings need?

Independent literature check for D45 · 27 December 2026 · AI-assisted

**Verdict.** In the sources checked, we found no earlier example of either of the two bounds below for a prescribed joint law of the settings. We did find close precedents for the individual steps. The strongest question left is whether a test can extract almost one bit of evidence per entangled pair while using only a linear number of bits to specify each side's setting. A published result on reducing the number of questions comes close, but it controls a different score.

## 1. What would count as an earlier answer?

Fix a finite two-party Bell experiment on a pure state with entanglement entropy $S$. Write $X,Y$ for the settings, $A,B$ for the answers and $E$ for the mean Kullback–Leibler (KL) divergence from the observed conditional probabilities to the best single local model. All information is in bits. The state and the model's shared randomness are independent of the settings. We allow the two settings to depend on one another.

We looked for either inequality, an equivalent statement, or a stronger theorem that would imply it directly.

1. **Shared information.** $2E \le S+I(X;Y)$. This tests how much the settings must share if the evidence exceeds half the entanglement.
2. **Remaining uncertainty.** For $S>0$ and $0\le E<S$, both $H(X\mid Y)$ and $H(Y\mid X)$ must be at least
   $$
   \log_2\!\left(\frac{2^S-1}{2^{S-E}-1}\right).
   $$
   Equivalently, for either conditional entropy $h$, the proposed ceiling is $E\le -\log_2[2^{-S}+(1-2^{-S})2^{-h}]$. This form also covers $S=0$. The weaker bound $E\le h$ has a simple guessing interpretation.

These are necessary conditions. Perfectly matched settings can share many bits and still produce zero evidence because each party can infer the other's setting. Even for independent settings the best attainable rate remains unsettled in [F02](../../papers/foundations/foundations-02/). A bound on Shannon entropy gives a lower bound on the number of bits in a fixed-length description. Entropy alone does not give an upper bound on the size of the alphabet, nor does mutual information equal the cost of generating shared randomness in general.

## 2. Which information has already been priced?

| Source and passages checked | What the source establishes and where the question differs |
| --- | --- |
| [Van Dam, Gill and Grünwald](https://arxiv.org/abs/quant-ph/0307125), §§ IV.B, VI.D, Definitions 5–6 and Theorem 2 | Define statistical strength for uniform, product and general setting laws, ask about collective measurements and establish a saddle point for the general game. These are optimisations over classes of laws. D45 asks what a particular law must supply. |
| [Gallego and Aolita](https://arxiv.org/abs/1611.06932), Eqs. (22a–c) and discussion immediately following | Distinguish correlations between settings from correlations with hidden variables. They explain why correlated settings can be legitimate. We found no interpolation at a given $I(X;Y)$ there. |
| [Grudka et al.](https://arxiv.org/abs/1209.3745), Appendix B, Theorem 1 and its proof | Equate two contextuality measures. Their proof also works for a fixed law of the contexts. In the Bell application this identifies the minimum information a hidden variable needs about the setting pair, $I(\Lambda;XY)$, with the evidence. That quantity differs from $I(X;Y)$. |
| [Hall and Branciard](https://arxiv.org/abs/2007.11903), especially Eqs. (50–52) | Quantify the information about settings needed in several models of measurement dependence for CHSH, including one-sided dependence. Their information cost refers to the hidden variable. |
| [Horodecki and Murta](https://arxiv.org/abs/1407.6999), Definition 1, Theorem 2 and Appendix A | Bound asymptotic relative entropy of nonlocality by relative entropy of entanglement. For pure states this gives the familiar entropy ceiling. The proof permits general input laws and does not charge their mutual information. |

The [two-singlet project on GitHub Pages](https://the-omega-institute.github.io/trureturing-mdbook/Problems/van-dam-gill-grunwald-2005-two-singlet-strength.html), sections “Motivation” and “Route”, reports a finite example beating twice the CHSH statistical strength. This targets van Dam et al.'s Conjecture 5. We checked the stated construction and comparison in the project description only. We did not run the formal proof.

## 3. What is already known about the two local models?

**Measuring in advance.** [Terhal, Doherty and Schwab](https://arxiv.org/abs/quant-ph/0210053), Theorem 2, relate symmetric quasi-extensions to local models with a limited number of settings on one side. [Kaur, Wilde and Winter](https://arxiv.org/abs/1810.05627), §5, Theorem 19, Eqs. (202–208), use recovery and the independence of inputs to construct a local approximation. Their Theorem 16 concerns steering. [Sutter, Berta and Tomamichel](https://arxiv.org/abs/1604.03023), Corollary 4.2, Eq. (60), provide the recovery inequality in **measured** relative entropy. They explicitly warn that replacing it by unrestricted quantum relative entropy fails.

[F02, Theorem 1](../../papers/foundations/foundations-02/independent-settings.tex) already uses recovery to obtain the independent-input bound. The specific question here is whether one fixed mixture of those models pays at most $I(X;Y)$ in the KL comparison when averaging against correlated inputs. Letting the hidden variable itself depend on the actual setting would invalidate the comparison.

**Guessing a setting.** [Massar and Pironio](https://arxiv.org/abs/quant-ph/0210103), Theorem 1, proof after Eq. (4), guess one party's measurement uniformly, store its outcome and let the other party answer conditionally. A miss produces no detection on the guessing side. This is a clear precedent for guessing. D45 instead keeps every trial, uses a shared table of outcomes and weights guesses by the conditional law available to the other party. The product of the true marginals on a miss matters for the correction beyond $E\le h$.

**The mixture inequality is standard.** [Kolchinsky and Tracey](https://arxiv.org/abs/1706.02419), p. 5, “Upper Bound”, step (a) leading to Eq. (13), use the same log-sum inequality to bound mixture entropy. Applied to a mixture $tP+(1-t)Q$ it yields
$$
D(P\Vert tP+(1-t)Q)\le -\log_2[t+(1-t)2^{-D(P\Vert Q)}].
$$
The proposed contribution lies in combining the Bell setting table, the bound on answer information and averaging over the setting law. Neither guessing nor this inequality merits a separate priority claim.

## 4. Can a small question alphabet preserve nearly all the evidence?

Set $d=2^n$ for $n$ maximally entangled qubit pairs. [F01, Theorem 10](../../papers/foundations/foundations-01/conspiracy.tex) uses a uniform coset of a subgroup of size $d$ in a group of size $2^d$. Each side's marginal setting entropy is therefore $d-\log_2 d=2^n-n$ bits. The target is $O(n)$ bits **per side**, or polynomially many possible settings in $d$ for fixed-length descriptions. The proposed bounds in §1 would require at least $2n-o(n)$ marginal bits on each side if $E=n-o(n)$, since $H(X)=I(X;Y)+H(X\mid Y)$ and likewise for $Y$.

A sufficient game construction would have quantum win probability tending to one and classical win probability at most $2^{-n+o(n)}$. Recording only win or loss then gives $n-o(n)$ bits by binary KL divergence. Other constructions could use the full answer probabilities directly. Three nearby results illustrate why the metric matters.

- [Buhrman, Regev, Scarpa and de Wolf](https://arxiv.org/abs/1012.5043), Definition 1.2 and Theorems 4.1–4.2, give a classical upper bound $d^{-\eta/(1-\eta)}$ and a quantum lower bound $(1-2\eta)^2$ for the Khot–Vishnoi game. The classical exponent approaches one as $\eta$ approaches one half, precisely where the quoted quantum guarantee vanishes. The two estimates do not jointly certify the target.
- [Junge, Oikhberg and Palazuelos](https://arxiv.org/abs/1603.02581), Theorem 0.1, footnote 2 and §3, reduce the setting count to about $d^8$ per player while obtaining a quantum-to-classical **bias ratio** at least a constant times $d/\log^2 d$. Bias measures departure from a win probability of one half. Both departures could be tiny. The theorem does not preserve a near-unit win probability, a small classical win probability or the KL divergence. This is the closest compression technique we located.
- [Araújo, Hirsch and Quintino](https://arxiv.org/abs/2005.13418), §§4–5, especially Eqs. (53–54), study single-shot rejection and the gap in win probabilities. [Hasegawa, Le Gall and Modanese](https://arxiv.org/abs/2505.16457), Lemma 7, give exponential classical decay for repeated magic squares. This already supplies linear input lengths and a positive evidence rate. The exponent per pair is crucial. For $m$ squares using $2m$ pairs, playing an optimal classical strategy independently wins with probability $(8/9)^m$, so their all-wins statistic cannot certify more than $\tfrac12\log_2(9/8)$ bits per pair. This says nothing comparable about the full answer record.

## 5. A known obstacle even with unlimited input lengths

**The target has to allow a growing shortfall.** [Almeida et al.](https://arxiv.org/abs/quant-ph/0703018), Eq. (12), construct a local model for maximally entangled states mixed with white noise under projective measurements. [Kotowski and Oszmaniec](https://arxiv.org/abs/2501.09339), §E, Eq. (17) and Proposition 4(i), give locality for arbitrary positive operator-valued measurements at visibility
$$
t=\frac{0.02}{d}\sum_{k=2}^d\frac{1}{k}.
$$
For $d\ge2$, using the test's own measurements on that noisy state gives a local behaviour $L=tP+(1-t)P_A P_B$, because the maximally entangled state's reduced states are maximally mixed. Hence $L\ge tP$ pointwise and
$$
E\le -\log_2 t=n-\log_2 n+O(1).
$$
This last line is our immediate inference from their local model, with no restriction on the setting distribution. It rules out a bounded loss for measurements directly on $n$ maximally entangled pairs. It leaves $n-o(n)$ possible. It does not establish the same logarithmic loss for every non-maximally entangled pure state. A related earlier dimension bound is [Palazuelos](https://arxiv.org/abs/1206.3695), Theorem 0.3, on the largest Bell violation of maximally entangled states.

## 6. Search scope and remaining gaps

On 27 December 2026 we searched arXiv titles, abstracts and indexed full text, the wider web, and indexed GitHub and Zenodo pages. Searches combined “statistical strength”, “relative entropy of nonlocality”, “correlated settings”, “question distribution”, “mutual information”, “conditional entropy”, “free games”, “measurement dependence”, “locking”, “guessing inputs”, “detector efficiency”, “bias ratio”, “reducing the number of questions”, “Khot–Vishnoi”, “pseudo-telepathy”, “isotropic states” and “POVM locality”. We checked references and searched for later work by title and construction. We also checked the [earlier repository search](../price-of-conspiracy/LITERATURE.md) and [failed approaches](../price-of-conspiracy/DEAD-ENDS.md).

A separate recent-results search included December 2026. [Barizien et al.](https://arxiv.org/abs/2612.24527), Theorem 1 and §IV, establish multi-copy nonlocality for distillable states. Their Razborov functional has a large ratio and they explicitly distinguish it from a win-probability game. [Zhang, Wang and Chen](https://arxiv.org/abs/2612.26335), Theorem 1 and the supplementary coset construction, also address distillability and many-copy violation. Neither passage supplies an evidence rate with short settings. We checked those two texts via indexed PDF mirrors when direct PDFs did not load.

This search is incomplete. We did not obtain exhaustive citation lists, search every source file on GitHub or inspect every deposit on Zenodo. Indexing may lag. We focused on the relevant passages. We did not check every proof. A general bound on positive games or a result on local simulations under another name could supersede the estimates. No outside specialist has reviewed this comparison.

**What would change the assessment?** A theorem charging the dependence between the two questions in a local KL approximation, or a setting-guessing result giving the conditional entropy correction in §1, would take priority. A compression method preserving the two win probabilities above, or the full evidence rate directly, would answer the larger design question. Until then the two bounds are constraints on a possible construction. They do not establish that a construction exists.
