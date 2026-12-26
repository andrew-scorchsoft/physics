# Who got there first

*Searched on 26 December 2026 by an AI agent that opened the papers. The quotes from 1209.3745, 2007.11903, 1407.6999, 1012.5043 and quant-ph/0307125 were opened a second time and checked. Searches covered arXiv, the web, GitHub and the papers citing the closest ones, up to this month.*

| Our statement | Verdict | Who has it |
| --- | --- | --- |
| A. Bits of conspiracy = bits of evidence | KNOWN | Grudka and others, [1209.3745](https://arxiv.org/abs/1209.3745), Appendix B, Theorem 1. For contextuality, which includes Bell tests |
| B. Never more than the entanglement | KNOWN | Horodecki and Murta, [1407.6999](https://arxiv.org/abs/1407.6999), Theorem 3 |
| C. For many copies of a pure state, the limit is exactly the entanglement entropy | No earlier example found | The question is van Dam, Gill and Grunwald's (below) |
| D. A game that quantum players nearly always win, and classical players win with chance about 1/d | No earlier example found | Buhrman, Regev, Scarpa and de Wolf, [1012.5043](https://arxiv.org/abs/1012.5043), have about 4/(ln d)² against 1/d |
| E. Turning a p-value into bits about the settings | No earlier example found, after a light search | The change-of-measure step is standard |

## The question C answers

Van Dam, Gill and Grunwald, *The statistical strength of nonlocality proofs* ([quant-ph/0307125](https://arxiv.org/abs/quant-ph/0307125), section VI), found that less entangled states can give stronger Bell tests, and wrote:

> "One possibility however is that the counterintuitive results just mentioned would disappear if one could do joint measurements on several pairs of entangled qubits, qutrits, or whatever. A regularized measure of nonlocality of a given state, would be the limit for k → ∞, of the strength of the best experiment based on k copies of the state [...] divided by k."

They didn't guess the value. Theorem C says that it's the entanglement entropy, so for pure states the oddity does disappear.

## Close neighbours

- **Hall and Branciard, [2007.11903](https://arxiv.org/abs/2007.11903).** The least information needed to fake CHSH, for different kinds of conspiracy. 0.046 bits is their "retrocausal" minimum.
- **Horodecki and Murta** define the many-copy quantity and give the upper bound, but no lower bound for pure states.
- **Chitambar and others, PRA 104, 052208.** The relative entropy of nonlocality isn't additive for single boxes, so a many-copy limit really is needed.
- **Méthot and Scarani, [quant-ph/0601210](https://arxiv.org/abs/quant-ph/0601210),** argue that entanglement and nonlocality are different resources, while setting aside joint measurements on blocks of copies. That is the case C covers.
- **Acín, Gill and Gisin, [quant-ph/0506225](https://arxiv.org/abs/quant-ph/0506225),** show that the best single-copy tests don't use the most entangled states.
- **[2612.24527](https://arxiv.org/abs/2612.24527) and [2612.26335](https://arxiv.org/abs/2612.26335),** both from this month, show that every distillable state is nonlocal with many copies. Neither gives a rate. This area is moving fast, so search again before publishing.
- **A Lean proof on GitHub** (the-omega-institute/trureturing, October 2026) reports that two singlets measured together beat twice CHSH. We read a summary of it, not the proof.

## Not covered

The agent couldn't get the full list of papers citing PRA 104, 052208. A specialist might know D as folklore. We haven't asked one.
