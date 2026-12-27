# Higher density directional follow-up

D90 · 27 December 2026 · Before the follow-up samples

The [first experiment](PLAN90.md) saw the broad energy comparison rise from 51.41% to 53.22% between densities 12 and 24, still below the materiality criterion. Its scalar control passed. This motivates one further test on independent data. This is a separate family of intervals.

Use only the non-reversing directional profile $h=.9w\tanh(12Q)$ at $\rho=64,L=1$. Keep the same pulse, signs, paired proposal, single draw per decision, three gain families and noise SD $10^{-10}$. No training. Primary comparison is broad energy. Also use the other two energy comparisons and, separately for each of the three families, sum $\log(1+|S_j+\eta_j|/10^{-10})$ over each side and choose the larger sum. This compares multiple scales when one large output would dominate an energy. Also test a fourth family of eight bands, with the same signed gates as the wider partition but equal widths on $0<Q<1$. Record the same all-design ceiling at noise SD $.0096$. The broad energy and log comparisons coincide apart from arithmetic.

Use 64 blocks of 256 paired draws with seeds 906400 through 906463 inclusive. Simultaneous 99% empirical Bernstein intervals for these nine quantities with $\log(4\cdot 9/.01)$. Half credit for ties. Keep the 55% and 50% criteria. Try an independent simulation of any material finding. No extrapolation to higher densities or the onset of Gaussian behaviour. Keep this series separate from the original protocol.
