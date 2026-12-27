# Can the cost of reading an answer consume the quantum advantage?

**Sometimes a particular signal becomes prohibitively expensive to recover. We found no basis here for a universal qubit ceiling.** Three different quantities are easy to confuse.

* **Bell evidence per pair** measures how poorly the best local explanation fits two separated laboratories' joint statistics. F03 charges for correlations between the *questions* used to extract nearly maximal evidence.
* **Signal visibility** measures how strongly a particular interference pattern survives. A signal can disappear while other observables remain accessible.
* **Computational advantage** compares the resources needed to solve the same task to the same accuracy. A useful answer could be a single bit. No maximally informative Bell test is required.

This note interprets D106 using existing results. The numbers in the example are illustrative calculations. We collected no device data.

## Where increasing size really hurts

Prepare an equal superposition of all zeros and all ones on $m$ qubits (a GHZ state), with an unknown plus or minus relative sign. Try to read that **one sign**. Suppose each qubit independently suffers a phase flip with probability $p$ during storage. Use ideal preparation and readout and no active correction.

An odd number of flips reverses the sign. Measure each qubit in the $X$ basis and multiply the $\pm1$ outcomes. The magnitude of the expected product is $v=(1-2p)^m$ for $0\le p\le 1/2$. Each qubit contributes a mean factor $1-2p$, so independence makes the factors multiply. At $p=0$ the contrast is one and at $p=1/2$ both signs give the same state. See [Takagi, Tajima and Gu, Appendix E, especially (E2)](https://arxiv.org/pdf/2208.09178#page=13).

| Qubits sharing one sign | Contrast at $p=0.001$ | $1/v^2$ |
| ---: | ---: | ---: |
| 10 | 98.02% | 1.04 |
| 100 | 81.86% | 1.49 |
| 1,000 | 13.51% | 54.8 |
| 5,000 | 0.00449% | 495 million |

The final column sets a sampling scale. With $R$ independent runs the sample mean has standard deviation $\sqrt{(1-v^2)/R}$. Keeping a fixed signal-to-noise ratio at small $v$ therefore costs order $1/v^2$ runs. The table gives neither an exact run count nor a percentage of computing power. Its two numerical checks were direct exponentiation and the even-minus-odd binomial sum.

A separate obstruction applies to **depth**. [Takagi, Tajima and Gu, Theorem 3 and Fig. 2](https://arxiv.org/pdf/2208.09178#page=4) give a sample lower bound exponential in depth at fixed width for mitigating local depolarisation after each layer. It requires sufficiently distinguishable target values and restricts the intermediate operations to ones preserving the maximally mixed state at fixed width. Their model allows joint final processing and excludes general active error correction.

## Where increasing size helps

A logical qubit is one unit of information protected using many physical qubits. [Aharonov and Ben-Or, Theorems 10–13](https://arxiv.org/pdf/quant-ph/9906129#page=52) give fault-tolerant simulations of arbitrarily large finite circuits below an error threshold under specified noise and control assumptions. The overhead factors grow as powers of a logarithm of circuit size divided by target error. This is conditional on such operations and noise remaining available as the system grows. It gives neither a universal percentage for all devices nor a guarantee of affordable operation.

[Acharya et al., Fig. 1c–d](https://arxiv.org/pdf/2408.13687#page=3) saw a concrete example. Across surface code distances 3, 5 and 7, the fitted logical memory error fell by a factor of $2.14\pm0.02$ per two units of distance with a neural decoder. The 101-qubit distance-7 memory reached $(0.143\pm0.003)\%$ error per cycle. More hardware protected **one** logical qubit. The paper also reports rare correlated faults in separate repetition-code experiments. Extrapolating either trend indefinitely would go beyond the data.

## Why a conventional register looks classical

An ordinary computer stores distinguishable, reproducible values such as high and low voltages. If two alternatives leave different records in the environment, their observable interference is multiplied by the overlap of those environmental states. Orthogonal records erase that interference for anyone with access only to the register. This can happen to one bit. Controlled interactions within a well-isolated register can instead create or recover interference. See [Zurek, discussion around Eq. (4.19)](https://arxiv.org/pdf/quant-ph/0105127#page=17).

A useful experimental control is to hold size fixed. [Hornberger et al., Figs. 2–3](https://arxiv.org/pdf/quant-ph/0303093#page=3) used the same species of 70-carbon molecule and raised the gas pressure. Interference faded as collisions became more frequent. The accessibility of phase information depends on what interacted with the system and what we can observe. Decoherence explains this loss of local interference without settling why an individual experiment yields a particular outcome.

## What Wolfram proposed

In [*Observer Theory*, “The Cost of Observation” (2023)](https://writings.stephenwolfram.com/2023/12/observer-theory/), Stephen Wolfram suggests that the work a bounded observer does to combine alternative histories into a definite experience may offset the apparent parallelism. His [2021 update](https://writings.stephenwolfram.com/2021/04/the-wolfram-physics-project-a-one-year-update/) describes the inference as preliminary. These passages give no qubit count, quantitative noise law or mapping from the operations in his model to laboratory time. Computational irreducibility of a full history alone would not show that extracting one property requires reconstructing that history.

A useful check comes from [Aaronson and Ambainis, Theorem 1 and Proposition 6](https://arxiv.org/pdf/1411.5729). For a promised relation between two functions on $N$ inputs, their quantum algorithm can decide the answer with bounded error using one coherent black-box query, $O(\log N)$ extra gates and a single control-qubit readout. Classical randomised algorithms require $\Omega(\sqrt N/\log N)$ queries. This comparison includes the decision and leaves the physical cost of building the black box outside the model.

**What remains open here?** For a specified machine and task, how does the total cost per reliable answer scale once one includes preparation, control, correction, repeated shots and classical decoding? A proposed universal obstruction would have to bound that cost even after changing the encoding and algorithm, and compare it with a classical solution. F03 answers a narrower question about arranging a Bell experiment.
