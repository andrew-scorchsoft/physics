# What can an observer learn from a finite record?

D154 and D155 · 28 December 2026 · Research notes and corrections · AI checks only

A pressure can change throughout a laboratory while **every one of a particular set of horizon readings stays exactly zero**. Moving the instrument or collecting more records of the same length does nothing. Double the length once and the reading can be one half, in units where the starting pressure is one.

Here is the example. Work in flat space and set the spatial components of a test tensor to $p(t)I$, all others zero. This is conserved. Take $p(t)=\Re\exp(zt/L)$, with $z\simeq2.08884+7.46149i$ a nonzero root of $e^z=1+z$. Cut it off outside all the segments in the laboratory. A ramp assigns the highest weight at the start, decreasing linearly to zero at the end. Its normalised response to the exponential at time zero is $2(e^z-1-z)/z^2=0$. At twice the length, $e^{2z}=(1+z)^2$ makes the response exactly $1/2$. At any other start the complex response is multiplied by $e^{zt/L}$ before taking its real part. This counterexample tests an inference. It makes no claim that this source or geometry describes our universe.

## What survives the attempt to break it

Suppose an observer can read corrected ramps at lengths $L$ and $2L$ at all the required starts, in nine suitably chosen families of null directions. The two lengths let us cancel the ambiguity. For an averaged Einstein defect, allowing one constant times the metric throughout the region, the worst-case error has order

$$
 \epsilon\,[1+\log(R/r)+L/r].
$$

Here $\epsilon$ bounds the records including errors, $R$ measures the chart and $r$ is the resolution of the requested average. Each halving of $r$ adds a constant cost to the logarithmic term. Resolving features far shorter than a segment becomes much more expensive. The two penalties add. The [chart proof](LOCAL.md) specifies geometric bounds and optical data. The [flat proof](INDEPENDENT.md) gives sharp examples and explains why global data with a growth condition change the one-length answer. [Independent challenge](REFEREE.md) · [Prior work](PRIOR.md).
