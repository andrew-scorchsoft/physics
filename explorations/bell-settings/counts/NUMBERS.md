# D119 · Finite checks

**Failure tests.** The proposed witness fails if it only exceeds two on selected spin sectors or if the smoothed bins remove the gap at large sizes. Check the full trace, including multiplicities. Test the finite Fourier calculation against direct CHSH evaluation at small sizes, then check the large cases separately by counting spin flips in the other basis.

## NUMERICAL · One noisy counter and a collective measurement

At **946,902 Bell pairs** and Gaussian noise of **1.56 counts** on Alice's side, the cubic CHSH test in [SPIN.md](SPIN.md) scores **2.11543**. These are model calculations. Bob has coherent access to all his qubits, with no cost assigned to implementing his measurement.

Use $s=c n^{1/4}$. To make the finite calculation periodic on the count lattice, choose $L=2\pmod 4$, set $n$ to the nearest even integer to $(L/\pi)^4$ and take $t=2\pi/L$. This avoids ties and has $t n^{1/4}\to 2$. The last column evaluates the limiting series in [SPIN.md](SPIN.md) at $ts\to 2c$.

| Pairs $n$ | $L$ | $c$ | Noise $s$ in counts | CHSH $S_n$ | Limit |
|---:|---:|---:|---:|---:|---:|
| 14 | 6 | 0.050 | 0.096717 | 2.166545 | 2.113593 |
| 102 | 10 | 0.050 | 0.158899 | 2.202067 | 2.113593 |
| 394 | 14 | 0.050 | 0.222764 | 2.199800 | 2.113593 |
| 1,078 | 18 | 0.050 | 0.286500 | 2.180487 | 2.113593 |
| 8,316 | 30 | 0.050 | 0.477473 | 2.136901 | 2.113593 |
| 87,292 | 54 | 0.050 | 0.859436 | 2.119853 | 2.113593 |
| 946,902 | 98 | 0.025 | 0.779859 | 2.174639 | 2.170654 |
| 946,902 | 98 | 0.050 | 1.559719 | 2.115434 | 2.113593 |
| 946,902 | 98 | 0.075 | 2.339578 | 2.057761 | 2.056586 |
| 946,902 | 98 | 0.100 | 3.119437 | 2.000481 | 1.999633 |
| 946,902 | 98 | 0.125 | 3.899297 | 1.943386 | 1.942733 |

The small violation at $c=0.100$ vanishes in this test's limit. A finite-size crossing can be misleading.

**Frequency check.** At $n=946902$, switching to $t'=2n^{-1/4}$ changes the score by less than $0.00010$ for $c=0.05$. Indeed, for $b=t'/t$, $|b-1|n/2<0.061$ counts, and the nearest sharp bin boundary is half a count away. Hence $A,B$ stay fixed. At count $m$, compare $N(m,s^2)$ and $N(bm,b^2s^2)$ before binning. Pinsker's inequality and the Gaussian relative entropy bound the change in the expected sign by $\sqrt{b^2-1-2\log b+(b-1)^2m^2/s^2}$. Average using $\tau(J_x^2)=n/4$ and concavity, then multiply by $(9+1)/4$ since both $A$ and $BAB$ have norm one.

## Reproduction and independent checks

Run `OPENBLAS_NUM_THREADS=1 python check.py` here, with NumPy and SciPy. [check.py](check.py) computes the two traces $r_n,u_n$ by discrete Fourier expansion and the single-qubit rotation formula, taking the $n$th power **before** summing. It integrates the Gaussian over the positive bins. The independent routes use the continuous Fourier series for the smoothed sign, keeping odd harmonics through 499. For the displayed rows the first omitted term has Gaussian damping below $e^{-200}$.

* Through 394 pairs, diagonalise $J_x$ in each $J_z$ basis, build both cubic observables and sum the four correlators directly with the spin multiplicities. The CHSH scores agree within $10^{-10}$.
* From 1,078 pairs, compute the probability that $B$ flips $h$ bits of an $X$ string. Each harmonic $k$ acts by independent one-qubit rotations. Combine its amplitudes **before** squaring. For even $h$, up to a common sign, the amplitude including the square root of the number of strings is
$$
 \sum_{0<k<L/2}2f_k\sqrt{\Pr[\mathrm{Bin}(n,\sin^2(k\pi/L))=h]}+f_{L/2}\mathbf1_{h=n},
$$
where $f_k=2\sin(k\pi/2)/(L\sin(k\pi/L))$ are the discrete coefficients. Odd $h$ cancels. Given $h$, the unchanged and flipped bits are independent groups of fair signs. Frequencies $k,l$ in the noisy and sharp $X$ functions therefore contribute
$$
 \cos((k+l)\pi/L)^{n-h}\cos((k-l)\pi/L)^h.
$$
For odd $k,l$ outside $l=\pm k\pmod L$, this has magnitude at most $\cos(2\pi/L)^n<10^{-18}$ for these sizes. Keep the two matching terms, counting the common Nyquist mode once. Both traces agree with the rotation calculation within $10^{-9}$. These are floating-point comparisons.

## What remains open

Can different bins or different collective measurements retain a limiting violation at noise levels where this particular cubic test fails?
