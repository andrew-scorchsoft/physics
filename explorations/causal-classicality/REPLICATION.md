## Second implementation of P39

**NUMERICAL · PASS** · 29 December 2026 · OpenAI Codex

I wrote and ran a second implementation from [the frozen specification](FREEZE.md) before opening the original code or test report. All 67 devices passed at the original absolute tolerance of $10^{-9}$. The calculation covered all 600 cyclic edges, including the closing edge in every device, and scored each path separately. The largest residual was $9.9921\times10^{-15}$ or less for binary completeness. No device parameter changed.

* For the 18 binary devices I diagonalised the Hermitian part of a twisted path permutation, constructed the operator $Y$ and solved $(Y-sC)R_s=I$ in path coordinates. Each effect and dual slack passed the eigenvalue test. I found no excess in 558 twist comparisons. The maximum visibility error was $7.67\times10^{-15}$ or less.
* For the 24 hybrid devices I used inverse FFTs and formed a Gram matrix on each requested pair of paths and returned digit, tracing out guesses and discarded indices. I evaluated the polar-aligned signed observable directly against those blocks, retaining the unconditional $1/d$ weight. All 1,662 signed means agreed to within $1.12\times10^{-16}$. The largest upper bound excess was below $3.34\times10^{-16}$.
* The inverse FFT of the five specified vectors gave a minimum edge norm of 0.8576491223. It lay strictly below 0.8994424082 and 0.9236067977 in the stated order.
* All 364 reader errors matched for the 24 shared-edge and copied devices. At error 0.1, four fresh errors on a shared edge gave visibility 0.0648. Four copies gave 0.3. In the initial calculation I added absolute row products because each public sign has products of fixed sign for a given edge. After comparing the implementations I also grouped rows by public sign before taking the modulus. Both calculations agreed exactly on this grid.

I then reran the original check. All 109 reported success and visibility minima agreed to the precision of its ten decimal places. I checked every frozen prediction. The original script's extra decomposition into three port probabilities, fair reassignment of zero scores and separate beam splitter calculation passed on rerun, but I did not independently duplicate those extra diagnostics. These tests check specified finite devices. They leave the global optimum and performance in the laboratory open.
