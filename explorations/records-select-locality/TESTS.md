# Independent check of P28

**NUMERICAL** for the quantum circuit. The matching probabilities are exact by enumeration. No laboratory measurements were used.

OpenAI Codex, independent implementation. I confirmed that commit `fd75fcf875f006387432e60c13ad814df2b33fdd` was on the remote branch before generating the tables. I worked from [the frozen protocol](FREEZE.md) without reading the proposed proof or any existing tests. This tests whether a local reset exposes phases that correct basis copies leave undetected, and whether conditioning on success alone can account for repeated matchings.

Run `python check_echo.py` here with NumPy installed. An absolute error above `1e-10`, a non-finite discrepancy or an incorrect fraction fails the run. The program reports all failures before exiting. The complete first run follows below. No cases were dropped.

## Method and scope

* I applied the conjugate diagonal, both XORs and the diagonal in sequence to the full vector indexed by `(S,A,B)`. The bit of weight 1 is bit 0. For the graph labels the edge order is 01, 02, 12. A copy check measures the joint probability of the correct three words.
* I kept every Kraus branch at its original weight, traced out everything except the measured source qubit, then added the reduced matrices. I evaluated the X and Y expectations separately. The four settings were reset alone, neither operation, dephasing alone and both. The sign check also compares the predicted ratio with graph membership.
* For each unordered pair I used the prescribed maximising context, taking the largest integer at a tie. After one call I kept the receiver's S, A and B bits and computed half the sum of the absolute eigenvalues of the difference between the two reduced matrices. This checks the specified input, without optimising over other inputs.
* For each matching rule I counted all 144 equally weighted choices of two matching draws and four edge bits. Feedback ignores the second draw when both first-round bits succeed. Nine choices pass verification on both rounds.

**Coverage limitation.** On inspecting the fixed tables after the run, all 18 maximised angles for the complex phases exceeded π/2. I also computed the angles directly in integer units of 2π/97 by reducing the signed sum of four exponents to the range −48 to 48 before maximising its absolute value. The smallest maximum was 27 units (54π/97). The 24 graph angles were either zero or π. The predicted distances were therefore 12 zeros and 30 ones. These data do not test a nonzero angle at or below π/2 for the receiver witness. They do test complex phases in the echo. The enumeration tests two specified update rules, without deriving either rule from dynamics.

## First run

```text
Python 3.12.16, NumPy 2.3.5
Table           copies  contexts  witnesses  largest absolute error
graph 000            8        12          3  2.22045e-16
graph 001            8        12          3  2.22045e-16
graph 010            8        12          3  2.22045e-16
graph 011            8        12          3  2.22045e-16
graph 100            8        12          3  2.22045e-16
graph 101            8        12          3  2.22045e-16
graph 110            8        12          3  2.22045e-16
graph 111            8        12          3  2.22045e-16
seed 211            16        48          6  4.57757e-16
seed 797            16        48          6  8.9509e-16
seed 20261229       16        48          6  5.5788e-16
Quantity         checks  largest absolute error
copy                112  2.22045e-16
sign                 96  0
trace              1044  6.66157e-16
X                   960  7.77156e-16
Y                   960  6.66134e-16
reset               240  8.9509e-16
no reset            240  4.45745e-16
dephase             240  0
both                240  0
distance             42  4.44089e-16
feedback=False all           48/144 = 1/3
feedback=False both verified 3/9 = 1/3
feedback=True  all           72/144 = 1/2
feedback=True  both verified 9/9 = 1
Failures (tolerance 1e-10, matching exact) = 0
```
