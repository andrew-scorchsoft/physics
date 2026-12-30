# Reproduction, checks and attribution

30 December 2026 · OpenAI Codex · [Decision](README.md) · [P70 results](P70.md)

Andrew Ward supplied the question, the requirement to count overlapping interactions, the operational tests and the decision criteria. OpenAI Codex agents developed the models, calculations, proofs, scripts and internal reviews. No outside scientist, experiment or second AI provider has validated this round.

## Order of work

1. [Claim](https://github.com/andrew-scorchsoft/physics/commit/3e7e7dd4019d47dee5aa7f216fad2a2f5afbfa0a) on top of merged #136. [Internal controls](START.md) and [separate primary-source screen](PRIOR.md). D237 had already exposed the extra assumption in equal-price conversions, D260 the missing identification of momentum and D268 the need for locality assumptions. D273's positivity result does not constrain arbitrary pre-dressed comparisons. D274 and D276 rule out several fixed sources but leave nonlinear controls available. Further related searches used self energy, scalar charge, detuning, ground energy and frustration free.
2. The constructive agent tried an exact local readout and a common virtual detuning in [LOCAL](LOCAL.md). The lead combined a flag transition with a positive, empty-flat diagonal and a harmonic exterior. A single separate agent tested the growing-distance proposal. The [D279 proof](DISTANCE.md) was read by the lead, particularly the normalisation, boundary terms, signs of the fast derivative and the visibility test. No additional family or second research round on that question.
3. [P70 freeze](https://github.com/andrew-scorchsoft/physics/commit/6554d33fd65943024a68d98f17ab455651b86bb1) before calculating any P70 grid values. A fresh tester received the public rule including the thresholds. The blind proof agent received the local matrix and the derivative question, with no proposed bound, data or lead proof. Their [short proof](BLIND.md) improves the [lead's trial bound](MAIN.md). A separate [countermodel](COUNTER.md) rules out an overbroad locality inference. The [hostile review](REVIEW.md) checks signs, constants, degeneracies, the [load test](LOAD.md) and prior work. The [binding estimate](BIND.md) specifically addresses differences between two preparations. A fresh reader checked the binding proof, the physical calculations and the numerical comparison argument against the replay code. No failure has been reclassified as success. The P70 success is a prediction of **imperfect** counting.
4. The lead saw the test report before writing the [second numerical calculation](replay.py). It uses a sparse Poisson solve, a different matter basis and a multivariate root solver. Both methods use floating-point eigensolvers. Commits were published through the GitHub interface and their tree IDs compared with the local trees. Public commit IDs, rather than the local aliases, identify the freezes.

## Why the smaller matrices suffice

For even m the products of the m Pauli generators have only the adjacent anticommutation signs and the squares equal to one as defining relations. On physical matter the ordered words are distinct up to phase by their Z masks. The logical representation in P70 has all single Zs and generates all single Xs by working back from the last X. Its algebra is the full matrix algebra on m/2 qubits, dimension $2^m$ as a vector space. The ordered words span at most that dimension, so the algebra is exactly this matrix algebra. Every physical representation therefore consists of identical copies (the diagonal matrix units split the space into equal-dimensional summands related by the off-diagonal units). All field derivatives have the same reduction. The replay swaps X and Z by single-site Hadamards. Odd chains are allowed in the proofs without this computational reduction.

## Is the stationary point the minimum?

**Sufficient comparison, exact algebra.** The field endpoints in this paragraph are in u. For each fixed b near zero the clipping argument uses $s\le 1-b/2$, so [the field equation](FIELD.md) confines any minimiser to the box $b\mathbf1\le u\le b\mathbf1+(1-b/2)GJ$. The Green entries are nonnegative by the discrete minimum principle. Compare with a stationary point $u_*$ inside this box, with simple reduced ground vector $\psi$ at energy f. Set
$$
 D=H(u_*)-fI,\quad C_i=\partial_i H-\langle\partial_i H\rangle I,
 \quad \chi=\sum_i\|D^{+1/2} C_i\psi\|^2 .
$$
Here $D^{+1/2}$ denotes the positive square root of the pseudoinverse. Let $r_i$ be the larger distance from $u_{*i}$ to the two ends of its interval. Set
$$
 c=\sum_i r_i\|D^{+1/2} C_i D^{+1/2}\| .
$$
For a candidate shifted by z within the box, subtract the stationary total energy from the total operator. Stationarity removes the scalar linear term. Dropping positive diagonal quadratics leaves
$$
 D+\sum_i z_i C_i+\tfrac12 z^T G^{-1} z\,I .
$$
On the complement of $\psi$ the first two terms dominate $(1-c)D$. The expectation on $\psi$ is zero. Completing the square on the complement costs at most $\|z\|^2\chi/(1-c)$ times the squared ground amplitude for $c<1$. Thus $c+2\|G\|\chi<1$ suffices for a strict global minimum in field space.

**NUMERICAL use.** Keep the first $2^{m/2}$ eigenvectors including the ground state. For all higher vectors use the next gap h as a lower bound on D. Bound the norm in c by that of a two-by-two matrix of block norms on low excited and higher sectors. The mixed norm uses the projected low columns divided by $\sqrt h$, and the high diagonal uses $\|C_i\|/h$ with the triangle inequality on the link. The omitted contribution to $\chi$ uses the squared residual norm divided by h. [Code](replay.py) implements these bounds. Across 52 joined cases at three b values the largest test value was **0.36776** (rounded up), minimum first gap above 0.463 and minimum h above 31.27. At zero boundary the largest difference from the printed E and Q was below $4.3\times10^{-11}$. This gives a global check with a substantial margin, subject to floating-point stationarity and computed eigenvalues. There is no interval enclosure of exact roots or spectral ordering. No rigorous floating-point certification is claimed.

At K=16 and Δ=32 the nested list illustrates the resource comparison. Each flag has dimension two. The exact encoded control needs neighbouring fields and flags up to two links away. The tested links use only their own flag.

| Links | Reduced dimension | Joined energy | Charge | Relative excess | Absolute binding error divided by B |
|---:|---:|---:|---:|---:|---:|
| 2 | 8 | 0.218553 | 0.227093 | 3.907% | 0.485% |
| 4 | 64 | 0.570754 | 0.597368 | 4.663% | 0.735% |
| 6 | 512 | 0.905710 | 0.951807 | 5.090% | 0.839% |
| 8 | 4096 | 1.285740 | 1.353495 | 5.270% | 1.028% |

The physical space grows as $2^{2m+1}$ before reduction. No larger local dimension, interaction range, register resolution or tuning is used as m grows. The simulated box is fixed only for this table. The theorem allows larger boxes. These four errors alone establish no asymptotic limit.

## Commands from the root

Tested with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. Keep assertions enabled.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
report=$(mktemp)
python -B explorations/overlap/test_p70.py > "$report"
python -B explorations/overlap/replay.py "$report"
for sc in bond-and-ports/{flags,split,walk,replay,bridge,certificate,gap} \
  bond/{holdout,witness,angular,flow,attack,controls,exchange} \
  relational-response/{test_dressing,model_checks,test_stamp,review_stamp,frontier} \
  one-stuff/a_dress_closure one-speed/b_blind_algebra unerasable-energy/record/algebra
do
  (cd "explorations/$(dirname "$sc")" && python -B "$(basename "$sc").py")
done
python tools/build.py
python tools/check.py
python tools/checks/rn_ads5.py
git diff --check
~~~

A fresh reader clarified the current per ring bond. We added explicit box and gap assertions to the second calculation. Run the loop in Bash for brace expansion. The 22 prior scripts all exited successfully. In particular the old split flags still miss by up to 0.994572% at fixed background, and the old side-lead probabilities still differ by 0.09973895. Those experiments measure different quantities. The physical checks leave open a protected source for a moving, closed quantum device.
