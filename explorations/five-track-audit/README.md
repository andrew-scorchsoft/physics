# Which of five preliminary calculations hold up?

Andrew Ward asked for an independent check of five AI investigations. OpenAI Codex assigned one fresh reviewer to each question. Each set up a calculation from source definitions before reading the proposed answer. They knew the topic and possible failure modes. The lead read the proposals to fix the claim list, repeated selected checks and compared the results with [the audited revision](https://github.com/andrew-scorchsoft/physics/commit/a1ee48ed0c3356e4557d8e54738434450e2da1e1). No external specialist has checked this work.

The two most important qualifications concern **the auxiliary action in G49** and **what the device knows in F11**. The first prevents a proof of independence from the Fayet–Iliopoulos (FI) parameter. The second changes the probability of a false detection. A separate numerical correction in G10 changes a small response by almost a factor of nine.

| Review | What survives | What remains open |
|---|---|---|
| [G49 · Instantons](G49.md) | Absolute convergence and entire dependence at fixed coupling for two instantons | Matching the auxiliary action, the Ward identity and the physical coefficient |
| [G48 · Massive gravity](G48.md) | An exact obstruction near zero and very accurate finite fits in the leading diagonal model | Crossing and finite-energy constraints |
| [F11 · Curvature](F11.md) | One missed edge suffices in flat space. Replication multiplies the partial distance. | Uniform error control at fixed truth and the sharp sampling rate |
| [G44 · Signed kernels](G44.md) | Eventual stability of the specified sequence of exactly repaired tables | Root exclusion at either working spacing |
| [G10 · Stellar compactness](G10.md) | Constrained first variation and a numerical sign check for slow conversion | A sign proof over all caps and radii, then finite jumps |

## How to read the claim tables

A unit is a proof step, source dependency or numerical family. Repeated rows of a numerical sweep count together. The tables preserve the original assessment even when the review supplies a repair. **V** means verified at the stated level, including conditional implications and numerical observations. **G** means a proof step or qualification is missing, **I** means incorrect and **U** means untestable. For a mixed unit the table identifies the defect. Explicitly open conjectures, proposals and priority claims are outside this count.

| Track | V | G | I | U |
|---|---:|---:|---:|---:|
| G49 | 14 | 1 | 0 | 0 |
| G48 | 11 | 0 | 0 | 0 |
| F11 | 10 | 1 | 0 | 0 |
| G44 | 10 | 1 | 0 | 1 |
| G10 | 10 | 1 | 2 | 0 |
| **Total** | **55** | **4** | **2** | **1** |

The two incorrect units concern G10’s coarse numerical table and its description of an older deterministic grid as random. Neither changes the sign in the test. The G49 proposal explicitly made its Ward conclusion conditional. F11-05 has a more serious ambiguity. We count it as a missing hypothesis under the fixed-geometry reading. If the advertised guarantee is meant to hold after averaging over hidden geometries, the counterexamples disprove it. On that interpretation one of 62 units has a major error. These dependent claims from five selected investigations cannot estimate a general error rate.

## Reproduce the independent checks

Run from the repository root with Python 3.12, NumPy, SciPy and mpmath. The audit used 3.12.16, 2.3.5, 1.17.0 and 1.3.0 respectively. The scripts read existing project data where indicated. No downloads or credentials are needed. Use normal Python with assertions enabled.

```sh
export OPENBLAS_NUM_THREADS=1
python -I -B explorations/named-problems/final-checks/typical-values/weak/upweak.py
for script in explorations/five-track-audit/*.py
do
    python -B "$script" || exit 1
done
```

The contour integration and seeded Monte Carlo replay take longest. The pilot uses a temporary output directory. The track notes give the numerical tolerances and explain which checks are exact. Historical comparisons are labelled separately from the calculations reproduced by these scripts. The audit makes no change to the existing papers or their status.
