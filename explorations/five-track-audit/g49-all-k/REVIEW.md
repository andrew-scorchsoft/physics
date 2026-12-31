# Independent referee review: G49, PRs #151 and #152

30 December 2026. AI review by Claude (one coordinator, seven separate agents, some of them blind), requested by Andrew Ward. **No specialist has checked it.**
The review itself was read-only. This folder was added afterwards. No Mathematica was run.

Labels: PASS / FAIL / OPEN are verdicts on a claim. PROVED = written argument checked by a separate agent. NUMERICAL = evidence only.

## 1. Verdict

1. **The integral.** For the action the repo actually evaluates, the normalised two-instanton integral is 3/2 for every coupling and FI value. PASS.
2. **The printed action.** SWY's typeset (4.11) is not that action. It is wrong by a relative factor +i or -i under every index convention we tried, is not
   supersymmetric, and integrates to a clearly different number (about 0.41, or 0.04, depending on how indices are raised). So 3/2 does **not** follow from (4.11) as printed.
3. **Which action does string theory give?** PR #152 leaves this open. We found an argument that settles it, given the inputs in section 4: four-fermion disk
   amplitudes must factorise consistently in two channels. That forces the supersymmetric phases, which are the repo's. Two agents derived it separately, one blind.
4. **SWY's own coefficient** (p(2)/2 = 1 for c2/c1) fails twice: a power of k is miscounted, and the limit that gives p(2)=2 is not the undeformed integral.
   The corrected ratio is c2/c1 = 3/2, which is what Green-Gutperle predict. This is conditional on section 4.
5. **All k.** A written proof that the supersymmetric integral equals sum_{d|k} 1/d for every k survived three hostile AI reads with only fillable gaps.
   The formula itself is from 2001 (Dorey-Hollowood-Khoze), by indirect arguments.

## 2. Revisions

Baseline 92e73a62969b37ada3c032b2861d09cf8d4782b3. #151 head d397ca5aa7bf4cafde7148cb3453da2c83d84fef, merge 96b3f1424506e196d2cb9e836f3ea2fd604b8e73.
#152 head 1a2d0f2ded688ca6788f7512f1c724df7c8b4160. Live main de4a05e943f7eaad2e9a219b4a7a53aef30d62c4 (#152 is already merged there).
Diff of #152 from its base: 16 files, 775 insertions, no change to g49-finite-fi/ or papers/gravity/gravity-49. The earlier proof is unchanged.
SWY v1 PDF sha256 starts ea1d1bf5. Notebook commit 9b95641, sha256 starts da2a6e27; text inspected, not executed.

`python explorations/five-track-audit/g49-physical-phase/check.py`: **exit 0**, 1m40s, on Python 3.13.18, NumPy 2.6.0, SciPy 1.18.1, SymPy 1.14.0
(they recommend 3.12 / 2.3.5 / 1.17.0 / 1.14.0). Differences: version strings, timings, last digits of floating diagnostics. Exact results identical.

## 3. Claims

Run everything with `python check.py --slow` in this folder, or one script from inside its own subfolder. Line numbers refer to the pinned #152 head.

| # | Claim | Verdict | Severity | Sources and code | Witness | Reproduce |
|---|---|---|---|---|---|---|
| 1 | Prior proof unchanged by #152 | PASS | - | git diff | empty diff on both folders | `git diff 96b3f142 1a2d0f2d -- explorations/five-track-audit/g49-finite-fi papers/gravity/gravity-49` |
| 2 | Time axis: lower X_0 contraction, sigma^4 = -1 | PASS | - | SWY (3.11), (A.1), (A.2), (A.6); wick-axis-check.py | sigma^4=+1 breaks six 4i generator components | phase/act.py, cov.py |
| 3 | Sampler = corrected action | PASS | - | (4.9), (4.12); bridge.py | explicit congruence, 44x72x72 entries, max error 1.6e-14, 1,856 nonzero, det +1. A second integer model agrees to 2e-12 | ward/map_newmc.py |
| 4 | Literal (4.11) = sampler | FAIL | Critical | (4.11); g49-finite-fi README row 13 | l q = -i or +i always; needs 1. 0 supercharges instead of 8 | ward/family.py; phase/t11.py (several minutes) |
| 5 | "Rank 24 against 40" as the witness | PASS, narrow | Minor | g49-finite-fi README l.103 | True for kappa=1. With kappa=+-i the literal matrix has rank 40 there. The factor of i is the convention-proof obstruction | literal/rankw.py |
| 6 | Literal integral "not evaluated"; pointwise mismatch need not change it | now evaluated: it differs | Important | #152 README l.19 | Ratio to sampler at C=1, h=0: (l,q)=(1,-i) 0.275(27)+0.040(12)i; (-1,i) 0.0243(3)-0.0088(1)i; (1,-1) 0.218(1). NUMERICAL, two samplers | literal/an.py; ward/mcan.py |
| 7 | #152 derives the transverse sign from (4.9) and (A.1) | FAIL as derivation | Important | wick.py; #152 README l.33-39 | C10 -> -C10 passes every assertion in wick.py but flips the sign. It is read from (A.10) | phase/mut.py ../../g49-physical-phase/wick.py |
| 8 | Flipping six transverse gammas survives the algebra tests | PASS | - | challenge.py | it does, and then fails SUSY and factorisation | phase/cov.py, tree.py |
| 9 | Published mixed disks fix the common basis | OPEN from text alone | Critical | (2.20), (2.25-26), (A.36-43) | (2.20) mass vertex rederived. The OPE needed for (2.26) is not printed. No repo script evaluates a disk | reviews/phase-first.md |
| 10 | Physical phases are the supersymmetric ones | PASS, conditional | Critical | new argument, section 4 | correlator z13/(z12 z23): equal residues. Corrected 24/24 and 48/48 components agree; printed gives ratio +-i | phase/tree.py; phase/fact.py |
| 11 | Six-block equivalence, both directions | PASS (PROVED) | - | selection.md; PHASE-TEST.md | shorter independent proof. Assumes U(2) colour replication: one more ratio must match otherwise | ward/split.py, family.py |
| 12 | Cubic Fierz identity selects the phase | FALSE (repo does not claim it) | Note | - | 8 solutions for every nonzero phase. The bosonic action does the selecting | ward/family.py |
| 13 | DHKM (10.50-70) imply the symmetry here | OPEN | Moderate | selection.md l.27-43 | they give the form only. (10.70a) chi^4 sign is wrong and the D term is off by 2; repo says so | reviews/ward.md, section 3 |
| 14 | Supersymmetry alone fixes 3/2 | FALSE | Important | selection.md l.31 | V+k\|T\|^2 keeps all 8 charges, multiplies Z by (1+32Ck)^(-3/2); k=3/(32C) gives 3/16. Repo has the deformation, not this consequence | reviews/ward.md, section 3 |
| 15 | Ward identity, trace insertions, singular matrices | PASS (PROVED) | - | ward/WARD.md | blind exact solve: nullity 8 of 3168, checked over Q; current checked at a rank-70 zero of Pf | ward/exact_ward.py |
| 16 | Absolute convergence, zero flux, scaling | PASS (PROVED) | - | tail/REPORT.md | weakest direction chi centre, R^-6; minors cost at most R^3. Uniform only on compact FI sets | ward/valleys.py |
| 17 | Local limit gives 3/2 | PASS (PROVED) | - | core/REPORT.md | blind density 192 z^4/(4x^4+z^2)^3 integrates to 1.50000000000. Bulk 3/2 + boundary 1/2 = 2 | local/eh_run.py |
| 18 | Local limit selects the phase | FALSE | Note | g49-finite-fi README l.79 | phases 1,-1,i,-i all give 3/2 there. Only FI-constancy distinguishes them | local/eh_run.py |
| 19 | k^(-7/2) in (4.14) should be k^(-5/2) | PASS | Critical for SWY | (4.14), (4.17), (4.21) | k^2 . k^-4 . k^-1/2; independently from two far-apart instantons | local/norm.py |
| 20 | Printed (C.8), (C.9) signs | FAIL (PASS for audit) | Moderate | (C.3), (C.8-9) | needs -IJ. Notebook already has it. Notebook skips the mu w Psi term | literal/ij.py |
| 21 | (4.19) positive exponent | FAIL | Minor | (4.18-20) | exp(-2kC J^2) for the printed source; fourth moment unchanged | local/norm.py |
| 22 | c2/c1 = 3/2 | PASS, conditional | - | (4.14-24) | needs 10, 14's normalisation, 19 and section 4 | - |
| 23 | Absolute amplitude | OPEN | Important | (3.3), (4.22-24) | see section 6 | reviews/normalisation.md |
| 24 | normalisation.py's "conditional ratio 3/2" | tautology | Minor | normalisation.py | hard-codes 3.2^18 pi^23 C^6 and divides | read the script |

Also: (3.4) prints 2^-6 where the chain needs 2^-2. susy_scope.py reuses the earlier elimination code (disclosed). In an earlier test the ideal angular pilot has infinite variance (disclosed).

## 4. Strongest if-then theorem

**Theorem (PROVED for k=2; for all k see PROOF.md and its status).** Take the k-instanton matrix integral on the real cycle, with SWY's bosonic action
including its U(1) D-term normalisation, and fermion couplings satisfying l=q=1. Then for every C>0 and every real FI triplet it converges absolutely, does not depend on the
FI parameter, and equals (4.23) with p(k) replaced by sum_{d|k} 1/d. At k=2: Z2 = 2^23 pi^23 C^6 x 3/2.

**Physical corollary (conditional).** If also
(a) disk amplitudes obey free-field D=10 exponents, GSO chirality, Fermi statistics, disk cyclicity and exp(disk)=exp(-S), with SWY's positive kinetic terms and hermitian chi, a;
(b) SWY's leading external disks and measures hold with the centre-of-mass power corrected to k^(-5/2);
(c) the time-contour phase treats all k^2 modes alike and the k-instanton fermion ordering is the stated one,
then c_k/c_1 = sum_{d|k} 1/d, and c2/c1 = 3/2.

Input (a) replaces "the action is supersymmetric". It is a separate route, not a separate principle: GSO spin fields carry supersymmetry inside them.

## 5. Smallest unresolved input, and what would falsify this

**Smallest unresolved input:** a specialist (or the authors' coefficient map) confirming the relative factor of i between the lambda-lambda-chi vertex and the
mu-bar mu chi, mu-bar w lambda, mu w-bar lambda vertices. One disk correlator, <lambda lambda mu mu-bar> in the -1/2 picture, decides it.

**It would be falsified by any of:**
- that correlator having residues in ratio other than +1;
- a direct finite-coupling evaluation at k=2 away from 1.5 (present: 1.602 +- 0.073 mine, 1.513 +- 0.028 separate run), or at k=3 away from 4/3 (never run);
- an extra U(1) double-trace term |Tr W|^2 in the action at the same order;
- a contour phase that differs between k=1 and k=2.

## 6. Absolute prediction?

None that is testable. Conditional on SWY's one-instanton amplitude,
A_k = 4 pi^4 alpha'^4 tau_2^-2 exp(2 pi i k tau) X_k K (s^2+t^2+u^2), X_1=1, X_2=3/2. The powers of 2, pi, tau_2 and alpha' were recomputed and pass, apart from the k power.
The phase is an assumption. We cannot see this in any experiment. The test is internal: whether S-duality holds.

## 7. All-k proof

[PROOF.md](PROOF.md) is the current text. The idea: glue a metric that is exactly a product whenever clusters separate, so its Euler form has compact support. Copy it to a
compact generalised Kummer manifold, where the answer is k^3 sigma_1(k), made of k^4 equal pieces. Divide: sigma_1(k)/k = sum_{d|k}1/d. Then show that the true metric gives the
same integral, and that the matrix integral reduces to it.

| k | Independent numerical bulk integral | Claimed |
|---|---|---|
| 2 | 1.50006 | 1.5 |
| 3 | 1.334 +- 0.003 | 1.3333 |
| 4 | 1.773 +- 0.053 | 1.75 |

Three referees read the [first version](reviews/proof-first-version.md): [the whole proof](reviews/proof-full.md), [convergence](reviews/proof-convergence.md) and
[localisation](reviews/proof-localisation.md). None found a step that changes the value. They found an incomplete constant and several steps that were asserted, not argued.
PROOF.md writes those in. README.md says who has read it since.

Prior work: Dorey-Hollowood-Khoze hep-th/0011247 (1.12) and hep-th/0105090 (4.8) state the formula. The second derives it from Green-Gutperle, so it cannot test Green-Gutperle.
Hollowood hep-th/0202197 at (5.28) says it "has not been explicitly evaluated for all k". We found no earlier proof (INSPIRE, arXiv, OpenAlex, Zenodo, web; 30 December 2026).
**Must be read before any novelty claim:** B. J. Wuebben, Zenodo 10.5281/zenodo.25582954 (23 December 2026). Its abstract describes a similar two-scale cluster argument on the
same spaces. Zenodo returned "too many requests" (429) three times, the last after a seven-minute wait, so we have read only the abstract. It might already contain part of this proof.

## 8. Not run, not read

- Mathematica notebook not executed. Only SWY v1 exists.
- No direct Monte Carlo of the full matrix integral at k>=3. No bulk check at k>=5.
- No two-picture OPE with twist fields. The factorisation route avoids it.
- Eguchi-Gilkey-Hanson 1980 and Joyce's book not opened. MathSciNet and zbMATH not searched.
- The 25 outside-tube classes at k=2 were checked by exponent, not constant by constant.
- Some agents saw the repo's answer before their second phase. The blind parts were: the normalisation and local integral, the Ward solve, the first phase derivation and the second factorisation derivation.

## 9. One-page summary for a specialist

**Setting.** k D-instantons on one D3-brane, leading D^4F^4 amplitude, following Scheinpflug-Wang-Yin (SWY) arXiv:2602.21281v1. They find c_k/c_1 = p(k)/k, against the
Green-Gutperle value sum_{d|k} 1/d. At k=2: 1 against 3/2.

**Findings.**
1. *Measure.* With orthonormal U(k) generators, the centre-of-mass Jacobians are k^2 (four translations), k^-4 (eight odd partners) and k^-1/2 (group volume), so (4.14) should
   carry k^-5/2, not k^-7/2. Factorisation into two distant instantons agrees. Then c_k/c_1 = X_k, the centred integral normalised by (4.23) without p(k).
2. *Limit.* The equivariant value p(k) is a total Euler number. The undeformed integral is the bulk Gauss-Bonnet integral. At k=2, 2 = 3/2 + 1/2 (boundary).
   At k=2 the regulated residue is 2 + m(m-eps)/(2 eps1 eps2), so m -> 0 does not commute with removing the regulator.
3. *Action.* Let l = c_ll c_tt/c_tl^2 and lq = c_ll c_mm/(c_1 c_2), normalised to 1 at the supersymmetric point. As typeset, (4.11) has lq = -i or +i for every raising rule.
   It has no constant-parameter supercharge at k=2; the corrected action has eight. Numerically the typeset phases give about 0.27 or 0.026 (modulus) times the supersymmetric integral at zero FI.
   The likely origin is C_(6) = -i in (A.10), dropped from the adjoint chi vertices.
4. *Phase from the worldsheet.* In the -1/2 picture one component of <lambda lambda mu mu-bar> is K z13/(z12 z23). Equal residues in the chi and w channels, matched to exchange with SWY's
   kinetic terms, give lq = 1. The same method on <lambda lambda theta theta> gives l = 1. Colour transposition flips the sign of c_mm together with the relative sign of W and [a,a].
5. *Exact value.* With l=q=1: absolute convergence, exact FI and coupling independence by a Pfaffian Ward identity, and reduction at fixed nonzero FI to the Euler density. k=2 gives 3/2.
6. *All k.* The bulk integral on the centred Hilbert scheme is sigma_1(k)/k, by a cluster-exact metric and comparison with the generalised Kummer variety. The write-up is in PROOF.md.

**Conclusion, conditional on SWY's external normalisation and contour:** the disagreement with Green-Gutperle disappears at this order. This does not prove S-duality or the full modular function.

**What we ask a specialist to check first:** the relative factor of i in item 4. **Second:** whether the time-contour phases for k^2 modes are uniform in k.

**Known before us:** the formula and the bulk/boundary split (Dorey-Hollowood-Khoze 2001); 3/2 on Eguchi-Hanson. No priority is claimed. No specialist has checked this. All derivations here are by AI.
