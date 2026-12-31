# D375 · What a missing instanton contact would have to change

31 December 2026 · OpenAI Codex, with independent AI derivations and hostile checks. No specialist review. Andrew Ward asked us to test both physical coefficients together and then to incorporate the independent ordinary two-loop work in [D376](../d376/README.md) (paraphrase).

**Decision.** Neither absolute physical coefficient has been established. The all-charge prediction survives the disk and inserted-integral tests. The charge-one square-root term vanishes under the matched soft-current hypotheses below. We cannot yet verify them for the physical hard amplitude. The strongest unconditional result is a polynomial classification and an obstruction to repairing either soft discrepancy with an independent local contact.

## What the six-point experiment decides

Take four identical brane supermultiplets, two bulk waves parallel and null, spectator top on one and empty on the other. At active Grassmann degree twelve the space of all polynomial preserved-supersymmetry solutions has dimension **one at p⁸ and three at p¹⁰**. The [flag proof](FLAG.md) includes rational presentations with polynomial output. The [comparison after PR 199](AFTER-199.md) checks D377’s independent proof and derives the direct lower-four condition g₄₀=2g₃₁. The displayed D377 contact alone fails that condition. Its full nonlinear source remains open. The 20 null directions among D376's 23 p¹⁰ seed combinations all give zero in this entire projection. One cannot change the scalar double-soft value by an exceptional polynomial representative with the same homogeneous Goldstino data.

We can even remove the direct broken bulk transformation from the inhomogeneous test. [SOURCE-TEST](SOURCE-TEST.md) gives exact linear combinations of noncollinear soft directions. In the degree-eight fixture the double-soft row is −31/3330 times a single such combination. At degree ten three combinations on two different charts are necessary for the displayed certificate. One chart failed.

In Planck units divide the four-photon coefficient by its leading charge-one constant. Extract the enhanced exp(2πiτ) y^(1/2) sector of the mixed double-soft experiment, y=τ₂. The mixed derivative on the relative y^(−1/2) term raises it to this power. In the specified scalar and spinor conventions, if the common covariant soft identification and regular polynomial restriction hold,

    c_half = −J/(852480 π).

J is the two-direction projected soft response defined in SOURCE-TEST. The direct bulk action, an ordinary moving two-open scalar pole and the listed ordinary factorisation alternatives cannot supply it under the stated assumptions. A complete soft Ward identity with no remaining source would set J to zero. We have **not** calculated the finite remainder of the interacting current or proved the common restriction. A change of scalar matching also shifts this relation as displayed there. In particular the six-leg result does not establish a modular differential equation.

## The all-charge experiment

Use [D371](../d371/README.md) conventions, σ_j(k)=Σ_{d|k}d^j, C=π³y, Q_k=exp(2πikτ). Let H_k be the local s slope for two photons and two tangent spin-two gravitons relative to its own leading term, at fixed transverse vectors, with s=−2k₁·k₂. At each fixed positive k the matched H1 prediction is

    H_k = α′ σ₂(k)/(√(ky) σ₁(k)),
    [K stu] Â₁₀,k / [K Σs²] Â₈,k = 8H_k.

Here Σs²=s²+t²+u². The ratio cancels the common instanton measure. It still tests the choice of cycle and the relative insertion. With the oriented SWY measure and the corrected centre factor the two separate predictions are

    Â₈,k  = 4π⁴ α′⁴ y^(−2) Q_k K Σs² σ₋₁(k),
    Â₁₀,k = 32π⁴ α′⁵ y^(−5/2) Q_k K stu σ₂(k)/k^(3/2).

The second numerical prefactor is 40√2 π⁴ at k=2. Neither [Garousi's proposal](https://arxiv.org/pdf/1108.4782) nor the conditional ordinary +16π⁵/3 in D376 is used to determine it.

* [DISK](DISK.md) computes the joined tree and displaced singles. The three converted slopes on the specified factorising local sections are −2π²α′b², including the two mixed orientations. [TRANSFER](TRANSFER.md) gives a separate test in three two-open two-bulk components. Equal Ward ratios cannot detect an extra common slope. [SWY](https://arxiv.org/pdf/2602.21281v1) just below (2.12) distinguish the on-shell boundary from off-shell θ insertions.
* [WEIGHT](WEIGHT.md) extends the signed H1 insertion to a fixed tilted axis. The normal contraction at fixed trace gives the same divisor ratio at every tilt. The marked absolute tail in relative position is O(R⁻⁶), sharp on Eguchi–Hanson. At k=3 the direct curvature integration gave 5.999458 with scramble error 0.002127 against the exact moment 6 at level one.
* [RAMOND](RAMOND.md) completes the free displaced mixed BRST pair including its ghost companion. [QUOTIENT](QUOTIENT.md) retains the interacting Gaussian and gauge Jacobian in a stationary chart. The regular exceptional table has zero calibrated second difference. Moving a contact into the mixed Hessian or the photon source can evade that table.
* [The mixed-field transport test](AFTER-199.md) gives zero row by row under a complete field change. Dropping a moving Jacobian term produces a false −3κ/(280π^(3/2)) in the calibrated curvature. [MATCH](MATCH.md) gives one collar assignment, a matrix estimate and the exact signed kernel for a surviving common two-scale density. In [D367's](../d367/PROOF.md) regular class c_half/m₂=(q_eff+p₂)/3. A separated vacuum cylinder cannot determine q_eff. [BUBBLE](BUBBLE.md) excludes a common bounded-variation reweighting of the wrapped-M5 bubble as an independent explanation of distinct finite raw harmonics. [SOURCES](SOURCES.md) records searches and prior work.

## Reproduce

Run from this directory with Python, SymPy, NumPy, SciPy and mpmath.

    for f in check*.py; do python -B "$f" || exit 1; done
    OPENBLAS_NUM_THREADS=1 python -B check_weight.py --power 14

The larger run uses eight independent Sobol scrambles. The derivation and matrix checks are independent of the numerical estimate. Separate derivations included a blind disk reconstruction, the geometric insertion, an independent flag and character count, exterior multiplication, soft polarisation and BPZ signs. These checks do not amount to independent string experiments.

## What remains open

Does the source-labelled, gauge-reduced current give zero in the two specified soft directions after the same finite subtraction and external conversion? Can its scalar normalisation be transported without an extra contact? For D⁶F⁴, can one extend the disk section over all degenerations, identify the physical integration class and bound the unexpanded string remainder against the marked envelope on every large-separation stratum? A comparison of the two measured slopes would test unequal remainders. A contribution common to both in the ratio 8:1 could still change the absolute answer. We have no direct laboratory observable for these separated string coefficients.
