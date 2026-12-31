# Stationary NSNS response from the rank of the disk Ward map

31 December 2026 · OpenAI Codex. This targets the coefficient of the absolute cubic in the fixed-angle stationary value. The main result is a prediction for the **antisymmetric disk one-point function on the condensed branch**. It can be checked without computing a six-twist disk. We separate the Ward calculation, the action comparison and the quantum integral.

## 1. What the rank bound buys

Take the [finite-volume branch](STATIONARY.md) with the physical two-form already in the free boundary conditions. Work coefficientwise at fixed volume, in the interacting MSV pictures. Assume a BRST-compatible tree elimination as there. A kernel parameter here means one whose induced open variation is exact in the interacting complex. There are at least eight. A count of light fields at the uncondensed solution would be insufficient.

Let T be a zero-momentum R–NS or NS–R probe with arbitrary vector index and spinor. For example use the tensor product of c exp(−φ/2) S_α with the right-moving c exp(−φ) ψ^ν. At precisely zero momentum the Dirac, longitudinal and positive-mode conditions hold without a gamma-trace restriction. Use a BRST-closed parameter Λ as in STATIONARY §2. In [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632v2) (1.16) take these two closed entries, sum over open background insertions with factorials and take disk topology. The open partition with both entries on one side cancels the open BRST terms by stationarity. The partition with one on each side pairs T against the open shift. It vanishes on a kernel parameter by the one-closed descent. In the closed partitions only a three-puncture sphere can split off. In the notation of (1.5), with normalisations common to the two terms suppressed, this leaves

    { G [Λ,T]^c_sphere ; exp Φ }_disk + { [Λ,T]^c_sphere }_D = 0.       (1)

Here Φ is the stationary open field. In (1) place the empty-open disk tadpole in the second term as in MSV (1.13), or move its NSNS part once into the first. The two terms are essential. Two disks linked by a closed propagator have annulus weight.

* Same chiral sector as T. The sphere product tests the ordinary NSNS tensor one-point N. Place the one PCO on Y in the parameter, which gives the nonzero identity coefficient 1/4 in SWY units. The left two spin fields project onto the vector via the ten-dimensional chiral gamma matrix. The right NS matter fermion is unchanged. The BPZ test carries the extra c zero mode on the side where Y disappeared. There is no independent ghost scalar from this product. The two same-chirality spin fields have no scalar contraction and there is no sphere contraction between the vector on one half and the spin pair on the other. The right-handed test gives the transposed tensor. Changing the three-point lift on BRST-closed inputs changes only exact components. The stationary one-point functional kills these by (1.15–16) with one closed entry.
* Opposite chiral sector. The sphere product lies in the complementary RR picture. It is BRST closed by the sphere identity. Its image in the interacting picture has zero cohomology at this momentum. At level zero [Alexandrov–Sen–Stefański 2110.06949v1](https://arxiv.org/pdf/2110.06949v1) (E.5–10) gives 4F = p̸ A p̸ − p̸ E + D p̸, identically zero at p=0. This includes the two exceptional terms with a c zero mode. One can also see the selection directly. The canonical ghost-two RR ground state at pictures (−½,−½) is a product of two same-chirality spinors and carries only odd forms. The sphere inputs have two such spinors and one extra vector, hence even tensor parity. At zero momentum the sphere supplies no other vector. Nonzero levels are contractible by the closed b homotopy. This test uses finite ghost Fock states in the ordinary sphere product. It never applies inverse picture change to the massless RR sector. The **second** term in (1) consequently fixes the entire cross contribution on the original pair of branes. Its value cannot follow the condensate.

## 2. Calibrate the sphere product on each constituent

Normalise N by the unfluxed D-instanton tensor, so N_I=A I, A its tension. Absorb the relative phase of the left and right spinors into R so an isolated D-instanton preserves L=R. Write D₀ for the D3 tension times the four-volume, D=D₀(1+b²), with active plane fields b and −b. The D3 tensor is N₃=D O, O the relative vector gluing with O=I in the six DD directions. Write U for the relative spin lift on the parameters and U′ for its action on the other ten-dimensional chirality. Fix transpose conventions by

    Γ(O v) U = U′ Γ(v).                                               (2)

See [Green–Gutperle](https://arxiv.org/pdf/hep-th/9604091) (16–22) and [Di Vecchia–Liccardo](https://arxiv.org/pdf/hep-th/9912275) (3.62–69), (3.74–76), (3.90). Transposing O reverses the sign assigned to the two-form. The magnitude and relative sign below are calibrated on that same D3. The unrotated four-volume spin element V has sign + on the common eight spinors and − on the other eight. On the former U=exp(θ K), K²=−I, θ=2 arctan b. On the latter U=−I. This follows by taking the two half-spin angles in the two planes. In the opposite ten-dimensional chirality the same Spin(4) rule holds. A DD gamma preserves the Spin(4) block and a tangential gamma interchanges the blocks.

One can calibrate the cross current without choosing an independent RR normalisation. On either elementary disk, the cohomological open shift of the gluing combination vanishes. In the two-point test against the dual c∂c exp(−3φ/2) S′ the picture map gives a nonzero cη exp(φ/2) S′ term. The doubled spin two-point function gives the boundary spin reflection on the right-moving parameter. The D3 normalisation multiplies both chiral overlaps equally. All ghosts are the same on both sides. This is the [D315 §4](../d315/QUANTUM.md) overlap with the constant spin reflection retained. Thus the cross linear map in (1) is fixed on *every* R by requiring zero at L=R or L=U R respectively. The fixed RR disk functional is additive on the direct sum. We obtain, for every v and every kernel spinor,

    Γ(N v) L     = (A + D U′)      Γ(v) R,
    Γ(Nᵗ v) R    = (A + D U′⁻¹)    Γ(v) L.                             (3)

This derivation would fail if the cross term had an additional interacting RR projection, or if one used the geometric reflection formula for the unknown bound state. Equation (2) was used only on the two elementary branes.

## 3. Solve both tests before extracting the two-form

Spin(6) gives N_⊥=x I and zero off-blocks. At b=0 the branch starts at x=A+D₀. With any one DD unit vector, (3) becomes

    x L=(A+D U)R,    x R=(A+D U⁻¹)L.

Thus x² is an eigenvalue of (A+D U⁻¹)(A+D U). The branch at (A+D₀)² is separated from (A−D₀)² by 4AD₀. Only the common Spin(4) block is possible in the formal series. Projection to R is injective. Its image has dimension at least eight by the open calculation and at most eight by this equation. It is the entire common block. In particular

    x = M = √[A²+D²+2AD cos θ],        L = exp(φ K) R,
    cos φ = (A+D cos θ)/M,            sin φ = D sin θ/M.              (4)

These are the total central projector and its eigenvalue derived here as disk **source** data. They agree with [Maccaferri–Vošmera](https://arxiv.org/pdf/2103.04921v2) (4.18–21) after converting tensions. There has been no assumption that the branch attains a BPS energy.

For tangential v, Γ(v)R belongs to the other Spin(4) block. Therefore

    Γ(N v) = (A−D) Γ(v) exp(−φ K)     on the common block.            (5)

The four Euclidean Weyl matrices are a complex basis of two by two matrices, so this determines every component. In either active plane the antisymmetric coefficient relative to the same component of the isolated D3 is

    (D−A) sin φ / (D sin θ) = (D−A)/M .

The ratio is understood by continuity at zero. Normalise a test along (b,−b) by the isolated D3 value 2D₀b, which follows either by contraction of its reflection tensor or differentiation of its known disk partition function. The answer, with the two uncondensed branes subtracted, is

    I_B(b) = 2D₀ b [(D−A)/M − 1] = d/db [ M − A − D ].               (6)

The equality at right follows by differentiating M²=(A+D₀)²+2D₀(D₀−A)b²+D₀² b⁴. In particular the one-point calculation has **no b² term even on the one-sided condensed branch**. A symmetry rotating the two signs of the external field into each other would allow b|b| and would not suffice. The large-volume limit of (6) is −4A b/(1+b²)². The slope at zero is −4AD₀/(A+D₀), consistent with the known quadratic mass defect. This also fixes the sign after subtracting the reference. Equation (6) uses a difference of physical disk one-points with a single external state. Integrating it to obtain the *open action* needs a separate argument.

## Scope and independent tests

Run `python check_response.py`. A ten-dimensional Clifford representation checks the intertwiner and both Ward rows at rational rotations of both signs, including D₀=A at b=0, and detects a spurious quadratic current which preserves the entire transverse test. The differentiation, rationalised large-volume limit and slope checks are symbolic. The script cannot check the string identifications in (1).

The prediction concerns the stationary tree tensor. It does not equate a closed mark with the asymptotic open photon. The remaining step is the infrared comparison in [STATIONARY §4](STATIONARY.md) and the regulated test in [MATCH.md](MATCH.md). Nor does knowing the tensor suffice to integrate the quantum measure.
