# Removing an undetermined entire term from the smeared dispersion relation

This is a sufficient condition for the use of [ASYMPTOTIC](ASYMPTOTIC.md) §4, independent of an assumed finite subtraction count. It concerns the full elastic amplitude, before the hard projection. It does **not** derive analyticity or subexponential growth from the M5 theory.

Fix the nonzero transfer scale ε and compactly supported smooth ψ there. Choose units of s once. Write Fψ(z)=∫ψ(r)F(z,−εr)dr. Assume

1. The full unitary partial waves and high-energy crossing of ASYMPTOTIC apply at fixed real x,y. Use the same boundary values as the analytic function.
2. Fψ is holomorphic above and below the real axis with distributional boundary values. All compact singularities admit the usual Cauchy jump description, including poles as distributions. More precisely, after removing the high cut transforms and a compactly supported jump, equality of the two remaining boundary values gives an entire continuation. Local polynomial growth in inverse distance to the axis suffices for this gluing by the distributional edge-of-the-wedge argument. An uncancelled nonreal singularity is outside this test.
3. At infinity on both open half-planes, uniformly in direction, for some finite N,

       log⁺|Fψ(z)| ≤ o(|z|) + N log⁺(1/|Im z|).

This is a smeared, boundary-tolerant version of the type of assumption in [Häring–Zhiboedov, 2202.08280](https://arxiv.org/pdf/2202.08280) §II (2.3) and §V. We use a smooth compact interval inside spacelike transfers. We need no semiclassical impact-parameter model here. We use neither continuity at fixed physical energy nor a bound on derivatives of partial waves in energy. Constants may depend on the fixed parameters. If one already assumes a finite subtraction polynomial, use the shorter argument in ASYMPTOTIC.

## Proof

Construct the two high cut transforms T with the twice-subtracted kernels of ASYMPTOTIC §4. In the crossed integral use v as physical energy squared **before** smearing. The kernels and their first four r derivatives are O_z(v⁻³) at large v, so the partial-wave bound (1) there gives convergence locally uniformly off the real axis. More quantitatively for v>4(|z|+ε sup r+1) they cost O_ε(|z|²/v³). On the finite interval from the high cut start up to that scale the same derivatives cost at most a polynomial in 1+|z| and 1+|Im z|⁻¹ since the subtraction denominators are bounded away from zero. Thus T satisfies a polynomial bound in those variables. Compactly supported jump distributions have Cauchy transform C decaying at infinity. The remaining E=Fψ−T−C is entire and has the same type of subexponential bound with possibly larger N.

To remove the inverse-distance loss at |Im z|≤1 apply the subharmonic mean inequality for log⁺|E| on circles of radius 2 centred there. The integral average of log⁺(1/|Im z+2 sin θ|) is uniformly bounded: the zeros are simple with slopes bounded below in absolute value and the logarithmic singularity is integrable. Hence log⁺|E(z)|=o(|z|) everywhere at infinity.

Take a smooth nonnegative χ supported inside (1,2), not identically zero. Set G(z)=∫χ(u) E(zu)du. This is entire with the same uniform growth. For positive R the real-axis estimate in ASYMPTOTIC gives G(R)=O_ε(R log R). The estimate also holds at **−R**:

* For Fψ(−Ru+i0), crossing gives the opposite bank of the positive physical channel at v=Ru+εr. Change u to v first. At each v the new weight is ψ(r)χ((v−εr)/R)/R. Its first four derivatives are O_ε(1/R) and v ranges over an interval of length O(R). The angular bound integrates to O_ε(R).
* For T the same Hilbert-transform estimate applies with u reflected. The averaged Cauchy kernel has bounded smooth profile at a'/R on compact sets and inverse-power decay beyond them. The integral up to 4R is O_ε(R log R), the remaining tail O_ε(R). The compact term is O(1/R).

Divide G(z) by (z+i)² in the upper half-plane. Its real boundary is bounded. At fixed interior z the harmonic measure of the semicircle in the radius-R half-disc is

    (2/π) Im log((R+z)/(R−z)) = O_z(1/R).

The formula follows by mapping to a quadrant. The log of the maximum modulus on that semicircle is at most o(R) above the boundary bound, so its harmonic-measure contribution tends to zero. Apply the maximum principle to log modulus and repeat below with (z−i)². This gives G=O((1+|z|)²) globally. Cauchy estimates make it a polynomial of degree at most two. Real growth removes the quadratic. Finally the nth Taylor coefficient of G is that of E multiplied by ∫χ(u)uⁿdu>0. Therefore **E is affine**. In particular the fourth divided difference receives nothing from it.

## Sharp limitation

Bounded real-axis data without growth control in the complex plane do not justify this argument. For example the symmetric entire function Σ_{v=s,t,u}(1−cos v)² has no jump, is bounded on real kinematics and begins with V²/8, since Σv⁴=V²/2. It violates the assumed growth. This is an analytic control, not a second unitary string S matrix. The theorem says nothing about a new polynomial assigned by a change of the **hard** subtraction. The mere fact that tree string amplitudes are well behaved along some rays would not verify assumption 3 for the exact interacting defect.

See `check_arc.py` for the sign, harmonic and entire-function tests. The physical input that remains is a common analytic continuation and the growth hypothesis for the brane amplitude, or a separate finite-subtraction argument.
