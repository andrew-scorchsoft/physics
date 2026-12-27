# What adds across boosts?

27 December 2026. **PROVED** for the end-to-end maps and limits specified below. No locality or independence between probes. There are three different counts.

## Conventions

Use [Gravity 23, §2 and Appendix A](../../../papers/gravity/gravity-23/manuscript.tex), with CPTP replacing the PPT condition. The response is at least r, excess heat at most q for one time placement per transformed cell in a run of length T. All placements can be chosen measurably (or use a countable dense set of times and arbitrarily small slack for continuous data). Include all spatial translations. Write ℓ=1 for one boson and 2 for a boson pair. No g or heat condition for singles. Use independent tests of one fixed channel, not a different law for each boost.

Use continuous compact packets, supported in the forward half-space after the fixed preliminary boost of Appendix A if needed (rescale t₀ accordingly). For massless fields avoid zero and a common backward cone, with common direction in one dimension. Write

    Γ=T/t₀,    M=V_d (Γ²−1)^(d/2),    C_h=(2π)^d ⟨E^(−d)⟩_h,
    Σ=C_h+C_g  (C_h alone for singles).

M is the Appendix A measure of the family, with V₁=1, at Γ>1. Divide by M only for M>0. Put w for the total vacuum population on the packet span and c=1/(1−|⟨g,h⟩|) for independent packets, c=1 for coincident modes or singles. Then w≤c(x+y) for x=n_h, y=n_g (y=0 for singles). Put s=‖Y†0‖² as in [ONE](ONE.md).

## 1. A sum of separate tests

In the infinite field write G₀ for final vacuum particles per volume. On averaging over the boost family, mean(x+y)≤z=Σ G₀/M by Appendix A. Put B̄ for the average of the normalised Bell negativities, each measured on the respective packet span. Average the one-cell estimate in ONE, using Cauchy–Schwarz on the second term and concavity of the square root on the first. This gives

    r ≤ √[s(c z+2 B̄)] + √[(1+c) z(1+q+z)].                   (1)

Use q=0 for singles. Thus M B̄≥M r²/(2s) in darkness. At B̄=0 use the sharper original PPT bound from [SMOOTH](SMOOTH.md) and Gravity 23. This average describes alternative experiments. It is **not** the entanglement of a single state.

## 2. A joint experiment

Take a periodic box of volume V with a normal channel and finite mean total vacuum count G. The cell family now includes spatial translations throughout the box with measure d^dx. Write dλ=d^dx dM, L=VM, and let F_h be an upper bound on the norm of ∫ |h_λ⟩⟨h_λ| dλ. Time placements are chosen before spatial translations. The frame bound is the ingredient that prevents counting the same output repeatedly.

For fixed T, sample the continuum packets on the momentum lattice with weights 1/(2E_k V), normalise and apply the shifts as phases. Spatial integration kills all off-diagonal momenta. At each k the remaining diagonal is at most

    (1+o(1)) ∫dM |h(Λ⁻¹k)|²/(2E_k) ≤ (1+o(1)) C_h.

This uses precisely Appendix A, including its 2π factors. Spin rotations give the same estimate by bounding a rank-one matrix by its trace. Normalisation errors vanish uniformly by compactness at fixed Γ. For dependent packets sample identically up to phase. Otherwise c and s have uniform o(1) errors. Thus F_h=C_h+o(1) is allowed. Use analogous F_g and now put z=(F_h+F_g)G/L. Take uniform upper bounds on c,s in the box. Integrating number expectations gives mean(x+y)≤z, since second quantisation preserves this positive form inequality. Equation (1) holds with these constants. We assume the box responses and heat bounds, allowing vanishing uniform errors in the limit. A box is a regulator, not a Lorentz-invariant space. The density statements about channels require such a realisation. A list of continuum marginal states alone does not specify a sequence of global channels.

### Exactly dark

For E the supremum of one-use output negativity over unrestricted finite references, and k the corresponding maximal Schmidt number, [JOINT](JOINT.md) gives

    2E ≥ S,       k ≥ 1+S,       S ≥ L r²/(ℓ F_h).             (2)

Indeed take A the vacuum interference operator C there projected onto the ℓ-particle sector and S=‖A‖²_HS. Each response squared is bounded by ‖A†Y_λ†0‖². On that sector |Y_λ†0⟩⟨Y_λ†0|≤n̂_{h_λ}, since after removing h at most one quantum remains. Its integral is ≤ℓ F_h I by the frame bound. Take the trace against AA†, or finite sections and monotone limits. This last count works for allowed fermion pairs too. In particular

    liminf E/(VT) ≥ r² M/(2 ℓ C_h T).

This is a joint lower bound for one use. Unlike (1) it survives the objection that the inputs overlap. The field construction in JOINT attains the power of Γ for pairs. The same construction needs only logarithmically many qubits in VΓ^d and has zero log-negativity density. A fixed qubit never sees an extensive negativity and half diamond distance is at most one.

### Positive glow

For the **same global channel**, the following bound uses no higher moment.

    (1+2E)(ℓ+G) ≥ (L/F_h) [r−√((1+c)z(1+q+z))]₊².          (3)

For singles one may drop the square-root subtraction entirely. Here [·]₊ means positive part. The factor G is the **total** count, not the density.

Proof for a finite quadrature with weights w_i summing to L. Let A_i be Y_i followed by projection onto the vacuum of the packet span alone. It lowers total number by ℓ, and A_i†A_i≤n̂_{h_i} by the same argument as above, leaving spectator modes untouched. By ONE the mean modulus of the compressed responses is at least the positive part in (3). For singles one may instead use A_i=a_{h_i} directly, with no subtraction.

Use the input Σ√(w_i/L) |i⟩ψ_i with phases aligning the compressed responses. Write U for the dilated vacuum, W for the dilated input, ρ for the output including the reference and N for total number. Define B=Σ√w_i A_i⟨i|. Then |⟨U,BW⟩| is √L times the mean compressed amplitude. Cauchy–Schwarz with (ℓ+N) on U gives

    |⟨U,BW⟩|² ≤ (ℓ+G) Tr ρ B†(ℓ+N)⁻¹ B.

The witness on the right, transposed on the reference, has norm at most F_h. On number sector n≥ℓ its quadratic form on vectors v_i is

    (1/n) Σ_ij √(w_i w_j) ⟨A_j v_i, A_i v_j⟩.

Its absolute value is bounded by (1/n) Σ_ij w_j ‖A_j v_i‖² ≤ F_h Σ_i ‖v_i‖² by exchanging i,j in Cauchy–Schwarz. Lower sectors give zero. This proves (3) by trace duality. For unbounded singles take finite total-number sections, then use boundedness of the weighted operator and finite vacuum mean to pass to the limit. To integrate, use finite quadratures approximating the frame matrices in norm and the mean compressed amplitude. This is possible by simple-function approximation of the joint integrand, or empirical averages (the packet momenta in the fixed box occupy a finite band and the compressed amplitudes are bounded). The required reference size may grow. For singles with unbounded A_i the amplitudes themselves are bounded by √(1+G) by ordinary CP. The estimate holds for each quadrature before the limit.

For fixed T with G proportional to V, (3) need only force order one E. [THERMAL](THERMAL.md) shows why that matters. There is no general positive lower bound on a sum of glow density and joint negativity density at nonzero r. Zero limiting density alone need not have the consequence of exact darkness. A bounded total G would still force extensive E.

## 3. What time means

At exact darkness (2) grows as T^d per volume, or T^(d−1) after division by time. For d=1 the latter floor stays finite. Equations (1)–(3) include switching. They assign no positive fraction to steady production or to the interior. A memory may store the input, then implement the whole map at switch-off. In the dark example all vacuum production, including switching, is zero. A bounded boost range replaces Γ by its minimum with that cutoff. The count is for flat space, free output packets, no backreaction. No infinite steady entanglement-production rate follows.
