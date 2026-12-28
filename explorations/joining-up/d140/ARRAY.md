# D140. The cost of a spatial array of local controls

28 December 2026. **Claim in three spatial dimensions.** Fix a translation covariant local matter net on Minkowski space in its irreducible vacuum representation. Write H for its positive energy and assume the spectrum condition. Use normal states and c=ℏ=1. Let A_x be any weakly measurable family of self-adjoint contractions in double cones of radius r about (0,x). They need not be translates of each other. Set B=∫g(x) A_x dx for real bounded compactly supported g. For any vector ψ of finite mean energy, including spectators,

    |⟨ψ,(B−ω(B))ψ⟩|
       ≤ C ‖ψ‖ √⟨ψ,Hψ⟩ r [ D(|g|)^(1/2) + r ‖g‖₂ ],              (1)
    D(b) = ∫∫ b(x)b(y)/|x−y| dx dy,       ω(B)=⟨Ω,BΩ⟩.

H acts on matter only. The constant is independent of the matter dynamics, the family, the state and r. Complex coefficients and contractions are allowed up to constants by splitting real and imaginary parts. The same estimate up to a constant holds with a spectator contraction multiplying B−ω(B): polarise (1) between ψ and the adjoint spectator contraction applied to ψ. Purification handles mixed states.

**Credit.** [Shaibat, Lemma 2, equation (2) and the flat comparison on pp. 3–4](https://hexagonmath.org/pdf/2612.03016v1) supplies the positive-generator method, smoothing and radial comparison. Applying a single-cone bound separately under the integral costs order √r at fixed g. Keeping the double commutator of the entire array, including when removing smoothing, gives order r. The estimate concerns matter at one instant, with translations of its reference net, independent of the driven dynamics.

## Small translations

For G=H or H±P_j and a smooth bounded self-adjoint operator C₀, positivity gives

    |⟨i[G,C₀]⟩|² ≤ 2 ‖[C₀,[G,C₀]]‖ ‖ψ‖² ⟨G⟩.

Indeed the expectation of G after exp(itC₀) has globally bounded second derivative and is nonnegative. Minimise its quadratic upper bound, then approximate form-domain vectors by spectral truncations. Smooth means norm smooth under translations. Subtraction controls spatial derivatives since 0≤H±P_j≤2H.

Write B_s for B smoothed with a real nonnegative unit-integral spacetime bump scaled to s, 0<s≤r. Use a fixed smooth compact profile. This is an integral of operators localised in cones of radii ≤C r with derivative norm ≤C/s. For every common spacetime translate of B_s the double commutator norm is bounded by

    C/s ∫∫_{|x−y|≤Cr} |g(x)g(y)| dx dy ≤ C r³ ‖g‖₂²/s.

Locality kills other pairs. Weak convolutions have norm derivatives by L¹ differentiation of the bump. Thus translating B_s by O(s) costs at most C ‖ψ‖√⟨H⟩ r^(3/2) √s ‖g‖₂ in expectation. Compare B_s with B_{s/2} by comparing each to the common double smoothing. Sum at s=r,r/2,... and take the weak limit. Removing the smoothing costs at most C ‖ψ‖√⟨H⟩ r² ‖g‖₂. An additional spatial probability smoothing of B_r at scale r costs the same.

## Comparison with infinity

Use a fixed smooth radial spatial probability scaled to r and another in an annulus of radii R to 2R, R>2r. The radial field f with divergence their difference is the unit radial vector times the enclosed signed mass divided by 4π|y|². It is compactly supported and |f(y)|≤C/|y|². Integrate by parts in the translation comparison of B_r. For each j apply the positive-generator estimate to

    C_j = ∫ f_j(y) α_y(B_r) dy

with spatial translations α. The double commutator has contributions only when |x+y−x'−y'|≤Cr. Thus its norm is at most

    C r² ‖ |g| * |f| ‖₂² ≤ C' r² D(|g|).

Indeed Young's inequality for the radius-Cr indicator gives the first bound after paying 1/r for the derivative. For the second, ∫ |z|⁻² |z−u|⁻² dz = C/|u| for u≠0 by scaling and integrability at both poles and infinity. Summing over j proves the desired comparison with the distant annulus. The annulus average tends weakly to the vacuum mean times the identity. Its weak cluster points commute with all fixed local operators by locality, hence are scalar by irreducibility, and their vacuum expectation fixes the scalar. The claim also holds in a tensor product with spectators by boundedness. Together with the small translations this proves (1).

## Sharpness for fixed spatial weights

Use a free real massive scalar matter field in three dimensions and a fixed nonnegative nonzero smooth compact g. Take A_x=sin(r φ(η_{r,x})), with η a real smooth unit-integral bump in the unit ball scaled by r⁻³ and translated to x. Equal-time field functions with test support strictly inside this ball are local by the free Cauchy net. In a coherent state with smooth compact mean field equal to a constant a on a neighbourhood of supp g and zero mean momentum,

    ⟨A_x⟩ = exp(−σ_r²/2) sin(ra),
    σ_r² = ∫ |η̂(p)|² / (2√(|p|²+m²r²)) dp

using the unitary Fourier transform. This follows from the vacuum characteristic function and rescaling, and σ_r² has a finite limit. The vacuum mean is zero. The classical energy of the fixed shape is proportional to a². Thus fixed a≠0 gives order r and a=π/(2r) gives order-one contrast at energy of order r⁻². This meets the scaling for the **averaged observable**. It supplies no coherent gate or preparation of the carrier at the input port.
