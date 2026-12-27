# D83. Two separated compact inputs at infinity, with a crossing at b

Candidate analytic proof. Not independently checked. Use the spherical setup of Gravity 27, including its permitted smooth continuation with q_0 proportional to r^{-2} near infinity (to make the compactified equations smooth). Fix r_+=r_s, d=r_s-b with the stated smallness log(r_s/b)<1/16. All constants may depend on this fixed theory. Set 0<λ≤ε→0, so in particular λ=o(ε) is allowed. One can use incident radiation

    I(v) = ε P(v) + A√ε Q(v−V),

with P,Q smooth fixed compact profiles, A a large fixed constant and V=δ/ε for a small fixed δ. The origins can be translated by a common constant. The total incident energy is Θ(ε), every fixed unweighted Sobolev norm tends to zero, and the smooth solution contains a point on r=b where

    −(∇χ)² ≍ ε^{-1/2}.

The leading edge of the second packet finds the chosen reflected ray at distance Θ(ε) above b. Its coupled inward motion crosses b on the plateau. The short delay is of the order of the inverse square root of the mass left by the first packet. No horizon prescription or absence of a field tail between the packets is required in the coupled solution. The linear horizon inverse is used only to select one fixed early source. An arbitrary fixed large multiple ε=Kλ gives order λ^{-1/2} there. For loss of the original delay by a diverging factor take ε/λ→∞ instead.

**What could kill this argument?** A pointwise estimate on the radial scalar derivative alone loses a power of the travel time in log D. The critical issue is a square integral in the outgoing ray label. A second issue is cancellation by an incoming tail after switch-off. The tail estimate below uses a fixed-time linear preparation with energy uniform in its truncation time.

## 1. Exterior and continuation

Use Gravity 27 notation. Define θ=rLφ. Two consequences of the wave and null equations are

    θ_r = Bτ/r + Dr F_χ/2,
    L(B/D) = −B_r B/D + θ²/(2rD).

At fixed r, μ_v=(θ²−B²τ²)/(2D). For smooth incident radiation I starting after v_i and energy E(v)=∫_{v_i}^v (I')²/2, the exterior of r_s exists on every finite time interval with E small. Here are details because the Gravity 27 bounds are stated a priori.

Use the compact variable x=1/r, U=rτ, c=−B and recover φ=−∫_0^x U dy. The radial system and transport equation on any compact radial range away from zero, including infinity, read

    D_x = −xDU²/2,              (Dμ)_x = −DfU²/4 − Dδq/(2x²),
    θ_x = cU − Dr³F_χ/2,       c = D f/2 − x Dμ,
    U_v − cx² U_x = (x²c_x+xc)U − θ + Dr²F_χ/2 .

The potential terms vanish near x=0. At that end D=1, μ=E, θ=I'. The initial U vanishes. The U² terms cancel from c_x = D f_x/2 − Dμ + Dδq/(2x). All coefficients are locally Lipschitz quadratures of U and at positive spatial derivative order j their derivatives require at most j−1 derivatives of U. As in sharpness.tex, freeze coefficients on successive iterates and integrate the linear transport on a short interval. A small time depending on a sup bound keeps iterates uniformly bounded. The differentiated transport bounds the first derivative by Gronwall, so sup differences satisfy the integral iteration with factorial convergence, and induction and interpolation give smooth convergence. The left endpoint is stationary and the right endpoint x=1/r_s is outflow. Recover Lφ=xθ by the radial derivative and equality at infinity, and U_v(v,0)=−I' gives the radiation trace. The same residual as in sharpness.tex holds with potential, (μ_v−J)_r=−τ²(μ_v−J)/(2r), J=(θ²−B²τ²)/(2D). The extra derivative of δq/2 contributes r² F_χ φ_v/2 in both differentiated equations. The residual vanishes at infinity. The spherical angular Einstein equation then follows by the Bianchi argument there.

A bound on U on a finite interval suffices for continuation. The derivative estimates just described apply to the solution, including the transport speed derivative which is bounded from the quadratures. For a right boundary that itself follows an outgoing ray, use the same IVP on a slightly extended interval, restricting to the ray. The radial integrals use only smaller x. Uniqueness on the restriction follows by subtracting the two systems up to the first solution's ray, extending the second smoothly if necessary, or by pulling both intervals back using x/X(v) where X'=−c(v,X)X². In the latter coordinates both endpoints are stationary and the extra scalar ODE is locally Lipschitz. Thus only a bound on U and upper and positive lower bounds on X on the restricted interval are needed. This avoids requiring a smooth solution closer to r=0. To start at v=0, the corner r_s can be reached from a short harmless extension across r_s on the preceding fixed interval, or by taking the ray ending at that corner on its preceding background-close finite interval. At the initial cone every point used has r≥b.

In the outer region r≥r_s apply the mass and redshift lemmas of Gravity 27 to each existing truncation. Throughout a fixed band from r_s to r_2 above r_h, |τ|≤C√E, and at r≥r_2 one has ∫ τ²dr≤CE, |B|≤C. Hence θ_r integrated from infinity gives

    |θ−I'|≤C√E   throughout r≥r_s.

On r≥r_2, |B_r|=|D(q_0−1)/(2r)−B/r|≤C/r. The at-most-linear dependence of the transport source on |U| gives a Gronwall bound on each characteristic, which suffices on any finite interval, however large. The band is already controlled and the outgoing speed at r_s is strictly inward. This closes exterior existence. For fixed finite times and early input εP the solutions divided by ε in their scalar variables converge to the massless linear solution at λ=0 on regular compact portions traversed by the rays. Indeed on such fixed times the quadratures and transport give U=O_T(ε), μ=O_T(ε²), D−1=O_T(ε²), the speeds differ by O_T(ε²+λ²), and the wave sources involving F_χ are O_T(λ²ε). Subtract the limiting linear transport, using its bounded first derivative times the speed difference and Gronwall. The argument on a moving boundary is the same with its ODE included. For fixed T the limiting ray stays strictly above b.

## 2. The first wedge

Choose the ray entering at v=0. Label each later outgoing ray by u≤0 with r(u,−u)=r_s. The domain is 0≤v≤V, −v≤u≤0. Set ρ=−r_u, ζ=rφ_u, θ=rφ_v where v derivatives now hold u fixed. Then ρ= B on entry, ζ=−ρτ, and

    r_v=−B,    ρ_v=−B_rρ,    Ω²=2Dρ,
    ζ_v = ρ θ/r − Dρ r F_χ/2,    θ_u = B ζ/r − Dρ r F_χ/2,
    (log D)_u=−ζ²/(2rρ),   μ_u=−ρδq/2+Bζ²/(2Dρ).

Assume P has fixed time origin v_i<0 and bounded incident energy in units of ε². All estimates until the linear matching will depend on that energy ceiling, not the duration or waveform. By R211 with r_+=r_s, and the signed mass identity along r_s,

    ∫ (ζ_entry²+θ_entry²) dv ≤ Cε²,   |φ_entry|≤Cε,
    D_entry=1+O(ε²),   μ_entry=O(ε²).

Indeed ζ_entry²/(2D)=Dℱ²τ²/8 and μ_entry is bounded by the redshift lemma.

Use s=v+u, z(s)=1/(d^{-1}+s/2), k=z²/2. Thus z'=−k, ∫_0^∞ k=d. These are the exact λ=0 unperturbed radius offset and speed for that label. Bootstrap

    z/2≤r−b≤2z,  k/2≤B,ρ≤2k,   D≥1/2,  |φ|≤1.

D≤1 is automatic. A direct exchange of null suprema after integrating along a diagonal is invalid, so use envelopes.

Define envelopes

    Z(u)=sup_{−u≤t≤V} |ζ(u,t)|,      Y(v)=sup_{−v≤a≤0} |θ(a,v)|

on the actual truncation, using its upper time in place of V. The equations imply

    Z(u) ≤ |ζ_entry(−u)| + (2/b) ∫_{−u}^V k(t+u) Y(t)dt + Cλ²,
    Y(v) ≤ |θ_entry(v)| + (2/b) ∫_{−v}^0 k(v+a) Z(a)da + Cλ².

After reflection u↦−u these are one-sided convolutions with kernel of L¹ norm d. For N the maximum of ||Z||₂ and ||Y||₂, Young's inequality gives N ≤ Cε + (2d/b)N + C λ²√V. This controls both null norms. Since 2d/b<1 and λ²√V≤C ε^{3/2}, N≤Cε. In particular

    |φ|≤C ε(1+√V)=o(1),
    |μ|≤Cε²,        0≤1−D≤Cε²/z(s)².

Integrate φ_u, μ_u and (log D)_u from entry, using ∫ρdu≤2d and 1/ρ≤4/z(s)² on that segment. The nonzero potential obeys |δq|≤Cλ² and |F_χ|≤Cλ² on the bootstrap.

Now B=D[(r−b)²+λ²C(r)+2μ/r]/2, giving |B−(r−b)²/2|≤Cε². The difference e=r−b−z has e_v=−(r−b+z)e/2+O(ε²) and zero entry value. Therefore |e|≤C ε²s, |B−k|≤Cε². Also

    B_r= D(q−1−ℱ)/(2r)=D[(r−b)+O(λ²+|μ|)],
    |B_r−z|≤C ε²/z,    (log k)'=−z .

Thus |log(ρ/k)|≤C ε²/z(s)², including the O(ε²) entry error. Since ε/z(V)=ε/d+δ/2, choosing δ small then ε sufficiently small improves all bootstrap constants strictly. The solution continues to V since ρ,D stay positive and τ=−ζ/ρ is finite on each such fixed interval. For the last assertion Z,Y also have finite sup norms by the same convolution estimate in L^∞ with finite entry data. No uniform sup bound on τ as ε→0 is required.


## 3. Noncancellation by the old tail

At λ=0 use the single early linear horizon trace U_0 in incoming.md. Use its Killing v and outgoing w=t−η with η(r_s)=0, so our u=−w in that background and the chosen ray is w=0. In the linear massless equations the nonnegative bump in U'_0 gives R_-≥pL on w=0 after η=L, uniformly for all later η, by integrating over 0≤η≤L. Its negative broad compensation costs at most C times the small fixed compensation parameter, by ∫ P_geom dη=2log(r_h/b). Thus ζ_lin(0,v)=r R_-/2≥c_0>0 for all v≥2L. The primitive of U_0 is compact since U_0 is odd.

For clarity, the exterior inverse construction in incoming.md applies verbatim on the open λ=0 portion r>b. The outer root is simple with the same finite weighted potential integral. The interior comparison uses only finite advanced times, so no continuation through b at λ=0 enters. The inverse gives smooth incoming radiation vanishing for v≤v_i, uniformly bounded in every fixed H^k on the entire v-axis. In the potential integral argument the translations preserve H^k, and the iterated bound uses ∫(b+|x|)|f f'/r| dx<∞ in the exterior tortoise variable. Cut the incoming radiation off smoothly after a fixed time T using a unit-width cutoff. The resulting P agrees with it through T by causality, and the preceding energy ceiling is independent of T. There is only one early packet at infinity in the sense of a compact input window. Its profile can contain a tail within that window.

In the full first wedge, for T<V, the preceding estimates give

    |ζ(0,V)−ζ(0,T)| ≤ C ε (∫_T^∞ k²)^{1/2} + Cλ².

Here Y has norm ≤Cε, and ∫ k=d. Choose T large enough to make the first term at most c_0 ε/4 before fixing the profile P. With this fixed T, the finite-time convergence in §1 gives ζ(0,T)≥3c_0 ε/4 for small ε. Hence ζ(0,V)≥c ε. The corresponding upper bound C ε follows by integrating the same equation from entry. This argument does not assume that θ vanishes after the first source switches off.

The incident energy in a fixed early window is a nonzero constant times ε², since the limiting reflected signal is nonzero. By the finite-duration incident bound of Gravity 27 the mass M at the outer tube by the end of that window is ≍ε², and remains so until V by monotonicity and the incident upper bound. Thus the delay is of the scale predicted by the changed mass, and is much shorter than the original delay when λ=o(ε). For a literal feedback rule one may instead use V=δ_0/√M(T+1), where the cutoff is complete by T+1. The positive fixed bounds on M(T+1)/ε² allow δ_0 small enough to keep V≤δ/ε and V≥c/ε. The estimates only use these two inequalities.

## 4. The late strip and passage through b

Use a fixed positive small w, and choose a derivative profile Q' that vanishes for t≤0, rises smoothly in [0,η w] from 0 to 1 with 0≤Q'≤1, equals 1 through w, and has a compensating negative lobe after w so Q is compact and ∫(Q')²≤Cw independently of η. Smoothly fall from 1 before the compensation. Take β=A√ε. The incident derivative on [V,V+w] is βQ'(v−V). Thus E≤C(ε²+wβ²) throughout and

    θ_entry=β Q'(v−V)+O(ε+√w β),   |ζ_entry|+|φ_entry|≤C(ε+√w β).

The constants do not involve A or η and w can be chosen first. The domain remains −v≤u≤0. For each u let t_0=max(V,−u) and set ρ_0(u)=ρ(u,t_0), ζ_0(u)=ζ(u,t_0). Old labels u≥−V inherit ρ_0≍k(V+u), ||ζ_0||₂≤Cε, and

    ∫_old ζ_0²/ρ_0 du ≤ C ε²/z(V)²,    ∫_old |ζ_0|du ≤ C√δ √ε.

New labels start at r_s, with ρ_0≍d² and |ζ_0|≤C(ε+√w β). In particular ∫ρ_0 du≤C and the contribution of new labels to ∫|ζ_0|du is ≤Cw(ε+√w β).

Bootstrap b/2≤r≤r_s, |φ|≤1. Positivity of ρ follows from its ODE. Thus the upper radius bound holds by integration from entry and D≤1. The identity (rB)_r=D(q−1)/2, with bounded q and bounded entry B, gives |B|≤C and then |B_r|≤C. Consequently ρ≍ρ_0, and r≥b/2 improves for w sufficiently small, using the bound at t_0. For S=sup|θ| in any truncation,

    |ζ−ζ_0|≤Cwρ_0(S+λ²),
    |θ−βQ'|≤C[ε+√w β+√δ √ε + w(ε+√w β)+w S+λ²].

The second bound follows by integrating θ_u, using only |B|≤C and the L¹ estimates. First take w small, then A sufficiently large to make the √ε term small relative to β. Absorbing the w S term gives S≤2β and θ≥β/2 on the plateau, uniformly over the strip. Integrating φ_u shows |φ|=o(1), closing the bootstrap. Also

    ∫ ζ²/ρ du ≤ C[ε²/z(V)² + w(ε²+wβ²)+w²(β²+λ⁴)],

using the old and new labels and ∫ρ_0≤C. The constraint therefore gives D≥c>0 independent of ε. The same continuation criterion as before applies. In particular at u=0 throughout the strip

    ρ≍ε²,     ζ=ζ(0,V)+O(wε²(β+λ²))≍ε,     Ω²≍ε².

For the radius, write H=B/D on this ray. Initially H(V)≍ε², r(V)−b between c_1 ε and C_1 ε. The exact equation

    H_v=−B_r H+θ²/(2rD)

has bounded integrating factor and positive source. Thus H stays positive. Before the plateau, the total displacement is at most C[η w ε²+(η w)²β²]. While θ≥β/2 the displacement over any plateau interval of length l is at least c l²β². Take A still larger if needed, so c(w/2)²A²>2 C_1, then choose η<1/2 so C(η w)²A²<c_1/2. Constants in all those estimates were independent of η and A for ε sufficiently small after both are fixed. The ray is strictly above b at the plateau start and below b by its end. At its unique crossing in that interval,

    −(∇χ)² = 2ζθ/(Dρr²) ≍ εβ/ε² = A ε^{-1/2}.

All inequalities describe a regular solution at fixed parameters. In fact ℱ=2H≤C(ε²+wβ²) there, so μ at b is O(ε). The Ricci scalar diverges in magnitude along the family because its other terms are bounded on the collar. The comparison has no implication of singularity at a fixed j.

### Optional variations separate from the fixed-width crossing claim

The second plateau can instead be sampled at a fixed interior fraction with √ε≪β≪1, giving squared gradient ≍β/ε at r=b−Θ(β²). A sufficiently small fixed β gives the same order 1/ε inside a fixed thin collar below b, with bounded incident energy, since |φ| is then uniformly small by choosing β small. Neither variant asserts that larger rate at b itself. The solution is local in the sense of the Gravity 27 measurement. The exterior can be continued through the final compensating lobe, while the interior only needs to be controlled through the sample. This is an attainable rate for unequal amplitudes, leaving open sharp optimisation at b, equal amplitudes, and nonspherical evolution.
