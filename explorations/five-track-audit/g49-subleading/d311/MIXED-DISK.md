# D311: analytic mixed disk trace in a cross-ratio minimal-subtraction scheme

## Result and scope
At 2 W mixed NS fields and 2 D3 photons of the chirality that couples to W, the pole-subtracted spin-traced mixed disk has no local minimal-two-momentum term in the explicitly defined cross-ratio minimal subtraction. The coefficient at four momenta is a nonzero π² term. The result is an on-shell ND disk matching calculation in this particular subtraction, **not** a proof of physical D4F4 correction cancellation, because SWY's local superstring-field coordinate, BV and off-shell modulus prescription has not yet been matched.

## Primary inputs
SWY arXiv:2602.21281v1 https://arxiv.org/html/2602.21281v1 §§2,3 and Appendix A.2–A.3. In their conventions G^m=i sqrt(2/α') ψ·∂X_L, PCO matter part −(1/2)e^φG^m (A.26–A.28); (A.31) boundary normalization; NS twist vertices and spin OPE (A.36–40).
For comparison the exact twist mass shift at constant F follows by T-dualizing Seiberg/Witten https://arxiv.org/pdf/hep-th/9908142 §5 equations (5.8),(5.12)–(5.14), also David https://arxiv.org/pdf/hep-th/0007235 (2.5),(2.8). With b_i=2πα'F_i, e^{2πiν_i}=−(1+ib_i)/(1−ib_i), ν_i=1/2+arctan b_i/π, GSO branch L0=h±[arctan b_1+arctan b_2]/(2π); opposite D-instanton convention changes sum to difference. Thus no quadratic constant-F term in canonical eigenvalue and cubic coefficient fixed; this does not fix momentum-dependent or wavefunction corrections. The full varying-photon calculation follows independently.

## Kinematics and picture conventions
Work with complex momenta in Euclidean four-plane so each photon is on shell but the pair need not conserve parallel momenta on the individual disk. For complex planes z1=x1+ix2,z2=x3+ix4, choose k1∝dz1, ε1∝dbar z2; k2∝dbar z1, ε2∝dz2. Then k_i²=0, all ε_i·k_j=0, ε1·ε2 and k1·k2 nonzero. The two F_i are primitive (1,1) two-forms, both anti-self-dual with the standard orientation, so they couple to dotted W and barσ. Complex conjugate polarization choices are used for algebraic nonvanishing, not real-momentum conservation on the disk.

Take the mixed W, Wbar NS vertices at 0,∞ in picture −1, with the positive boundary on D3. Fix first photon at 1 with c ghost and second integrated t>0; use both photon matter vertices in picture 0. SWY A.26/A.28 and i∂X_L(z) e^{ikX_boundary(w)}∼α' k/(z−w)e^{ikX_boundary} give, up to overall sign,
  V^0_A=(g_o/√(2α')) [i ε·∂X_L + α'(k·ψ)(ε·ψ)] e^{ikX_boundary}.
SWY use holomorphic X_L in ∂X, with boundary X=X_L+X_R, X_boundary=2X_L on Neumann segment; fermion OPE ψψ∼1/(z−w). Divide the result by the common disk normalization (including W normalization, ghosts and collective-centre exponential) and g_o²/(2α') times ε1·ε2. The two possible overall PCO signs cancel in the product. Unintegrated ghost correction terms to the picture-zero photon have wrong ghost-picture/number to contribute in this choice with both W's at picture −1, and b_{−1} descent gives the displayed integrated vertex. We have not proved equivalence to the SWY off-shell BV partition.

## ND free boson and spin correlators
The square-root map of UHP to quadrant changes positive real boundary to N and negative real boundary to D. Applying N and D images gives the positive-boundary bosonic Green function
  G_B(z,w)=−2α' log |(√z−√w)/(√z+√w)|.
Its coincident renormalized value is 2α' log(4z), but both k_i²=0 so self-contractions vanish. Let p=2α'k1·k2, v=(1−√t)/(1+√t) on t∈(0,1); then the exponent correlator supplies v^p. Cross Wick contractions between derivatives and momenta vanish because ε_i·k_j=0. Since ∂X_L is half the boundary derivative, i²∂z∂w G_B/4 at z=1,w=t gives the derivative term α'/4⋅(1+t)/(√t(1−t)^2). The spin trace is closed-form: bosonize two complex fermions, mixed NS spin states q=(±1/2,∓1/2), opposite at infinity. Each photon current uses one complex fermion in each plane; their OPE charges are (1,−1) and (−1,1), so normalized spin trace gives (t+t^-1)/2 times 1/(1−t)^2. The sign of the current-current contraction is minus, fixed by double Wick contraction of (k1ψ)(ε1ψ)(k2ψ)(ε2ψ) (minus for crossing pair contractions); the bosonized spin factors tend to unity at t→1. Thus
  K_ω(t,p)=α'/4⋅(1+t)/(√t(1−t)^2) − α'^2(k1·k2) t^ω/(1−t)^2,
  trace average (1/2)Tr_W = (K_{+1}+K_{−1})/2.
The t>1 ordering transforms by t→1/t, with photon labels and spin exponents interchanged. Ghost/vertex weights cancel Jacobian exactly: bosonic term and measure invariant, fermionic t^ω→t^−ω, v^p unchanged. Both positive orientations contribute the same normalized trace; therefore Bose sum is K_{+1}+K_{−1} on (0,1). (Overall unaveraged spin trace is another factor 2.)

## Exact integral
As intermediate reference use ω=0. Substitute t=((1−v)/(1+v))². Then
  dt⋅(1+t)/(√t(1−t)^2)= (1+v²)/(2v²) dv,
  dt/(1−t)^2=(1−v²)/(4v²) dv,
with absolute orientation reversal. Hence
  ∫ K_0 v^p dt = (α'/8)∫₀¹[(1−p)v^{p−2}+(1+p)v^p]dv =0.
This ordinary integral converges for Re p>1 and yields −1+1=0 there; analytic continuation yields exactly zero elsewhere, with the would-be pole canceled by prefactor. In the spin-trace Bose sum subtract 2K_0:
  K_{+1}+K_{−1}−2K_0 = −α'^2(k1·k2)(t+t^-1−2)/(1−t)^2
                        = −α'^2(k1·k2)/t.
This is the unique surviving mixed-endpoint pole term, multiplied by v^p. Define the explicit cross-ratio minimal subtraction by
  I(h,p)=∫₀¹ t^{h−1}v^p dt,  I(h,p)=1/h+I_ren(p)+O(h)
  I_ren(p)=∫₀¹ dt/t (v^p−1)
          =4∫₀¹ (v^p−1)/(1−v²)dv
          =4∑_{n≥0}(1/(2n+1+p)−1/(2n+1))
          =2[ψ(1/2)−ψ((1+p)/2)].
Here Re p>−1 and h→0+, with analytic continuation used for K0. Since v→1 at t→0, the residue is p-independent in I. The reduced Bose-summed trace contact is
  C(p)=−α'^2(k1·k2) I_ren(p)
      =α' p[ψ((1+p)/2)−ψ(1/2)]
      =α'π² p²/4−7α'ζ(3)p³/4+O(p⁴).
Signs independently verified: for real p>0, I_ren<0. At p=1/2 exact I_ren=2 ln2−π.

After factoring the minimal same-helicity tensor proportional to (k1·k2)(ε1·ε2), reduced form factor finite constant is zero in this subtraction; its first correction is proportional to −π² p/2 if normalized by the prefactor −α'^2(k1·k2). O(p) in un-factored C would have represented two momentum powers (two F's), the same derivative order as two one-photon disks. O(p²) adds two powers. With the original fixed external Goldstino/SUSY dressing for 4-photon amplitude, it belongs to D⁶F⁴ rather than D⁴F⁴.

This trace determines the unique local on-shell minimal-momentum scalar in this channel: same-helicity F tensor product, Bose symmetric, decomposes as SU(2)_R spin 0⊕2, whereas WbarW decomposes 0⊕1. Thus only the singlet W0 F1·F2 is possible; F1·*F2 is proportional for the fixed chirality, and opposite-chirality (1,1) is not matched by WbarW. Local gauge invariance requires one momentum per photon, leaving no antisymmetric additional scalar of this order. Consequently a vanishing spin trace establishes E=0 for this unique on-shell scalar contact in this explicit scheme.

## Numerical reproduction (Python standard library)
The following computes two independent numerical evaluations. Equivalent JavaScript actually executed here with 200,000 Simpson panels and 1,000,000 terms; all values agreed within 5×10^-13.

    import math
    def f(x,p):
        if x == 0: return -2*p
        return 4*math.expm1(-p*x)*math.exp(-x)/(-math.expm1(-2*x))
    def simp(p, N=200000):
        h=40/N
        s=f(0,p)+f(40,p)
        s+=sum((4 if i%2 else 2)*f(i*h,p) for i in range(1,N))
        return s*h/3
    def series(p,N=1000000):
        return math.fsum(-4*p/((2*n+1)*(2*n+1+p)) for n in range(N))-p/N
    for p in (.0001,.001,.01,.1,.5):
        q=simp(p); v=series(p)
        assert abs(q-v)<1e-10
        print(p,q,v,-p*q/2,-q/(2*p))
    assert abs(simp(.5)-(2*math.log(2)-math.pi))<1e-10

Results:
 p=.01 I=-.0489313210171206, C/α'=.000244656605085603
 p=.1 I=-.455101550758398, C/α'=.0227550775379199
 p=.5 I=-1.75529829246948, C/α'=.438824573117370
 p=.0001 I/p=-4.93438152121046, C/(α'p²)=2.46719076060523 (limits −π²/2, π²/4).
The integral expansion can also be obtained without special functions: derivative at p=0 is ∫dt/t log v=−4∑_{n≥0}(2n+1)^−2=−π²/2.

## Critical scope
The exact h regularization is not automatically the SWY OSFT sewing regulator: a general local plumbing coordinate q=c t+… changes finite piece by a term proportional to the residue log c, and varying external off-shell local-coordinate maps or BV terms may also change the finite contact. Our scalar result E=0 in the t-minimal scheme must be matched to action/source/measure scheme before claiming physical cancellation. No absolute external normalization is needed for the zero. Actual complete next-order physical amplitude also involves other zero-mode insertions, pure-moduli interactions, and source/measure corrections. The constant-F exact mass shift is consistent with but does not by itself establish this result.
