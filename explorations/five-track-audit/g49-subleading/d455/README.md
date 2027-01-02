# D455 — Finite-angle mixed-strip spectral connection and endpoint source

**Decision.** The normalized near-zero mode cluster of the free longitudinal mixed NS matter-fermion strip has an exact projected connection. In the active anti-self-dual flux family it matches the non-flat connection inferred from the finite-angle local photon current in D454. A changing-domain Green identity gives the endpoint variation; for arbitrary finite real skew flux its answer is the open-metric vielbein dressing of that variation. A finite symmetric Fourier-band Clifford lift gives the same noncentral light-spin connection at every cutoff. However, the naive identity of the full folded fermion fields between different flux backgrounds does **not** produce an ordinary common Fock unitary: the off-diagonal polarization norm diverges logarithmically. This is an obstruction to one transport prescription, not a physical anomaly. No complete BRST/BPZ vertex, interacting sewing, absolute collective-coordinate measure, or physical half-order coefficient is established.

## 1. Actual strip and conventions

Billò et al., [hep-th/0511036 v2](https://arxiv.org/abs/hep-th/0511036), §3.3, (3.21), (3.27)–(3.33), give the four mixed longitudinal directions of a D(−1)/D3 string, Dirichlet at the first endpoint and fluxed Neumann at the second. On the plane the fermion monodromy is `η₀ηπ exp(−2πiε)`; the expansion is `Ψ(z)=Σ Ψ_{n+ε} z^(−n−ε−1/2)`, with n integer in the mixed NS sector (η₀ηπ=−1). Multiplying by the conformal factor z^(1/2) and choosing reversed angular coordinate x gives cylinder modes `exp(i(n+ε)x)`. The near-zero NS cluster is n=0, not a half-integer block. Reversed orientation/conjugate brane ordering changes the shift and corresponding generators consistently. Seiberg–Witten [hep-th/9908142 v3](https://arxiv.org/abs/hep-th/9908142), (5.6), (5.11)–(5.13), give the equivalent D0/D4 fractional shifts and light-spin weights. These spectra are known results.

For a real skew dimensionless flux F, choose orientation so the holonomy and normalized mode frame are

$$R=(1-F)(1+F)^{-1},\qquad M=\frac{\log R}{2\pi i}=\frac{\arctan(iF)}{\pi},\qquad W_F(x)=e^{ixM}.$$

The principal logarithm exists for every finite F: Cayley eigenphases lie strictly between −π and π. M is Hermitian, purely imaginary skew, and W_F real orthogonal. The common one-particle real Hilbert space is L² on [−π,π] with metric dx/(2π); complexify to diagonalize. Fold at the Dirichlet endpoint x=0 with a constant flux-independent sign; the D3 endpoint is x=±π. The self-adjoint operator D_F=−i∂_x has domain ψ(π)=Rψ(−π). Its normalized eigenbasis is W_F(x)e^(inx)v, with eigenoperator n+M. Eigenvalues of M lie in (−1/2,1/2), so the four-dimensional complexification of the real n=0 block is an isolated cluster at fixed finite F. No uniform infinite-flux gap is asserted. Viewed as an isometry from constant vectors to the cluster, W obeys D_F W=W M.

## 2. Exact changing-domain Feynman–Hellmann identity

In this Cartesian frame the projected connection is

$$A=\langle W,dW\rangle=\int_{-\pi}^{\pi}W^\dagger dW\,\frac{dx}{2\pi}.$$

Differentiate the interior equation: D(dW)=(dW)M+W dM. Do not differentiate D as if its domain were fixed. Integration by parts gives

$$\boxed{dM+[A,M]=-\frac{i}{2\pi}[W^\dagger dW]_{-\pi}^{\pi}.}\tag{1}$$

Indeed the left side is ⟨W,DdW⟩−⟨DW,dW⟩. This includes off-diagonal derivatives in the entire cluster, not just ordinary eigenvalue derivatives.

At the endpoints W_+=R W_−, W_−=R^(−1/2). The differential R†dR=−2(1−F)^(−1)dF(1+F)^(−1) follows directly from the Cayley transform. Thus (1) gives

$$\mathcal J=-\frac{i}{2\pi}R^{1/2}(R^\dagger dR)R^{-1/2}=\boxed{\frac{i}{\pi}(1-F^2)^{-1/2}dF(1-F^2)^{-1/2}}.\tag{2}$$

Only functions of F were commuted; dF can be arbitrary. The symmetric vielbein is the positive square root of the inverse open metric `G^(-1)=(1−F²)^(-1)` in flat unit closed metric, consistent with Seiberg–Witten (2.3)–(2.6). Equivalently W_±=(1∓F)(1−F²)^(−1/2). In this orientation the D3 boundary fermion is the average of the two endpoint values. Since `(1+R)W_−/2=(W_++W_−)/2=(1−F²)^(-1/2)`, the symmetric folded frame removes the local gluing phase and leaves exactly the same vielbein on the two fermion legs. This is the local matter-current dressing, with the normalization fixed by the zero-flux generator. Equation (2) is an endpoint-operator identity in this changing-domain matter-fermion problem, not independently normalized full scattering at arbitrary F.

## 3. Closed form for the three-component active flux

Take F=f_i E_i, with real skew quaternion generators E_iE_j=−δ_ij+ε_ijk E_k. For explicit orientation, use left quaternion multiplication L_i on (1,i,j,k), conjugated by O=diag(−1,1,1,1), and E_i=O L_i O. In particular E_1 has E_12=+1 and E_34=−1 (active ASD flux as in D454); relabel the three axes consistently. Defining S_i=iE_i gives S_iS_j=δ_ij+i ε_ijk S_k. Set r=|f|, n=f/r, t=arctan(r)/π. Then M=t n·S, and multiplication gives

$$W=\cos(tx)+i\sin(tx)n\cdot S,$$
$$W^\dagger dW=i[x\,dt\,n+\sin(tx)\cos(tx)\,dn+\sin^2(tx)n\times dn]\cdot S.$$

The symmetric average kills the first two terms:

$$A=\frac{i}{2}\left[1-\frac{\sin(2\pi t)}{2\pi t}\right](n\times dn)\cdot S.\tag{3}$$

This is smooth at the origin, A_i=i(f×e_i)·S/3+O(r³). By contrast the endpoint form is

$$\mathcal J=[dt\,n+\frac{\sin(2\pi t)}{2\pi}dn]\cdot S=\frac{df\cdot S}{\pi(1+r^2)}.\tag{4}$$

This agrees with (2). With D454's `c_parallel=1/[π(1+r²)]`, `c_perp=t/r`, the coefficient multiplying `i(n×e_i)·S` in A_i is precisely `(c_perp−c_parallel)/(2t)`. The commutator in (1) lowers the ordinary transverse derivative to c_parallel; the radial derivative is unchanged. The curvature at the origin is

$$\mathcal F_{ij}(0)=\frac{2i}{3}\epsilon_{ijk}S_k.\tag{5}$$

An independent check uses the projector formula `(∂ᵢW)†(1−WW†)∂ⱼW−(i↔j)` with ∂ᵢW=ixS_i/π and ⟨x²⟩=π²/3. This is the actual induced one-particle connection in the specified ambient identification, not just an algebraically selected matching solution. Changing the ambient identification itself changes what is meant by derivative.

## 4. Relative finite-band Clifford lift

The cluster comprises four real modes, not four independent complex oscillators. Keep n=−N,…,N, v_(−n)=bar(v_n), and use the induced orthogonal connection on the real rank 4(2N+1) bundle. In the complex Fourier frame

$$(A^{(N)})_{nm}=\int e^{i(m-n)x}W^\dagger dW\,\frac{dx}{2\pi}.$$

It is the orthogonal projection of the ambient derivative in the moving finite band, a real antisymmetric matrix in a sine/cosine frame. Its local spin lift is ρ(A)=¼ Σ A_ab γ_aγ_b for {γ_a,γ_b}=2δ_ab, with [ρ(A),γ_c]=Σ_a A_ac γ_a. The active quaternion generators ρ(iS_i) act as iσ_i on one chirality and zero on the other, up to a fixed spin basis (the explicit Clifford test checks signs and weights). Thus −iρ(iM) has eigenvalues ±t and two zeros, agreeing with the known fractional mixed NS weights. The GSO selection keeps the corresponding active chiral pair in the convention of D454.

Now compress to the whole light Clifford module tensor the heavy oscillator vacuum (n>0 annihilators). The gapped modes have fixed sign for finite F. One-heavy-leg terms have zero compression; two-heavy-leg terms compress to a scalar on the light module. The diagonal frequency block A_nn=A_00 is traceless because W is real orthogonal; its heavy vacuum trace scalar vanishes in complete symmetric four-color bands with the standard local spin lift. Thus the **noncentral** induced light connection is exactly ρ(A_00) at every N. This conclusion does not require fixing a common vacuum-line phase. The chiral pair has (3) with S→σ. This is a relative connection of a moving finite-band spin bundle, not construction of a unitary between infinite Fock modules. Its curvature is computed from the compressed connection, not by merely compressing the full curvature (which would omit leakage).

D454's bosonic orbital and fermionic horizontal disk contractions give the same relative source matrix after its ordinary open-metric dressing and separate LSZ conversion. The geometrical result explains the connection in that local calculation. It does not establish the scalar part of the full marked measure, PCO/contact terms, or physical transport in other amplitudes. At finite flux both primary branches need not be simultaneously on shell at the same real separation. Use the pair-normalized local matter primaries (or appropriate continuation), not a claim about two physical asymptotic states.

## 5. Obstruction to naive common full-Fock transport

Do not replace the finite-band construction with unrestricted unitary transport on the periodic Fock vacuum. Diagonalize M and consider one eigenvalue μ in (−1/2,1/2), μ≠0. Relative to periodic Fourier decomposition on the same L² interval, multiplication by exp(iμx) has coefficient at mode difference l

$$w_l=\int e^{i(\mu-l)x}\frac{dx}{2\pi}=\frac{(-1)^l\sin(\pi\mu)}{\pi(\mu-l)}.$$

For positive n and negative m, l=n−m≥2, with multiplicity l−1 up to the symmetric cutoff. Hence the one-way square-cutoff Hilbert–Schmidt norm is

$$\sum_{n=1}^N\sum_{m=-N}^{-1}|w_{n-m}|^2=\frac{\sin^2(\pi\mu)}{\pi^2}\log N+O(1).\tag{6}$$

For 2≤l≤N the summand `(l−1)/(l−μ)²=1/l+O(l^−2)`; the rest of the triangular range N<l≤2N is bounded. At equal active flux the four-dimensional complexification has μ=±t twice, so the complex one-way coefficient is `4 sin²(πt)/π²`. For a self-dual CAR or both-cross-direction convention count redundant conjugate blocks consistently; the divergence is invariant. Removing the finite light block does not change it.

The Shale–Stinespring criterion demands square-summable mixing for unitary implementation of the fermionic polarization change in the reference Fock representation: Shale–Stinespring, [J. Math. Mech. 14 (1965) 315–322](https://iumj.org/article/1579/); see also Avron–Bachmann–Graf–Klich [arXiv:0705.0099](https://arxiv.org/abs/0705.0099), Proposition 5 (complex CAR form). Thus (6) rules out the **particular naive identity of periodic and twisted ambient fields as a full Fock unitary**. The multiplication W remains bounded unitary on one-particle L². This is not evidence for a BCFT or Lorentz anomaly: BCC operators can relate different modules with regulated normalization. A common all-mode BPZ pairing/connection still needs proof. D453 concerns a separate tangent/normal old-module rotation and divergent oscillator rows, not this same-longitudinal finite-flux CAR comparison.

## 6. Checks and boundaries

`check_strip.py` verifies the integrated frame and endpoint identities at 90 arbitrary Cartesian flux variations, quaternion/Clifford commutators and weights, independent origin curvature, and the logarithmic Fourier coefficient. It also tests 40 noncommuting general skew F,dF in dimensions 4 and 6, independently differentiating arctan(iF) by spectral divided differences, the exponential by its Fréchet derivative, and the positive square root by a Sylvester equation. Dimension six is a mathematical fixture, not another physical D3 claim. The separate review reproduced the signed chirality lift in reflected quaternion orientation and the triangular HS asymptotic. These are AI checks only.

Primary inputs are Billò et al. and Seiberg–Witten above for mixed gluing and spectrum; D454 for actual horizontal finite-angle current (with Pesando arXiv:1101.5898 for the published twisted orbital term). Related Berry geometry is established for other D-brane parameters (e.g. D0–D4 transverse separation), general interval self-adjoint extension models and BCFT connections. Limited primary-source search found no identical formula for this particular flux cluster; it cannot establish priority. Changing-domain Green identities, spin lifts, and Fock criteria themselves are established mathematics; the present result is their explicit combination and exact finite-angle flux match.

**Not closed:** interacting string-field BRST transport, all-mode determinant gluing/contact terms, and absolute physical instanton normalization. The physical c_half and ordinary coefficient remain undetermined. No external specialist has checked this work. Do not infer a completed protection theorem.
