# D(-1)/D3 zero-mode action: reduction, supersymmetry, and what is left free

Blind derivation. Input read: only SWY 2602.21281v1 source. C = C_{D^2}. Labels: PROVED / EXACT-COMPUTER (Gaussian-integer
arithmetic, residual exactly 0) / NUMERICAL / ASSUMED / FAILED.

## A. The reduced action

Independent fields: chi_a, a_mu Hermitian; w_{α̇ i}, w̄^{α̇ i}=(w_{α̇ i})^†; λ_{α̇A}, θ_α^A, μ^A_i, μ̄^{A i}. a_{αα̇}=a_μσ^μ, σ=(1,iτ), Σ, Σ̄ as SWY App. A.
Summed over all repeated a,b,μ,ν:

    S =  -2C Tr[χa,χb]^2 - Tr[χa,aμ]^2 + w̄ χaχa w + (1/16C) Tr P^c P^c
         - C Σ̄^{aAB} Tr λ_{α̇A}[χa,λ^{α̇}_B] - Σ^a_{AB} Tr θ^{αA}[χa,θ_α^B] - Tr [θ^{αA},a_{αα̇}] λ^{α̇}_A
         - 2 Σ^a_{AB} μ̄^A χa μ^B + i( μ̄^A w_{α̇} + w̄_{α̇} μ^A ) λ^{α̇}_A
    P^c_{ij} = w̄^{α̇ j} τ^c_{α̇β̇} w_{β̇ i} - (1/2) τ^c_{α̇β̇} (σ̄^{μν})^{α̇}_{β̇} [aμ,aν]_{ij}      (= SWY's W^c + iη̄^c[a,a] up to label conventions)
    (1/16C)Tr P^cP^c = (1/16C)Tr W^cW^c - (1/8C)Tr[aμ,aν]^2 + cross term.

ONE coefficient differs from print: μ̄χμ has -2, not -2i. All moduli in print are right.

Convention-free form. With ε̂^{12}=+1, write the six bilinears as
 c_ll ε̂^{α̇β̇}Σ̄ Tr λ_α̇[χ,λ_β̇], c_tt ε̂^{αβ}Σ Tr θ_α[χ,θ_β], c_a ε̂^{αβ}ε̂^{α̇β̇}Tr[θ_α,a_{βα̇}]λ_β̇, c_m Σ μ̄χμ, c_1 ε̂^{α̇β̇} μ̄ λ_β̇ w_α̇, c_2 w̄^{α̇}λ_α̇ μ (order μλ).
 SUSY requires   I1 = c_ll c_tt/c_a^2 = +C ,   I2 = c_ll c_m/(c_1c_2) = +2C.
These and |couplings| are all that can matter: λ,θ,μ,μ̄ rescalings remove the other four phases (constant Jacobian).

Literal print:
 * raising rule ψ^α=s_u ε̂ψ, ψ^{α̇}=s_d ε̂ψ. Then I1(print) = -s_u s_d C. SWY's stated ε^{12}=1=-ε^{\dot1\dot2} with one uniform rule ψ^α=ε^{αβ}ψ_β for
   both chiralities gives s_us_d=-1, I1=+C: OK. If instead one uses (ψ^α,ψ_α̇)=ψ^T C_(4), or demands that σ̄ be raised σ, s_us_d=+1 and I1=-C: wrong sign.
   So the I1 sign is a convention statement, not an identifiable error. (eta10d.py: literal CΓ^M reduction gives +C with no choice at all.)
 * I2(print) = 2iC if w̄_{α̇} is lowered with the inverse of the rule raising λ^{α̇} (independent of s_d), -2iC otherwise. NO index convention removes the factor ±i.
   Minimal repair: -2i -> -2 (or +2 in the second reading), or equivalently change the product c_1c_2 by a phase ±i.
 * k=1 cannot see this: there c_ll and c_tt drop out and only c_1^4c_2^4 enters.

Supercharges (parameter ξ_{α̇A}, 8 of them; gauge c_ll=C,c_tt=1,c_a=-1,c_m=-2,c_1=c_2=-i, i.e. the uniform rule):
 δχa=Σ̄_a^{AB}ε̂^{α̇β̇}ξ_{α̇A}λ_{β̇B};  δa_{αα̇}=4ξ_{α̇A}θ_α^A;  δw_α̇=-4i ξ_{α̇A}μ^A;  δw̄^{α̇}=4i ε̂^{α̇β̇}ξ_{β̇A}μ̄^A;
 δλ_{β̇B}=2[χa,χb]·(Σ_aΣ̄_b)_B^A ξ_{β̇A} + (1/2C) P^c τ^c_{β̇α̇}ξ_{α̇B};  δθ_β^B=-2 Σ̄_a^{BA}ε̂^{β̇α̇}[χa,a_{ββ̇}]ξ_{α̇A};
 δμ^B=-2i Σ̄_a^{BA}ε̂^{β̇α̇}χa w_β̇ ξ_{α̇A};  δμ̄^B=2i Σ̄_a^{BA} w̄^{α̇}χa ξ_{α̇A}.
Checks (verifyA.py) EXACT-COMPUTER: k=2,3,4; C=1,2,8: bosonic-bosonic-bosonic-fermion part of δS residual 0; cubic fermion part residual 0 (k=2,3,4).
Each term is a chain/trace of length ≤4, so k=4 random-integer tests see no trace identities; that is why I read it as all-k (Schwartz-Zippel, not a written proof).
Uniqueness: a nonlinear fit (fit_nonlinear.py) with SWY's bosonic action and arbitrary complex c's and δ's finds only I1=C, I2=2C; opposite relative sign
of [a,a] and W^c in P^c has no solution.
With printed I2, SUSY solutions exist only for bosons with w̄χχw -> -i w̄χχw, W[a,a]->∓i, W^2->-W^2: incompatible with |mass|^2=χ^2.

## B0. Single-disk couplings (scaling weights w,a:+1/4, χ:-1/4, λ:-3/8, θ,μ:+1/8)

Fermion bilinears: exactly the six above. Bosonic: Tr χaχaχbχb, Tr χaχbχaχb, Tr[χ,a]^2, Tr[a,a]^2 (the εμνρσ one vanishes by Jacobi), Tr W^c η[a,a], w̄χaχaw, and w^4.
w^4 colour flow. Boundary order: D(-1)_i, D3_u, D(-1)_j, D3_v. General N: contraction w_{iu}w̄^{iv}w_{jv}w̄^{ju} with two spin structures:
 Tr_k W0^2 and Tr_N M0^2 , (M0)_{uv}=w̄^{iu}w_{iv}.  Fierz (PROVED, all N):
   Tr_k W^cW^c = 2Tr_N M0^2 - Tr_k W0^2 ,  Tr_N M^cM^c = 2Tr_k W0^2 - Tr_N M0^2.
 (Tr_kW^c)^2,(Tr_kW0)^2 are different colour tensors for N≥2 and need an extra boundary.
N=1: M^c = Tr_kW^c, so with B_{α̇β̇}=w̄_{α̇}·w_{β̇} (sum over k)
   Tr W0^2=tr B^2, (Tr W0)^2=(tr B)^2, Tr W^cW^c=2(trB)^2-trB^2, (Tr W^c)^2=2trB^2-(trB)^2.
 ANSWER: for N=1 |Tr W|^2 CAN occur at the same g_s order; it is a single-disk structure (D3-channel adjoint exchange). "Extra boundary" is true only for N≥2.
 k=1: all four coincide (rank-one B), so a k=1 calculation fixes one combination only.

## B1. Supersymmetry (family.py, familyN.py; numerical null space, k=2,3, gap ≥0.05 vs 1e-16)

Assumption: δ(bosons) keep the form fixed by the linear action of the supercurrent on vertex operators; δ(fermions) completely general, including Tr W^c, W0, Tr W0, χ^2 shifts.
At fixed cubic couplings (all I1,I2 correct) solution space for N=1 is 2-dimensional: overall scale and
   S_v = S + (v/16C)(Tr W^c)^2 ,  δ_vλ_{β̇B} = δλ + (v/2C)(Tr W^c) 1 τ^c_{β̇α̇}ξ_{α̇B}, all other δ unchanged.
EXACT-COMPUTER invariance for v=0,2,-1/2, k=2,3,4. Reason: 1_k commutes with χ,a, so the shift only meets μ̄wλ, w̄μλ, and gives δ of (Tr W^c)^2.
Off shell it is -2C[Tr D^2 - (v/(1+kv)) (Tr D)^2]: a different kinetic term for the U(1) auxiliary. In k=1 it is just a rescaling of the quartic.
Allowing multi-trace χ structures as well adds nothing at k=2,3 beyond finite-k trace identities.

N≥2 (k=2,3; N=2,3): among single-disk structures only Tr_kW^cW^c is supersymmetric; Tr_N M^cM^c is NOT. The free (Tr_kW^c)^2 is there, but only as a two-boundary term.
Consequence (PROVED given the two assumptions named): a disk amplitude is [Chan-Paton tensor]×[N,k-independent function]. So S_4 = x1 Tr_kW0^2 + x2 Tr_N M0^2 with universal x1,x2.
SUSY at k,N≥2 forces x2=-2x1 and the size 1/(16C); specialising to N=1 gives v_disk=0. Assumptions: Chan-Paton universality, and linear-form SUSY of the leading action for N≥2.
Independent consistency: at k=1 quartic=(1+v)/(16C)(w̄w)^2; SWY's own k=1 value 1/(16C) gives v=0, since v is k-independent on a disk.
Second cross-check using SWY's PRINTED integrand (not rederived): one cyclic order gives J=∫_0^1dx (1/x)(π/2K)^2(1-E/((1-x)K)) = (π²/4)[K^-2]_0^1 = -1 exactly.
They drop it because it cancels between the two orders at k=1. For k>1 the orders carry different colours and it leaves a term of size (1/4C)·det B,
and with ξ^1 exchange (1/16C)trB^2:  (1/16C)(trB^2 ± 4detB); + is exactly Tr W^cW^c/(16C). The SIGN is not derived here: my first colour reading gave +, a more careful
reading of which boundary segment is D(-1) gave - with SWY's printed overall sign. (-) is non-supersymmetric and unbounded below (B∝1). Flagged for the disk calculation.
HEURISTIC for +: the x→1 end is D3 gauge-field exchange between two triplet sources W^cη̄^cF; a real Euclidean source gives -(Tr W^c)^2, and detB=b0^2-b_c^2, so b>0.

## B2. Positivity
 V_4 = (1/16C)[Tr P'^2 + (1/k+v)(Tr W^c)^2], P' traceless. Bounded below iff v≥-1/k; integral converges in s=Tr W^c only if v>-1/k. For k-independent v and all k: v≥0. Positivity does not force v=0.

## v-dependence of the centred integral
 1. Ward identity. Shift P^c->P^c+h^c 1. Then ∂Z/∂h^c = -(1/8C)<Tr P^c + k h^c>, and Tr P^c+k h^c is the SUSY variation of Tr λ (the commutator term is traceless). The variation is divergence-free,
    so ∂Z/∂h=0 up to boundary terms. PROVED modulo boundary flux; flux vanishes by power counting (χ_cm→∞: about r^5·r^{-10.5}) - ASSUMED, not a rigorous bound.
 2. Let ρ(s) be the integrand of Z at fixed s=Tr W^c without the trace Gaussian. Z(h)=∫d^3s ρ(s)exp[-(s+kh)^2/(16Ck)]=const, and Gaussian convolution is injective => ρ(s)=const (PROVED from 1).
    Check k=1 (PROVED): fermions |w|^8, χ integral |w|^-6, d^4w r^2 ∝ r^5dr ∝ s^2ds, ρ const.
    (Equivalent route: linearise with a central triplet h, Z(h)∝exp of a pure Gaussian.)
 3. Hence      Z_k(v) = (1+kv)^{-3/2} Z_k(0),    <s^{c1}..s^{c4}>_v = (8Ck/(1+kv))^2 (δδ+δδ+δδ),
    so the D^4F^4 integral scales as (1+kv)^{-7/2}. Relative to k=1: [(1+v)/(1+kv)]^{7/2}. v shifts only k-dependence by this smooth factor; no arithmetic (divisor/partition) structure can come from it.
    E.g. turning p(k)/k into σ_{-1}(k) would need v=-0.099 (k=2) but -0.038 (k=3): impossible with one v, and both violate positivity at larger k.
 4. NUMERICAL (k=2, C=1, full 72×72 Pfaffian Metropolis, 4 chains; out_mc.txt):
      SUSY I2: Pf real, <sign>=0.927(3); <s²>/24Ck=0.997(11); (3/5)<s⁴>/<s²>²=0.995(7); Z(v)(1+2v)^{3/2}/Z(0)=0.997(12),0.991(20),0.973(42),1.003(17) for v=.5,1,3,-.25.
      PRINTED I2: Pf complex, Z has complex phase; <s²>/24Ck=0.63(3)+0.51(3)i; Gaussian law fails badly. So the i matters for k≥2 and SWY's FI argument does not hold for the literally printed action.
      I1->-I1: <s²>/24Ck=1.52(1): fails.
    (Also SWY's e^{+2kCJ²} should be e^{-2kCJ²} for real J with their source; the quartic moment is unaffected.)

## Failed / corrected on the way
 First fit had a τ^c transpose error (no solution for either sign); fixed. A sympy rref with tolerance hid small entries (spurious vectors); replaced by numpy rref. Vertex-region sign unresolved (above).

## Weakest steps
 (a) v_disk=0 rests on Chan-Paton universality + SUSY for N≥2 (or on SWY's k=1 number); I did not compute the colour-ordered disk, and SWY's printed signs do not obviously reproduce it.
 (b) boundary terms in the Ward identity. (c) all-k from k≤4. (d) null-space claims are numerical, k=2,3.
 A v at the next order (annulus, two D(-1) boundaries) is allowed by everything here.

## Files
 zm.py (tensors), verifyA.py, fit_nonlinear.py, family.py, familyN.py, eta10d.py, vertexJ.py, export.py + mc.cpp + an.py (MC), out_*.txt.
 MC: python3 export.py 2 susy; ./mc T2_susy.txt 55 4 2 x2.txt > r_susy.txt; python3 an.py r_susy.txt   (E.txt = P^c tensor)
