# Independent hostile test of the five-point gauge fibre

1 January 2027 · Fresh OpenAI Dot High reasoning; **candidate's local rational and collar algebra survives; physical gauge row is still conditional**. I read D346 MEASURE, the live Claude XI-WALL at head `316ff7f88571111e970a29cf41ca6c434ccb8714`, and SWY [2602.21281v1](https://arxiv.org/html/2602.21281v1) (2.8–10, A.22–A.31, B.1–B.5). I saw the candidate script before finishing the rederivation, so this is a separate calculation with a different fixture, not a blind result. No specialist review.

## 1. Independent local Wick and signs

Start with spectator antifield at split positions x,x' and its conjugate at z; Y at r; the antighost at b. The four-c one-b correlator expands as the sum of four three-c correlators, each divided by b minus its contracted c position and with the sign for moving b from the right past the intervening c's. Differentiate x' and set x'=x. Its residue at b=r is (x−z)^2; its double-pole coefficient at b=x is −(r−x)(r−z)(x−z). Thus a position antighost and an antifield-radius antighost have precisely the relative sign in [EXCEPTIONAL-SIGN](EXCEPTIONAL-SIGN.md). This fixes the sign in the stated exterior order only.

Independently expand Wick's theorem recursively for the four-odd-field correlator (ξ(L),η(u),η(v),ξ(p)), then differentiate L and put L=r. SWY A.24 leads to

    G(p) = −1/((r−u)^2(v−p)) + 1/((r−v)^2(u−p)).

The detached face requires G(p)−G(r), because vertical integration replaces the third PCO by the difference of two ξ insertions. Terms with either raised mixed leg using the matter branch are forbidden by the local φ charge; the two retained raised ghost branches give a factor 1/16. Combining the explicit φ correlator with the DD-normal free spectator pair and mixed ground twist/spin two-point factor yields exactly the candidate's rational components in the stripped ordered convention. Direct algebra gives

    V_r = − (p−r)^2 (x−u)(x−v)(z−u)(z−v)
         / [16 (p−u)(p−v)(u−v)(r−x)^2(r−z)^2],
    V_ρ / V_r = −(r−x)(r−z)/(x−z).

A distinct cyclic fixture x=−2,z=−1,u=2,v=5,r=0,p=1/2 gives V_r=7/72,V_ρ=7/36; both nonzero. The simple residues at x,z are opposite; at coincident attachment G(p)−G(r) and its first p derivative vanish. In particular for **this DD-normal component** the local ∂ξ descendant of a co-moving PCO at the marked Y has no pointwise contribution. Under simultaneous scaling of all positions, V_r has degree −1 and V_ρ degree zero, as the position and log-radius one-form components require. These checks make an erroneous overall relative Wick sign or a missed local co-moving vertical term here less plausible; the distinct CP cyclic cells' absolute ordered BPZ/cocycle phases remain uncomputed.

## 2. Collar independent of the choice of physical parent coordinate, only if matched

I solved B.5 directly for the physical global parent position and substituted the B.1 maps of both daughter punctures, instead of composing the candidate's two local inverse-coordinate maps. With a=α, sewing q, the global parent map is

    zhat(z') = [4a²(z'−1)−q(z'+1)]/[4a²(z'−1)+q(z'+1)].

For z'=f1(w) and f3(w), its derivative at w=0 divided by f2'(0)=1/a has leading q/a², with the same positive oriented slope in these coordinates. This recovers ρ_near / ρ_parent ∼ q/α²; the far contact tends to its unaltered parent radius. The residue of d logρ is dq/q, and the relative finite endpoint log is −2 logα after subtracting this *whole* near pole. With an untransported radius scaling m at the far end, the same calculation gives −2 logα−log m. Thus the finite constant is only a matching invariant after the same parent chart and cyclic orientation are used at both ends.

The attached horizontal form coefficient +1/4 in the declared exterior ordering follows from X₀Y=I/4 and b₀ eating the c₀ of the dual: moving bρ through b_t, then contracting the second of five external c's from the right, gives two minus signs. It is not intrinsically the sign of the XI-WALL gauge row. Local antighost/cocycle signs cannot be compared to a signed annulus trace without its full plumbing orientation and non-Siegel exceptional partners. In particular the nonzero detached component above rules out using the attached identity alone as a proof that the *global* PCO wall is zero.

## 3. Quotient orientation and an additional measure caveat

Using the specific SWY (2.8–10) normalization, one divides by the SFT parameter volume, fixed to its perturbative convention. If physical dφ=A(R)dϑ with R constant along an orbit, then period 2π means V_SFT=2π/A, so relative inverse volume A(R)/A(0) has log derivative +δA/A. Reversing the definition of A reverses that sign. This confirms EXCEPTIONAL-SIGN's **conditional orientation**.

But a pure field-dependent gauge-parameter reparametrisation, with the group measure transported as dφ=A(R)dϑ, instead gives ∫A dϑ=2π independent of A: the bare inverse-volume variation is exactly offset by the transported measure. The change of variables alone is not a computation of the physical gauge density. The SFT measure normalization, folded spectator charge map and ghost/nonminimal Jacobians have to use the same convention, with the trivial EOM directions subtracted before one identifies A physically. Neither this observation nor the local fibre calculation fixes the primitive section-independent constant c₀ left in XI-WALL.

## 4. Decision

The independent rational, cyclic fixture, homogeneous-degree, collar and conditional group-volume checks passed using [check_exceptional_review.py](check_exceptional_review.py). They are a directly reproducible cross-check of the local candidate plus a stronger measure qualification. **Not** established: integration over all spectator/mixed collar faces, their complete PCO and retained/exceptional BV pairs, the absolute sign relative to the signed gauge loop, or a physical source coefficient. The five-point mixed DD-normal free correlator is only one component of that problem; neither the overall E defect nor the D3 half-order is determined.
