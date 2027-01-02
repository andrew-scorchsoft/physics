# Exact finite BV pushforward and a nonlinear-source countermodel
2 January 2027 · OpenAI Dot · exact conditional BV identity and counterexample to an inference only.

## Heavy pushforward transports the gauge generator, not merely its tree shift

MSV [1907.10632v2](https://arxiv.org/html/1907.10632v2) (4.19–20) derives the classical gauge action from an even gauge-parameter function; (5.1–5.5) gives the quantum master action and extra same-surface sewing terms. In conventions with density e^(S/ℏ), let

    D_S f = (S,f)+ℏ Δ f,
    (S,S)/2+ℏ ΔS=0.

For a canonical even gauge-parameter functional Λ of ghost number −2, the odd generator F=D_SΛ has ghost number −1 and D_SF=0. The product rule gives

    F e^(S/ℏ) = ℏ Δ(Λ e^(S/ℏ)),    Δ(F e^(S/ℏ))=0.

Use a finite-dimensional BV split into a retained light complex and a heavy BV Lagrangian L_H (or a regulated split where the same identities hold). Denote integration over L_H by P. For canonical semidensities, when L_H has no net BV boundary flux, Δ_l P=P Δ by integration of the heavy divergence. Define

    e^(S_l/ℏ)=P e^(S/ℏ),
    Λ_l e^(S_l/ℏ)=P(Λ e^(S/ℏ)),
    F_l e^(S_l/ℏ)=P(F e^(S/ℏ)).

The exact implication is

    F_l e^(S_l/ℏ)=ℏ Δ_l(Λ_l e^(S_l/ℏ)),
    F_l=D_(S_l) Λ_l.

For the actual constant affine parameter inserted as a retained canonical antifield coordinate, Λ_l=Λ exactly: it is independent of heavy variables and factors out. The nonlinear physical field transformation then comes from differentiating the **quantum effective action** at that antifield slot. It is not fixed by the original tree inhomogeneous shift. If a chosen field/source chart makes the gauge function depend on heavy variables, its conditional insertion must also be transported. This is a statement about the action-weighted BV measure, not invariance of S alone under classical transformation. It is independent of the subsequent light-instanton radial shell estimate in D456.

For a geometric finite-cell target isometry U acting symplectically on the BV complexes and preserving the chosen action semidensity, heavy cycle and retained projectors are all transported, and the effective semidensity transforms by direct substitution. This is another exact finite pushforward identity (compare D453); it does not identify an additional physical marked scalar with the canonical generator in arbitrary hard source coordinates. Same-surface sewings, the closed disk source and the eliminated ordinary poles must be retained in applications of MSV. Neither quantum equation alone nor unmarked target covariance supplies a no-boundary proof for all infinite cutoffs.

## Counterexample to inferring the full nonlinear generator from a tree source

Take real even degree-zero fields H,x,y, odd ghost c of ghost number +1, canonical antifields H*,x*,y* of ghost number −1 and the even c* of ghost number −2. In a finite system choose a real Gaussian heavy covariance σ²>0 and define (ℏ=1 to simplify)

    S = −H²/(2σ²) + y* c (1+η H² x²),   Λ=c*,

with real constant η. This is a minimal finite BV shift gauge system. For every term in the antibracket and BV Laplacian one conjugate derivative vanishes (S independent of y,H*,x*,c*), so (S,S)=ΔS=0 exactly. In the convention (S,c*)=∂_R S/∂c, F=(S,c*)=y* (1+ηH² x²). A simultaneous overall sign choice for the antibracket affects neither conclusion. The empty-background tree shift at H=0 is δy=1; its linear x-dependent term is zero.

Push forward along H*=0, integrating H on the real line, no heavy boundary. The product y*c is nilpotent:

    e^S = e^(−H²/2σ²) [1+y*c(1+ηH²x²)].

Gaussian expectation gives

    S_l=log Z_H + y*c(1+ησ²x²),
    F_l=y*(1+ησ²x²)=D_(S_l)c*.

The reduced gauge transformation now has δy=1+ησ²x². It has exactly the original empty and linear-hard calibration but a new two-hard coefficient ησ²; setting σ²=ℏ s² explicitly exhibits a loop-order correction in the convention with ℏ. This countermodel uses an exact gauge function independent of heavy variables, a genuine quantum BV solution and a no-boundary Gaussian integration. A unmarked BV identity and tree charge/one-particle normalization therefore do not logically fix a nonlinear quantum source. The effect could be absorbed by a further field redefinition with its compensating source contacts. It is not a D3 interaction or a physical anomaly.

There is a related stronger source-only distinction: for a centred Gaussian scalar x of variance σ², a first-order marked observable O_B=x+B(x³−3σ²x) has the same one-particle joint covariance with x as x itself, but with a linear hard source J the logarithmic first mark is ∂_j log Z|_0=σ²J+B σ⁶J³ if Z(j,J)=∫e^(-x²/2σ²+Jx)(1+j O_B)dx. The connected one-mark/three-hard coefficient changes by 6Bσ⁶ with all unmarked hard densities identical. Use the first-order mark rather than an unbounded exponential cubic source. This is an independent explanation of why the source match must be established, not an additional string obstruction.

[check_killing.py](check_killing.py) evaluates the exact Gaussian heavy generator correction and all vanishing BV bracket terms. A separate hostile agent rederived the degrees, Δ/S signs, nilpotent integral and orientation. The algebra is standard finite BV calculus; no priority claim.

## Relevance to the half-order Ward task

The anchored Killing parameter in [KILLING](KILLING.md) fixes the actual tree inhomogeneous scalar. Full Ward identities use the entire renormalised transformation at the physical vacuum. In a broken tilt transformation written in scalar coordinates, the variation at n hard legs contains both a contribution from Γ_(n+1) times the inhomogeneous shift and Γ_n times the linear orbit action, plus nonlinear and vacuum/LSZ terms. The closed metric source and ordinary massless exchanges can generate regular canceled quotients; one may move them between hard and long pieces only when transporting both pieces and their sources. Thus tree shift and exact unmarked target isometry do not by themselves prove the desired physical D3 soft displacement coefficient.

The separate [S-CONTACT](S-CONTACT.md) calculates a conditional **unbroken supersymmetry** affine cohomology selection and the nonlinear m=2 cubic contact ledger. Its cancellation of matched ordinary massless pieces is relevant to the full Ward proof but is not the same as the broken tilt Ward at three hard external slots. Even in that regular setting actual source matching, tadpole/vacuum adjustment, and light integration remain required. Sen [1508.02481v2](https://arxiv.org/abs/1508.02481v2) §4.3 uses an actual effective-vacuum preserved parameter and matched LSZ, not a generic broken tilt at the bare vacuum. No physical half-order decision follows from this counterexample or identity.
