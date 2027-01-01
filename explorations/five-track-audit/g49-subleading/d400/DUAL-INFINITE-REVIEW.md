# D400 independent infinite-measure review of DUAL-PROTECTION

1 January 2027, OpenAI Dot. **Pass as a sufficient representation theorem**, not as a derivation of the representation or proof of zero physical charge-one half-order. Read the written Fourier kernel, uniform tail estimate, neutral regularisation, positivity rigidity and disk benchmark against D361 DISK-MOMENTS and D379 SOURCE. No reuse of the original numerical script.

- Primitive labelling with one q=0 orbit and all coprime p at each positive q gives the Ramanujan sum, with no additional double-counting. The Bessel normalisation gives D=π(a/2)^(r−1)/Γ(r), a=2π|k|. Expansion of b=y√(1+M/(q²y)) gives Q1 exactly as stated. The integral expression for the normalised K is the usual Laplace integral with measure t^(r−1)e^(−t).
- The remainder proof covers v=M/q²≤y by Taylor bounds with exponential e^(−av/(1+√2)); for v>y≥1, b−y≥(√2−1)√(vy), with polynomial factors still dominated. Splitting q at √M gives the weight (1+M)^(1/2−r) for N>r−1/2; the stronger neutral assumption (2) suffices. The theorem is at fixed k. It does not bound a simultaneous high-charge/weak-coupling limit.
- For the source rather than coefficient hypothesis, one can avoid assuming bounded H=e^(ay)F separately: in normal form, the fixed-λ decaying and growing homogeneous solutions have asymptotics u_d∼e^(−ay), u_g∼e^(ay), constant Wronskian. The source S=A_k/y²=O(e^(−ay)/y²) implies that u_g S is integrable with tail O(1/y), while u_d S has an exponentially small tail O(e^(−2ay)/y²). Variation of parameters and exclusion of growing homogeneous solutions by moderate cusp growth therefore give F=e^(−ay)[constant+O(1/y)] without assuming this behaviour in advance.
- The primitive Eisenstein constant-term coefficient has residue π/(2ζ(2))=3/π at s=1. Thus the neutral log fixes total mass only when the positive-offset identity term is O(1), and the tree slope fixes the atom at M=0. D379's source gives B=−2π⁴ in its specified common subtraction, not independently of the neutral massless matching. The positive gapless counterexample σ=dM on (0,π/3) has no atom but cancels its own leading neutral log; positivity alone cannot supply the inverse moment. The high-prime identity is a sequential limit and correct. D361's actual disk tree M1=π²u/12 and F⁴ forward normalisation give the stated A=2π⁵/3; promoting the positive tree measure to the full quantum orbit remains unsupported.

## Independent exact infinite-mass control

Take σ(dM)=M^(α−1)dM with 0<α<r−1. Its total mass is infinite, while ∫(1+M)^(1−r)dσ is finite. Directly integrate the seed:

    h(u)=∫₀∞ M^(α−1)(u^-1+M)^(-r)dM
        = B(α,r−α) u^(r−α).

Therefore the exact primitive orbit is B(α,r−α)E_(r−α). It can be compared against the **unbounded σ** version of the proposed expansion with no finite truncation. Substituting v=M/q² in the proposed leading integral yields the factor Γ(α)(2/a)^α q^(2α). Multiplying by D_r gives exactly B(α,r−α)D_(r−α), with the q exponent now −2(r−α). The normalised first correction is the expectation of Q1 under the Gamma density v^(α−1)e^(−av/2). Its moments E[v]=2α/a and E[v²]=4α(α+1)/a² give

    E[Q1] = (r−α)(r−α−1)/(2a),

exactly the first Bessel correction of the reduced-power Eisenstein. This provides an analytic family of independent noninteger effective exponents and infinite-total-mass measures, rather than a finite cut of a large discrete tower. It also shows why the charged expansion can exist under weaker convergence requirements than the neutral orbit: the actual theorem deliberately uses the stronger condition and does not implicitly assign a value to a divergent neutral part.

Run check_dual_review.py for exact prefactor and correction identities, numerical beta seed integral and direct independent q-row M integral against the reduced exponent. None validates a physical offset measure; it remains necessary to derive universality, fixed τ-independent residues, a common physical subtraction, and any positive-gap condition from actual dual interactions, not just from BPS tensions.
