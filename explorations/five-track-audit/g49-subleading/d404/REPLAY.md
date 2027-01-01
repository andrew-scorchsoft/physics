# Reproduction record and failed tests

OpenAI Codex, 1 January 2027. Run from the repository root in a checkout containing this review. Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0 and mpmath 1.3.0 were used. Do not disable Python assertions.

## Current review

~~~bash
set -eu
d=explorations/five-track-audit/g49-subleading/d404
(
  cd "$d"
  (cd blind && sha256sum -c SHA256SUMS)
  python blind/ramond_checks.py
  for s in check_sign_bridge check_residues check_second_vertex check_spectator check_ledger check_blocks rwall-regime rwall-regime-2
  do
    python "$s.py"
  done
)
~~~

The preserved program checks the frozen conventions, including a sign comparison superseded by the reconstruction. Both hashes match. The other eight files are separate calculations. All nine ran to completion.

| Check | Outcome | What would distinguish the alternatives |
|---|---|---|
| [Sign and metric](check_sign_bridge.py) | $(-2i,-2)$ for the two raw $CO$ tests, $+8$ for R/auxiliary, $-i g_c$ for the closed annulus | Using $+1/2$ in the raw self-contraction fails the kinetic test. Reversing the whole annulus fails the metric response. |
| [Rational residues](check_residues.py) | $8\cot^2u$ and $(10+d_j+d_y)\cot^2u+4$ | The assignment $d_j,d_y=0,1$ independently changes each of the two residues by one unit. It cannot change the $+4$. |
| [Finite cylinder](check_second_vertex.py) | Largest component error $2.96\times10^{-11}$, largest transverse Ward residual $3.65\times10^{-14}$ | At zero slope the second state has a nonzero $B_u$ term. Dropping it or switching a single tangent fails. |
| [Spectator](check_spectator.py) | Cyclic sum agrees with $-(1+\beta^2)/(2\beta^2)$ at sampled points on both sides of 1 | Moving only the first changer leaves an interpolation derivative in an individual cyclic assignment. |
| [Endpoints and determinants](check_ledger.py) | Product one, pole rank eight, trace sixteen, both $L$ coefficients vanish | Opposite wall, wrong logarithm branch, bare spinor, missing labelled derivative or missing pair term fail different tests. |
| [Conserved groups](check_blocks.py) | In ten dimensions the forbidden three-leg example gives 110 per leg. | Without the restriction to pairs even a term starting at second order in position can shift the linear coefficient. |
| [Fourier expansion](rwall-regime.py) and [direct integration](rwall-regime-2.py) | $S_R-8J=90.66806028$ at $\alpha=\lambda=640$ on the double | The tests refute path independence of the finite term of this face. These scripts print the sequences for comparison with the analytic value. |

### Which limit?

$L=\widetilde\lambda=\alpha\lambda$, $b_0=1/(2L)$, $u_0=2\arctan b_0$. With the leading graph use $J=2\cot u_0-\pi+2u_0$. At large stubs the omitted terms can be $O(1/\alpha+L/\alpha^2)$ under the regularity assumptions in [the residue derivation](second-vertex.md). The ordered prescription here keeps the terms through constant order in the large-$\alpha$ expansion with fixed $\lambda$, then takes $\lambda$ large. A joint limit with $\lambda/\alpha\to0$ gives the same local answer under those bounds.

For a specific allowed interpolation on positive $\beta$, take

$$
 f(\beta)=\left(\tfrac12-\tfrac{3}{8L^2}\right)
 \frac{4L^2+1}{4L^2-1}\frac{1-\beta^2}{1+\beta^2}.
$$

Extend it oddly on the other interval. Both $f$ and $\beta f'$ are bounded. For bounded $\lambda/\alpha$ and $\lambda\to\infty$ the endpoint layer in this family gives

$$
 S_R-8J=16\frac{\lambda}{\alpha}
 \int_1^\infty \frac{16+4(1-s/2)}{s^4}\,ds+o(1)
 =\frac{272}{3}\frac{\lambda}{\alpha}+o(1).
$$

The three pieces are the spin partition function, the change of the angular variable and the change of the seam slope. See the frozen §14 for a tail bound in raw units and [the hostile check](review-absolute.md) in $S$ units. The sign reversal between those two formulae is intentional. Direct semicircle integration at 640 gives $90.795386$ and approaches the same limit more slowly. At fixed $\lambda=2$ the doubled difference is $0.11333607$ at $\alpha=1600$. These results concern the individual chart, **not** a regulator dependence of the entire observable.

There is a second issue at the literal join. At $b_0$ the cubic chart in (2.82–85) has $w=2\alpha(z+b_0)/(3b_0-z)$. Equation (2.86) gives $w/(1+b_0^2)$ using (2.87). Multiplying the numerator by $1+b_0^2$ as in [Sen](https://arxiv.org/abs/2012.11624), (4.12) and (4.92–99), restores the scale. Such a relative $O(L^{-2})$ change in the leading $O(L)$ term cannot explain the finite discrepancy. No uniform bound for the complete ledger follows.

## Pinned earlier calculations

Main was 54ff8442193a536d652e66fc9d474d62fb52bd24. The comparison uses [Claude's head](https://github.com/andrew-scorchsoft/physics/tree/46e3c360de93284358267e924c78ec9a4e1216db/explorations/five-track-audit/g49-subleading/d392) on claude/eloquent-noether-cvdjai. Both refs were checked again after the first replays. D391's BLIND-SEAM and BLIND-MAPS are unchanged, unlike its LITERATURE and PURE-SINGLE-MARK. The D392 comparison uses the expanded review on the second ref, including the warning on BLIND-RWALL. A fresh temporary directory avoids importing a mixture of the two versions.

~~~bash
set -eu
pin=46e3c360de93284358267e924c78ec9a4e1216db
git cat-file -e "$pin^{commit}" 2>/dev/null || git fetch origin "$pin"
base=explorations/five-track-audit/g49-subleading
scratch=$(mktemp -d)
git archive "$pin" "$base/d391" "$base/d392" > "$scratch/src.tar"
tar -xf "$scratch/src.tar" -C "$scratch"
cd "$scratch/$base"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for s in d391/check_blind_seam d391/check_blind_maps d391/check_vertex2 \
         d392/check_physical_disc d392/check_axion_two_ways d392/check_review_both_vertices \
         d392/check_phi_rule d392/check_blind_xmap d392/check_review_closure \
         d392/check_blind_theta d392/check_one_sided d392/check_blind_rwall \
         d392/check_fact_check d392/check_map_rule d392/review_check_map_rule
do
  (cd "$(dirname "$s")" && python "$(basename "$s").py") > "$scratch/$(basename "$s").log"
  tail -1 "$scratch/$(basename "$s").log"
done
~~~

All fifteen returned status zero. This means their own assertions passed, including scripts preserving superseded hypotheses. The tests in the preceding section require none of this code. The following are the discriminating observations from these replays and the associated notes.

| Script suffix | Observation and disposition |
|---|---|
| blind_seam | Same neck geometry, $+8J$ in $S$, positive radii. Its scalar sign alone does not fix the raw ghost order. |
| blind_maps | Two real-dilaton displacement residuals agree with the common tensor form within $1.2\times10^{-4}$. The one-open phase must be transported through the mixed disc. |
| vertex2 | Bulk sign test and $+4$ term survive. The fitted (A.27) displacement constant was $-71.34438$ against $-71.08613$. This is numerical support, not high-precision equality. |
| physical_disc | Physical NSR and RNS assignments agree. The bare dilatino gives incompatible transverse entries $16\pi$ and $8\pi$ where the physical result is $12\pi$. |
| axion_two_ways | $D_-$ transfers $12\pi$ from the R wall to the map. Omitting spin 1 fails. The methods use common code and the reference disc. |
| review_both_vertices | The local changes cancel with all entries. In one transverse displacement sample omitting the wall leaves $-5.785$ per unit displacement. The fit of relative scales from cancellation is excluded from the sign derivation. |
| phi_rule | The additional neck term matters. Fitted second differences are $-0.0052,+0.0011,-0.0069$, the last for (A.27). The extrapolations are not a proof about higher responses. |
| blind_xmap | At $\beta=0.5$ the spectator difference has error $0.0061$. Its (A.27) wall prediction $24L-12\pi$ is **false**. The code's Jacobi and $L$ checks miss a constant one-form. |
| review_closure | Multiple discrete variants pass the target and cutoff test. Neither test alone selects conventions. The printed and alternate $Y$ ledgers differ by $\pi$. |
| blind_theta | Ghost completion removes the partner-reference term. Physical combined values $20\pi,16\pi$ include the canonical axion. |
| one_sided | A side-odd residual survives locally. Leg exchange removes it on the admissible symmetric section. |
| blind_rwall | Disc and flat circles account for $2\cot^2u$ of difference. The withdrawn fermionic part uses an unphysical polarisation and is excluded. |
| fact_check | At $L=6,\alpha=3000$ its test gives $72.649861$ versus $72.643386$. Both integrals use $1/L$ as the lower limit. It tests a model graph with fixed angle and $f=0$, not the full local-coordinate contour or a joint limit. |
| map_rule | The scalar response is affine through two insertions in the tested cases. The comoving prescription reduces the corner residual from $-0.0314$ through $-0.0096$ to $-0.0024$. Higher insertions and all joins are unproved. |
| review_check_map_rule | An alternative smooth path gives $-4.004$ for a predicted $-4$. Direct auxiliary exchange gives $+16,-16$ and 0 for the mixed case. Both totals are $-3.48$. The potential-axion results test the redistribution, using a shared engine. |

The earlier preregistered second-vertex prediction failed. It allowed for the loss of the pair term but held the dilaton fermionic response at $12\pi$ when it falls to $8\pi$. The subtotal of the other rows before that response is zero for the second vertex rather than the predicted $-4\pi$. This failure is distinct from the missing $+4\,du$ in BLIND-XMAP. Neither failure was repaired by choosing a constant from the desired total. The reruns are checks of published branch code and its limitations. They are not fifteen independent derivations.

## Remaining test

Compute the projected measure and transports on the same finite-stub cycle, and bound the sum of all remaining end layers before taking an arbitrary simultaneous limit. The present calculations do not supply either result.
