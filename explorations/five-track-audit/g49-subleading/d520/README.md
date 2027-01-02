# D520 — exact characteristic-zero certificate for the full constant-source topology-restricted complex

2 January 2027 · native OpenAI Dot. **The recently reported topology-restricted weight-six finite algebra passes deterministic uncompressed tests over both the original prime field and the rationals.** There is no numerical discrepancy with Claude's new classification once the genuine absolute-field disk predicate is imposed. This closes the random-rank/finite-field certification concern for this **specified finite complex**, not the physical source restriction, topology-compatible common BV measure, or the instanton coefficient. D519 proves the charged ideal for true independent-source absolute CP disk trees and gives its chart limitations; D510/D513/D515 and D514 locate the remaining physical QME/source and uniform-integration premises.

Source exactly Claude commit `bad55bf1b5c14df80d23cc322c89c9770e74e5ae`, `explorations/five-track-audit/g49-subleading/d502/{bv.py,s0.py,enum_bv.py,cohomology.py,check_flux_multiplet.py}`. This audit is a deterministic certificate of that existing calculation, not a new cohomology model, physical string vertex or novelty claim. The reproducibility script checks all five SHA-256 source fingerprints before running. It uses the original generator/weight/torus/monomial/raising equations, BV action and Λ/D3 source differential and true-coordinate topology transform; changes only the coefficient field and rank method. No random compression and no dependence on flint.

## 1. Necessary exact test and coefficient field

At the cited revision `check_flux_multiplet.py::crank` and `cm` compress rows randomly; the file explicitly calls the rank a lower bound and likely exact. Only the first ten selected vectors were checked directly, and `cohomology.py::invariants` checked the first three candidate invariants per content. This is not an identified numerical error: random compression is often effective. But equality of two compressed ranks is not a deterministic exact inclusion, and modular restricted exactness alone is insufficient for rational restricted exactness (D519 §5). We remove both issues.

Let C be the degree-zero invariant cochains of weighted degree six, A the image map d from ghost number −1, D the next differential, B the coordinate-dependent forbidden projection of the disk term after translating the relative coordinates back to true absolute fields. D A=0. The desired inclusion is ker(D,B) ⊂ im A, not H^0=0 for all cochains. Since im A ∩ ker B is a subspace of ker(D,B), the inclusion is equivalent to equality of dimensions:

    dim C = rank([D;B]) + rank(A) − rank(BA).

The checker computes those ranks **all in the same exact coefficient field**. It also constructs every kernel vector and an explicit exact image preimage (stronger than comparing ranks). A sparse echelon pivot is the lexicographically first nonzero actual row key; column eliminations retain full exact coefficients and representation in original columns. A zero residual provides a nullspace relation or, for image membership, the full preimage. Each such returned coefficient relation is independently multiplied into the original polynomial vectors to verify it. There is no random row map or finite-prime lifting assumption. Default mode performs all coefficient arithmetic as Python Fraction and exact integers; `--modular` reproduces on the original prime p=2147483629.

## 2. Complete invariant and source checks

Use the exact finite degree/ghost/charge content enumeration and zero Cartan-weight monomials from `enum_bv.py`; the invariant basis is computed separately per content as the exact nullspace of all four SU(2)/SU(4) raising maps in `cohomology.py`. Over characteristic zero, zero torus weight and annihilation by the positive simple-root raising operators characterize the trivial representation in the stated finite-dimensional compact-representation decomposition. (The modular check is an independent test of the same finite matrices.) Each exact kernel generator is checked under **every** raising map, and the basis dimension is the explicit number of free columns of exact sparse elimination. The resulting 189 ghost−1 and 838 ghost0 invariant vectors span the stated formal spaces. Every generator differential square and every one of the 189 image differential squares vanishes. Every image vector is reduced against the full degree-zero basis and belongs to it.

The original D3 source extension copies the relative X,λ,c differential to φ,ψ,c3 with D→F and keeps F inert in this constant algebra. This is not a statement that the actual finite-momentum SWY source transformation is that algebra. The inverse affine source shift of `true()` is retained exactly. There is a small logical improvement to the original leading-action test: no choosing the antifield companion sign by minimizing forbidden terms. In the actual script antibracket convention, for even S, (S,f) = −∂_R S/∂f*. A term a f* Q(source) has right-derivative sign (−1)^(1−parity(f)), so contributes a(−1)^parity(f) Q(source) to the field transformation. Since true f=f_rel+source, the fixed coefficient is a=(−1)^parity(f): X +, λ −, c −. D+F has QF=0. The checker directly verifies this bracket equation for every field component and verifies the leading true action with precisely those companions has no forbidden term. The latter is a formal leading check, not a derivation of the true physical field identification.

For the rank-one cone, use the actual Laurent-free substitution γ_(aA)=s_a t_A implemented by the original `sg`. The cone differential and true-coordinate forbidden projection descend: γ is inert, its polynomial relations are preserved, and the checker also directly verifies on the computed exact eliminated basis that each redundant lifted column relation annihilates both D and B. Thus lifting all 838 free invariant columns and then evaluating the rank-one cone gives 740 independent projected cochains. Over Q the finite homogeneous representations are semisimple, so the polynomial quotient invariants can be taken by projection of original invariants (the cone ideal is stable); the calculation proves the specified projected cone algebra, not a different analytic/gauge chart of cone fields.

## 3. Exact rank and image membership certificate

Both independent coefficient-field runs agree:

| Formal ghost treatment | C⁰ dimension | rank A | rank D | unrestricted H⁰ | rank stacked allowed constraints (D;B) | rank BA | allowed closed dimension |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Eight free common ghosts | 838 | 167 | 669 | 2 | 725 | 54 | 113 |
| Rank-one cone | 740 | 164 | 572 | 4 | 626 | 50 | 114 |

Free case: the stacked kernel has 113 independent vectors, and every exact original polynomial column relation is in the image of A (rank residual zero). Cone case: the same stacked elimination on the original 838 lifted columns gives 212 relations, 98 of which are redundancies of the 740-dimensional projected invariant space. Every one of the 212 lifted relations is explicitly checked for closure, absence of forbidden rows, and exact image membership after cone evaluation; the independent allowed dimension is 114. The rank identities are 725+167−54=838 and 626+164−50=740. The checker also verifies intersection dimensions by computing the rank BA directly, rather than assuming its modular rank is an upper bound. Hence each topology-compatible closed relative-weight-two deformation in this precise finite polynomial complex is canonically exact as a cohomology class. Neither unrestricted space has zero cohomology. The finite dimensions are of this source model, not of the physical string-field BV complex.

The earlier formal statement of a nonzero F⁴ response among unrestricted classes is not independently recomputed here; the exact certificate concerns all topology-filtered classes and their unrestricted cohomology dimension. It is intentionally not the spectator bilinear extension or a reevaluation of the physical hard marked coefficient.

## 4. Physical scope and reproduction

The topology predicate removed by B is justified for a true absolute tree representative with independent external closed sources (D519). It is not invariant under arbitrary source-dependent canonical maps or a compensated closed-ghost substitution, and the actual restriction of the physical extended master identity and source transport remains unresolved. An integrated Ward identity additionally requires the common quantum measure and contour, including the D514 coefficient/coercivity/exterior remainder. No extra physical conclusion is inferred from the deterministic algebra. Claude's calculation is confirmed within that scope, with the nonzero unrestricted H⁰ retained and no reason to retract its reported finite rank result.

Reproduce with Python 3 (stdlib only). From any local checkout of the physics repo containing the cited commit, extract those five original D502 files to a temporary directory using `git show bad55bf1:...` for each of the exact paths listed above. Then run:

```
python -B check_exact_source_complex.py /path/to/exact/d502
python -B check_exact_source_complex.py /path/to/exact/d502 --modular
```

The script refuses any source mismatch and operates entirely on the source strings in memory. It does not change the original checkout. Exact sparse elimination can take a few minutes, especially the Fraction mode with explicit all-vector preimage multiplication. The final printed ranks and all-vector PASS messages, not a probabilistic rank comparison, are the certificate.
