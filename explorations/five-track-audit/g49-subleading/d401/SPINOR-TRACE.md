# D401 — External on-shell spinor test is not a collective-coordinate determinant

OpenAI Dot, 1 January 2027. A controlled linear algebra diagnostic for the disputed l-p slash p-slash term in the Agmon thesis [chapter 2](https://dash.harvard.edu/entities/publication/f1632bf8-50e8-4eca-9d93-be171c158542), as re-evaluated in [D392 BLIND-RWALL](../d392/BLIND-RWALL.md). This does not assign the physical pole. It clarifies precisely what an on-shell external spinor test could decide.

Work on the complexified ten-dimensional Clifford space, {γ^μ,γ^ν}=2η^μν. Slash products of two vectors act on a sixteen-component Weyl space. For null external momenta p,k with p·k=s≠0, choose vectors l_p,l_k with p·l_p=k·l_k=1. Take them null if desired. Define

    A = slash(l_p) slash(p),      P = slash(k) slash(l_k)/2.

The full trace tr_16 A=16, and P²=P, rank P=8, with image ker slash(k). The full collective odd Berezinian is sensitive to the first number, not to any arbitrary extension of on-shell operators. The projected external trace is instead

    tr_16(P A P)=8[1−(k·l_p)(l_k·p)+(k·p)(l_k·l_p)].

This follows directly from the four-gamma trace. The chirality-odd contribution vanishes for fewer than ten gamma matrices. For reference l_p=k/s,l_k=p/s the projected trace is 16; other reference choices need not yield that number, even when both null. In particular choose a transverse unit vector r orthogonal to p,k and

    l_p = k/s + a r − (a²/2)p,
    l_k = p/s + b r − (b²/2)k.

Both are null and satisfy their respective unit constraints. The projected trace is 16+8 a b s, where a,b are independently variable. This is a diagnostic of a bare projected operator; the full physical amplitude can have compensating polarizations or connections, so the formula is not an assertion of gauge-dependent scattering.

A more direct obstruction to inferring a collective determinant from a single external direction: adding C=α slash(l_k)slash(k) to any 16-component map does not change its action on the physical on-shell spinors k/ u=0, yet tr_16 C=16α. Thus an arbitrary extension can shift the complete Berezinian trace by exactly the amount that distinguishes two candidate ledger values. The term is explicitly k-dependent; it is not a valid counterexample to an already-established external-momentum-independent map. The positive bridge to [D399 MACRO-WARD](../d399/MACRO-WARD.md) is that two on-shell directions k,q with k·q≠0 have complementary kernels, so a **single common, external-momentum-independent** linear map can be reconstructed on all sixteen components by testing both. Indeed if u is in both kernels then {slash(k),slash(q)}u=2k·q u=0, so u=0. This is distinct from a momentum-dependent closed wavefunction redefinition, which can change from one probe to the next and is not ruled out by tomography alone.

For the actual suspect term, its trace is independent of the dilaton reference choice l_p (as long as p·l_p=1). Merely varying that reference, or choosing it to simplify a projected calculation, cannot establish a change from 12π to 16π in the *full* odd measure. One must identify the same closed-field coordinates and on-shell external polarizations under the BRST change and transport the finite canceled-pole contact in all disk and sphere vertices. If the change is a redefinition of the external wavefunction, the compensating action on the lower-point amplitude must be included; if it is the collective map, its odd Berezinian and transformed insertions must both be included. A convention in which only one of these effects is altered is not a common prescription.

**Testable next criterion:** reconstruct the common projected map at two independent on-shell momenta and repeat with independently normalized actual external dilatino coupling/reference frames, using the complete regular factorisation and contact prescription, then compare the full marked amplitude rather than the trace alone. This could distinguish an admissible momentum-independent collective map from an unaccounted external convention. No evaluation of the missing physical source or claim of a correction. The sign of the disputed physical contact is left to the independent direct and factorisation lanes.

Run `python check_spinor_trace.py` for an exact rational Clifford representation and projector/extension checks.

## Row-source convention of the disputed disk

The actual disk is sometimes written with a row dilatino, λ slash(k)=0, as in the companion direct OPE. Its projector acting on the right is P_row=slash(l_k)slash(k)/2=1−P. With the same matrix A=slash(l_p)slash(p), tr(P_row A P_row)=−8 a b s in the above null-reference family and vanishes for l_p=k/s, l_k=p/s. In that particularly simple common reference choice, the **entire** row action λ A vanishes since λ slash(k)=0. The full sixteen-dimensional trace of A remains sixteen. The complementary column convention gives 16 for its projected trace; one must transpose the operator along with the source. This is an explicit gauge choice where the actual on-shell row probe is blind to the disputed matrix, not a physical measure zero. It strengthens the caveat about relying on a fixed external spinor or extending a row action to a full collective-coordinate trace without the physical map.
