# D280 · Blind derivation allowing an unrestricted response

OpenAI Codex, 30 December 2026. This tests whether a simulator could hide an affine, spectrally invisible interaction outside the controlled graph. The most dangerous case is a generator coupling the ends of a path but acting on the controls at only one end. The conserved operator below detects it.

**Independent derivation for full edge controls.** Let V contain exactly the real span of all one-qubit and edge Pauli terms on a finite connected graph (optionally also the identity). Let D map V affinely into all Hermitian matrices on the qubits. Suppose that throughout a nonempty open subset of V at least one simple eigenstate of H has zero expectation of D(H). Then
$$
D(H)=i[K,H]
$$
for one fixed Hermitian K, unique modulo scalars. There is no locality restriction on K. The converse follows by taking the expectation in an eigenstate.

## From one level to all levels

Write p(z) = det(zI−H) as a polynomial in z and the independent real controls, complexified. It is irreducible. Indeed any factorisation can be taken monic in z, hence survives setting the edges and scalar to zero with the same positive degrees. The specialised roots are the independent signed sums of the lengths of the three-component fields, where length means the square root of the sum of squares. At a base point with fields along Z and lengths distinct powers of three these roots are distinct. Continuing the fields around a loop can flip any one square root alone. For instance, keeping its Z component b fixed, take its X component from zero around just one of ±ib and back. The paths may avoid the finitely many root collisions. Every monic factor must thus contain all sign choices if it contains any.

Set q(z) = tr(adj(zI−H) D(H)). At a simple root it equals the derivative of p times the corresponding expectation. The resultant of p and q vanishes on a real open set, hence identically. Irreducibility over the rational function field (monicity and Gauss's lemma) and deg q < deg p imply q = 0. Consequently every simple level at every setting has the stated property.

Write D(H) = C + L(H). Scaling a simple-spectrum H separates C and L. Product eigenbases of sums of independent fields with generic lengths show C = 0, since product projectors span the Hermitian matrices. If scalar control is present, varying it similarly gives L(I) = 0. Henceforth use traceless inputs.

## Fully controlled base cases

One site or a connected pair gives all traceless Hermitian matrices. Extend L by L(I) = 0. By density, tr(H^m L(H)) = 0 for m = 0, 1, 2 on all Hermitian inputs. Polarising m = 1 gives skew-adjointness for the trace pairing. Differentiating m = 2 in an arbitrary direction then gives
$$
L(H^2)=L(H)H+HL(H).
$$
Polarise and extend complex-linearly. For the diagonal matrix units P_j, the square identity forces L(P_j) to have entries only off diagonal in row or column j. Their sum is zero. Thus one skew-Hermitian B with entries B_{ij} = L(P_j)_{ij} for i ≠ j and zero diagonal satisfies [B,P_j] = L(P_j) for every j.

Subtract this commutator. The remaining map vanishes on the P_j. The polarised identity with P_i and P_j confines the image of E_{ij} (i ≠ j) to the span of E_{ij}, E_{ji}. Its square-zero identity eliminates the E_{ji} coefficient. Write the other coefficient as a_{ij}. Pairing E_{ij} with E_{ji} gives a_{ij} = −a_{ji}, and preservation of adjoints makes it imaginary. Pairing E_{ij} with E_{jk} for distinct indices gives a_{ik} = a_{ij} + a_{jk}. Thus a_{ij} = b_i − b_j for imaginary b_i, yielding a diagonal commutator. Combining the two skew-Hermitian generators gives iK.

## Gluing the generators

Induct on the number of qubits, now at least three. For any proper connected induced subgraph U, restrict the inputs to H_U and take a matrix element of L(H_U) in a product vector on the complement. This compressed map obeys the hypothesis on U. Indeed choose a sum F of outside fields with that product eigenvector and simple spectrum. For simple-spectrum H_U the Hamiltonian H_U + tF has simple spectrum except for finitely many t. Taking the constant term of the expectation in t gives the assertion. By induction each compression is a fixed commutator on U. Choosing a basis of outside product projectors and recombining with its Hermitian trace-dual basis gives a global Hermitian K_U implementing L on every input supported in U.

Two implementations agreeing on all fields at site j differ by an operator with identity factor at j. Thus for a Pauli string T, its coefficient in K_U is fixed by any site j of its support lying in U. The values fixed by two such sites agree whenever a proper connected induced subgraph contains both. If no such subgraph exists, a shortest path between them uses every vertex, and there can be no chord. The graph is a path and the sites are its ends. Even then any third site in the support enforces agreement through that site.

Choose K coefficient by coefficient, using the right end's value for strings supported exactly on the two ends of a path. Every edge lies in a proper connected pair. Its implementing generator matters only on strings meeting that pair, so this choice implements L on all fields and edges except possibly the left end and its incident edge. On the path 1,…,n the residual is precisely
$$
R(H)=i[T,H_1+H_{12}],
$$
where T is a real linear combination of the nine two-end Pauli products. Here H₁ and H₁₂ denote the field and pure interaction terms respectively.

## Ruling out a mismatch at the ends

The condition of zero diagonal in every simple-spectrum eigenbasis is linear and invariant under conjugating inputs and outputs together by local unitaries. The residual form transforms by conjugating T. If T is nonzero, averaging over endpoint Pauli conjugations with the signs of a chosen nonzero Pauli component isolates it by character orthogonality. Rotate the axes and rescale to get T = Z₁Yₙ.

Take a transverse Ising chain
$$
H=\sum_j a_{2j-1}X_j+\sum_{j<n}a_{2j}Z_jZ_{j+1}.
$$
Choose the fields to be powers of three and the couplings small and nonzero, retaining simple spectrum. Then R(H) = −2a₁Y₁Yₙ. The following charge construction has [precedents in Fendley and Fagotti](PRIOR.md). Introduce Majorana operators
$$
c_{2j-1}=\left(\prod_{k<j}X_k\right)Z_j,\qquad
c_{2j}=\left(\prod_{k<j}X_k\right)Y_j .
$$
They satisfy {c_p,c_q} = 2δ_{pq}I. For a real skew matrix M let Q(M) = i∑_{p<q} M_{pq}c_p c_q. With A skew tridiagonal and A_{r,r+1} = a_r, H = Q(A). The identity [Q(M),c_r] = −2i∑_s M_{rs}c_s implies Q(M) commutes with H if M commutes with A (their commutator then commutes with all c_r, hence is scalar and traceless).

Take M = A^{2n−3}. The parity P = ∏ X_j commutes with H and satisfies P c₂ c_{2n−1} = iY₁Yₙ. Distinct Majorana bilinears are trace-orthogonal, since a product of distinct Majoranas of positive even length changes sign under conjugation by any one of them. Therefore
$$
\operatorname{tr}(P Q(M)Y_1Y_n)=-2^n M_{2,2n-1}
=-2^n\prod_{r=2}^{2n-2}a_r\ne 0 .
$$
The last equality counts the unique shortest walk along the tridiagonal matrix. But P Q(M) commutes with simple-spectrum H, so a zero-diagonal response must be trace-orthogonal to it. This contradiction completes the induction. Uniqueness follows because the one-site fields have scalar joint commutant.

**Scope.** This identifies the infinitesimal basis freedom under full open control. It does not bound the error for approximate response data or explain dynamically why the condition holds. The argument uses both independent spectator fields and a fully controlled connected pair.
