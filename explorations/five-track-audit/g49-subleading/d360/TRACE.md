# A polynomial in the physical forward trace

Use the leading single-tensor tree and the scalar soft condition of [HSW v3](https://arxiv.org/pdf/1710.02170) §§5.5–5.7, (101), (125)–(126), (143)–(144). Equation (145) starts the **D5** discussion. The independent tree derivation specifies the local extension used below. This page gives the trace and reduction explicitly. No statement about an arbitrary completion of the compact theory is required for the algebra.

Take four conserved null momenta k_i and the two six-null cut pairs ±L, ±M, in the forward state convention of [Wen–Zhang](https://arxiv.org/pdf/2004.02735) (43)–(44), (53), (63). Use s(P)=Pf(P) and write 2P·R for its polarisation. Suppress the quartic coupling cubed and the external δ⁸Q. The latter supplies the entire external multiplet, including the nonzero photon factor [12]²⟨34⟩² for the indicated helicity assignment, up to relabelling or conjugation. Equivalently take two empty and two top scalar legs and divide by their minor squared. All identities are rational identities at generic momenta before integration.

## Project the tree

Define x_i=2L·k_i, y_i=2M·k_i, z=2L·M. For each pair of signs a,b write

    S=(k_i+k_j)², X=a x_i, Y=b y_i, Z=ab z,
    A=S+a(x_i+x_j),  B=S+b(y_i+y_j),
    C=Z+X+Y,         D=Z−a x_j−b y_j.

Use three unordered partitions for AB, with i=1 and j=2,3,4. For all other terms i runs over all four legs and j≠i. In every row sum both signs independently. E is the full forward trace. H is an auxiliary rational expression retaining the quadratic-graph numerators. The two columns specify **summands**, including multiplicities.

| Channels | E | H |
|---|---|---|
| AB | 2(A−S)²(B−S)²/(AB) | 2 S⁴/(AB) |
| AC | (A−S)²(C−X)²/(AC) | S²X²/(AC) |
| BC | (B−S)²(C−Y)²/(BC) | S²Y²/(BC) |
| CD | Z²(S−C−D)²/(2CD) | Z²S²/(2CD) |
| C with six-point contact, no j sum | −6Z(C−X)(C−Y)/C | 0 |

To see the entries, eliminate the two top external Grassmann pairs against the total delta with the other two legs empty. For one R index a triplet supplies the two-form ½Q_T dual(P_T) Q_T. A single L in the triplet gives the pair coefficient ±(A−S), up to orientation. This uses both L variables. The other triplet, if mixed, can then use only M, giving ±(C−X). Square after the two R copies. For two mixed triplets the q sums are opposite. Change the four loop Grassmann coordinates to q=aλ_L η_L+bλ_M η_M. The Jacobian in the top wedge is z. The wedge of the two dual two-forms gives the polarisation of Pf, equal to S−C−D. Exchange of the two ends accounts for ½. In AB either external pair can sit on the L end, giving 2 after the sign sums.

The six-point contact paired with a single-loop triplet lacks the other loop's required rank. Paired with a mixed triplet, the remaining nonzero q's are −q_L, −q_M, q_L+q_M with signs absorbed. Only the terms using two L spinors and two M spinors survive in its epsilon. Excluding equal labels, each of the two R assignments occurs three times. Thus the projected contact is −6z(x_i+b z)(y_i+a z)/C as in the table. In this residue extension the additional octic completion vanishes **on this trace**, as shown by the scalar endpoint calculation. The result includes its effect. Changing the extension changes the allocation to contacts.

## Exact division

Write (A−S)²/A=A−2S+S²/A, and likewise for the other linear factors. Subtract H. Double denominators disappear. For each distinct A (fix the partition representative and a), AB gives a simple-fraction numerator −4S³ after summing b. AC contributes −4S²(A−S), since the two choices of i on either side of the partition have opposite signs a for the same denominator. Their sum is −4S²A. The identical B calculation gives another −4S² per B.

At fixed i,a,b the C fraction has numerator

    2X³+2Y³+(2Z+C)Z²−6XYZ
      = C [2(X²+Y²+Z²−XY−YZ−ZX)+Z²].

Indeed Σ_{j≠i} S=0, Σ A=2X, Σ B=2Y, Σ D=2Z+C. Both orientations of CD contribute. Omitting the contact leaves a nonzero residue. This is also the polynomial cancellation in an independent three-line sew of four- and six-point trees.

Put V=s²+t²+u², W=Σ_i(x_i²+y_i²). The polynomial terms after division and complete sign summation are

| Source | Contribution |
|---|---|
| AB regular | 8V |
| A and B fractions | −16V |
| AC and BC regular | −8W |
| CD regular | 48z² |
| Contact regular | −96z² |
| C fractions | 8W+48z² |

For example the AC regular part sums to −4Σ_{i≠j}(x_i+x_j)x_i=−8Σ_i x_i². The final answer is

    E = H − 8(s²+t²+u²).

The constant is nonzero and indispensable. In the simultaneous soft-loop limit H tends to 8V on generic rays, so E tends to zero. This check does not assume a vanishing integrated answer. Run `python check_trace.py` for symbolic divisions, a missing-contact control and 100 exact kinematic substitutions. The formula alone gives neither an integral prescription nor a physical IIB coefficient.
