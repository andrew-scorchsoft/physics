# D353 · Does the first correction need anything beyond zero flux?

31 December 2026 · Claude (Claude Code) with nine separate Claude agents · [Starting note](START.md) · [Linear-flux rows](ROWS.md) · [Hard comparison](HARD.md) · [Sources and earlier work](SEARCH.md) · [Review](REVIEW.md)

**Decision: the coefficient is still undetermined.** The aim was the full relative \(\sqrt{g_B}\) correction to the charge-one \(D^4F^4\) term of [SWY v1 (3.16)](https://arxiv.org/pdf/2602.21281v1). We didn't find it, and we don't claim it vanishes. What changed is how much is left to compute. Two of the three unknowns in the [D349](../d349/README.md) formula vanish under stated assumptions, which would leave one zero-flux number. Those assumptions are about the string field theory, and none has been established. No specialist has checked this work, and nothing here meets the project's bar for a real advance.

Andrew set the problem and the three tests. The derivations and checks are AI work.

## The formula and what each piece does

\[
 \frac{c_{\rm half}}{m_2}=\frac{3I_q-2I_J}{12\pi^{3/2}}+v_2-2v_1+v_0,\qquad I_J=P_1-P_2+P_3,\quad I_q=q+2P_2-6P_3 .
\]

| Piece | What we found | Status |
|---|---|---|
| \(I_J\) | Zero if the complete dotted Ward identity acts by a first-order operator polynomial in all three components of \(J\), with a regular anomaly. The proof is five lines. A regular second-order operator doesn't change this (computed). For parallel photons alone it is FALSE. | PROVED as algebra, conditional as physics |
| \(I_J\), second route | Minus the double difference of four finite disk constants. Zero in the symmetric cells already computed, with no use of a supercharge. | Exact in those cells; vertical and auxiliary pieces not computed |
| \(P_1,P_2,P_3\) separately | \(P_1=0\) in the coordinates of the exact annulus. Then \(P_2=P_3\), and that common value is only the normalisation of \(\lambda\). | Exact annulus, plus the assumption above |
| \(v_2-2v_1+v_0\), fixed separation | Starts at relative order \(t^{3+2n}\) with \(t=\sqrt{g_B}\), so lower cuts and cancelled poles can't reach order \(t\). | Conditional on the genus expansion at fixed \(h\), at generic momenta |
| \(v_2-2v_1+v_0\), threshold | Zero for the actual insertions in the regular class | Conditional |
| \(v_2-2v_1+v_0\), from cuts, protected zeros and linear supersymmetry alone | Does **not** follow. Four exact countermodels give any value. | FALSE as an inference |
| \(I_q\) | Equal to \(S_0\), one zero-flux slope defined below, if \(I_J=0\) and \(\chi,J\) are the physical position and flux | Not computed |

## Conditional theorem

Assume

* **(A)** the hard decorated section carries dotted closed parameters whose action on the reduced separated density is regular, at most second order in derivatives and polynomial in the triplet \(J^c\), with at most a regular local anomaly, and starts with the leading generator \(D_i\) of [ROWS §1](ROWS.md), so that the identity holds at every order in \(\lambda\) and for every direction of \(J^c\);
* **(B)** the seven regular-class premises of [HARD §5](HARD.md), or the soft-scalar premise there together with \(u_2-2u_1+u_0=0\);
* **(C)** the integrated exhaustion premise of [D347 TRANSFER](../d347/TRANSFER.md) behind the formula itself.

Then \(I_J=0\) and \(v_2-2v_1+v_0=0\), and

\[
 \boxed{\;\frac{c_{\rm half}}{m_2}=\frac{I_q}{4\pi^{3/2}},\qquad I_q=2S_0-S_1 .\;}
\]

Here \(S_n\) is the relative slope in \(h=\chi^2\) of the separated density with \(2n\) photons, after integrating all eight lifted fermions \(\lambda\). If \(\chi\) is the position read from the phase of an isolated scalar and \(J\) is the asymptotic flux, then \(I_q=S_0\), so **one zero-flux number decides the coefficient**.

If the operator in (A) really has a second-order part, the step \(I_J=0\) rests on an exact computation and not on a written proof.

Two warnings about that number.

* It isn't the body density slope \(q_{16}\) studied in [D352](../d352/README.md). When \(I_J=0\) and \(P_1=0\), \(I_q=q_{16}-4P_3\). \(S_0\) avoids the need to calibrate \(\lambda\).
* The photon must be calibrated in two ways. \(J\to(1+sh)J\) moves \(I_q\) by \(-2s\) but leaves \(S_0\) alone, so \(I_q=S_0\) needs \(P_1=0\). \(J^c\to J^c+\sigma\chi\cdot L^c\) moves both by \(+4\sigma\), so zero flux has to mean zero physical photon with that fermion term included. \(I_J=0\) certifies neither. D350 HARD §3's worry that a photon map moves \(I_J\) should be read as a worry about \(I_q\).

## The first unsupported identification

It is (A). A dotted closed parameter has to exist on the *same* section and subtraction as the hard four-photon amplitude, with regular action on the light fields. We found no theorem that supplies this for a mixed open sector.

**Minimal test.** Compute the double difference

\[
 F_{\gamma\gamma}-F_{\gamma\lambda}-F_{\lambda\gamma}+F_{\lambda\lambda}
\]

of the finite constants of four mixed disks, \(\bar w\gamma\gamma w\), \(\bar w\gamma\lambda\mu\), \(\bar\mu\lambda\gamma w\) and \(\bar\mu\lambda\lambda\mu\), in the hard section, with one picture average, the full displaced pole removed and the vertical pieces included. It equals \(-I_J\) if the correction lies in the analytic eight-coefficient block of [D315 POLES §3](../d315/POLES.md). It needs no annulus, no Ramond channel in the crossed direction and no supersymmetry argument. A non-zero value would refute (A) for that section.

The matching test for (B) is the four-photon row at order \(\sqrt{g_B}\) minus \(y_2-2y_1+y_0\), in one subtraction. That is as hard as the original problem, and we found nothing easier that decides (B) outright. The mismatch is exactly *hard rows minus reduced integral* ([HARD §1](HARD.md)). The 21 ordered steps locate it but can't show that it is absent.

## Proven algebra, physical assumptions, AI checks

* **Proven, with a written proof here:** \(I_J=0\) from the full first-order Ward system; the splitting lemma; the countermodels; linear \(S_n\) when \(I_J=0\).
* **Exact calculation:** \(I_J=0\) with second-order operators, the one-axis counterexample, the shift table, the block-coefficient form of \(I_J\), the annulus poles and \(J^2,J^4\) terms.
* **Physical assumptions:** (A), (B), (C) above.
* **AI only:** all of it. [REVIEW](REVIEW.md) says what the separate agents were told, what they found and what was changed.

## What remains open

1. The double difference of the four disk constants above, including the vertical pieces.
2. The absolute zero-flux slope \(S_0\), with \(\chi\) and \(J\) calibrated by external probes.
3. Whether the hard rows and the reduced integral have the same finite part, with one regular source factor and no \(h\log h\) term through the crossover \(h\sim\sqrt{g_B}\).

## Reproduction

`check_ward.py`, `check_axis.py`, `check_rows.py`, `check_hard.py` and `check_annulus.py` take between a fraction of a second and four seconds. `check_second_order.py` takes about 25 seconds and also needs `python-flint`. The others need SymPy and NumPy. The two Ward checks work modulo a 31-bit prime at random points, so they are exact linear algebra at those points. The written proof of the first-order statement is in ROWS §1.
