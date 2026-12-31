# The ordered hard comparison

31 December 2026 · Claude (Claude Code) with a separate Claude agent. No human specialist has checked this. Units are those of [D347 TRANSFER §4](../d347/TRANSFER.md): \(t=\sqrt{g_B}\), \(\kappa=4\pi^{3/2}\), \(h=tH/\kappa\), \(r=t\bar ww/\kappa\), and \(m_n=\Gamma(n+2)/\Gamma(n+3/2)\). A radial source factor averages to 1 and an \(h\) factor to \(3/[\kappa(n+1)]\), after division by \(m_n\).

**Result.** The mismatch is one number, the hard rows minus the reduced integral, and the 21 ordered steps only say where it sits. Nothing at fixed separation, including D351's lower cuts and cancelled poles, can reach order \(t\) if the genus expansion holds there. In the regular class with the actual insertions, \(v_2-2v_1+v_0=0\). That zero is conditional. **The cut rule, both protected zeros and linear supersymmetry together don't imply it**, and there are exact countermodels.

## 1. What the mismatch is

Let \(F_n(N)\) be the relative half-order coefficient, divided by \(m_n\), that multiplies \(\delta^8(Q)\) with \(2n\) photon legs and \(N\) closed legs, at zero supervariables. Undotted supersymmetry relates every degree-eight component with the same legs, so the three hard rows are \(F_0(2)\), \(F_1(1)\) and \(F_2(0)\), and the eight-dilatino rows are \(F_n(8)\). Let \(y_n\) be the reduced integral of [D347 TRANSFER](../d347/TRANSFER.md). The definitions there are

\[
 F_n(N+1)-F_n(N)=c+d_{n,j}\quad(N=2-n+j),\qquad F_n(8)=y_n+8b+u_n,\qquad v_n=u_n-\sum_{j=0}^{5+n}d_{n,j}.
\]

The sum telescopes to \(v_n=F_n(2-n)-y_n-8b+(6+n)c\). The last two terms are linear in \(n\), so

\[
 \boxed{\,v_2-2v_1+v_0=[F_0(2)-y_0]-2[F_1(1)-y_1]+[F_2(0)-y_2].\,} \tag{1}
\]

The first two rows are protected and vanish. So (1) is just the four-photon coefficient minus the local answer \(y_2-2y_1+y_0\). The steps are bookkeeping. They help to find an error, but can't by themselves show there isn't one.

**A claim we withdrew.** The first version of this page set \(F_n(0)=y_n\). That removed the third bracket and seemed to reduce everything to three scalar increments. The hostile reader showed this is **FALSE**. \(F_2(0)\) is the physical four-photon row and \(y_2\) is a reduced integral, and identifying them assumes what was to be shown. It also contradicts the table in §3. There \(v_2=0\) for ordinary radial insertions, which means \(F_2(0)-y_2=8(b-c)\). A term \(x\,\delta^8(Q)\sum[ij]^2[kl]^2\) in the four-photon row alone obeys supersymmetry and shifts (1) by \(x\).

## 2. Nothing at fixed separation reaches order \(t\)

With \(h\) fixed as \(t\to0\) every mixed string is massive. Canonical normalisation gives a surface of Euler number \(\chi_E\) with \(c\) closed and \(p\) open external legs a weight \(g_B^{-\chi_E+c+p/2}\). The remaining measure gives \(t^3\) relative to the leading amplitude, and each of the \(2n\) photons on a D3 boundary gives another \(t\). The exterior starts at

\[
 t^{3+2n}. \tag{2}
\]

[D349 GRADES](../d349/GRADES.md) already has this power for any regular separated coefficient, counting all connected topologies. D351 HARD has it for products of cylinders. Here we only apply it to D351's open list. At generic momenta, and where the moduli integrals converge, lower cuts, cancelled propagators and joined disks are regions of the same integrals, so they carry the same power. None of them can supply order \(t\). Terms supported only at special momenta are left out, not bounded.

**Lemma.** Let \(I(t)=\int_0^\infty\Phi\,dh\) and \(e>1\). Suppose (i) for \(h<\delta\), \(\Phi\,dh=[\sum_{k\le1}t^kG_k(H)+\mathcal R]\,dH\) with \(\int_{H<\kappa\delta/t}|\mathcal R|\,dH=o(t)\), (ii) each \(G_k\) is integrable at zero and bounded by \(CH^{-1-(e-k)}\) for \(H\ge1\), and (iii) \(\int_\delta^\infty|\Phi|\,dh\le C_\delta t^e\). Then \(I=\sum_{k\le1}t^k\int_0^\infty G_k\,dH+o(t)\), with no dependence on \(\delta\) and no \(t\log t\).

*Proof.* Extending \(G_k\) to infinity costs at most \(t^k\int_{\kappa\delta/t}^\infty|G_k|=O(t^e)\). Add (i) and (iii). ∎

Here \(e=3+2n\), and the sum over \(k\) is finite. This count assumes integrable coefficients at large \(h\). It also doesn't justify exchanging the zero-momentum limit of a spectator with the integral.

**Logarithms are a separate assumption.** Within a joint expansion in pure powers there is no \(t\log t\) at this order. But an inner density with a defect \(Bh\log h\) also obeys (2), and [D352 THRESHOLD](../d352/THRESHOLD.md) shows that it gives a curvature of order \(t\log t\). Our first draft said (2) alone excluded this. That was FALSE.

[check_hard.py](check_hard.py) changes the leading density only at \(h>\delta\) and recovers the powers 3, 5 and 7. That tests the scaling of the inner Gaussian, not a string exterior. It also fits the order-\(t\) coefficients for the position-space form of D351 HARD's two-tube factor at unequal stubs, and shows the logarithmic control.

**What the lemma doesn't do.** It doesn't show that \(G_1\) is the graded polynomial insertion used in §3 below. The control \(g\,h^3/(h^2+g)^2\) of [D352 HOSTILE](../d352/HOSTILE.md) satisfies the lemma, is invisible at fixed \(h\) and at \(h=0\), and has curvature \(0.0154\) in D352's units, where \(h=tH\) (\(0.0056\) in ours). It is an *inner* term. Only regularity of the marked inner vertices excludes it.

## 3. The actual insertions

Entries are \(v_n\) from the definitions in §1. The Ward relations at eight bulk legs are \(c_T+7c_B=8b\) and \(a_T-a_B=4(b-c_B)\), and the same for the \(h\) factors \(b',c'\).

| Insertion | \(v_0\) | \(v_1\) | \(v_2\) | \(v_2-2v_1+v_0\) |
|---|---:|---:|---:|---:|
| Radial factor \(r\) on dilatinos, scalars and photons | 0 | 0 | 0 | 0 |
| Ordinary D3 Ramond conversion with its inverse-propagator contact, either picture chart or the average (a shift of \(b\)) | 0 | 0 | 0 | 0 |
| Ordinary NS conversion, after its own transverse-sign average | 0 | 0 | 0 | 0 |
| Photon rescaling \(J(1+sh)\) on every photon (already in \(I_q\)) | 0 | 0 | 0 | 0 |
| \(h\) factors on the legs | \((24b'-18c')/\kappa\) | \((12b'-\tfrac{21}2c')/\kappa\) | \(8(b'-c')/\kappa\) | \((8b'-5c')/\kappa\) |
| Common factor \(1+c'h\) on every closed leg | \(6c'/\kappa\) | \(3c'/(2\kappa)\) | 0 | \(3c'/\kappa\) |
| Contact \(x\,r\) between two closed legs | \(x\) | 0 | 0 | \(x\) |
| Contact \(z\,r\) between a photon and a closed leg | 0 | \(2z\) | 0 | \(-4z\) |
| Term \(x\) in the four-photon row only | 0 | 0 | \(x\) | \(x\) |

The last five rows decide the issue.

* **The two contacts** cost at least eight eighths of a power of \(g_B\), against the four available, once the negative vacuum weights are absent as in [D349 GRADES](../d349/GRADES.md).
* **The \(h\) factors** aren't excluded by the raw count. An isolated D(−1) disk with one closed leg and two displacements costs \(-8+8+4=4\), exactly the half-order. It is excluded because that disk has no D3 boundary and so depends on \(\chi\) only through its translation phase, as [D315 QUANTUM §3](../d315/QUANTUM.md) noted. The square of that phase costs the same but carries two extra momenta, so it is above minimum degree. [D350 HARD](../d350/HARD.md) §§2–3 excludes a different object, a two-ended closed cap with an \(h\) insertion. It says itself that this doesn't cover an absolute marked map.
* **The four-photon term.** A regular connected vertex of this kind costs too much. A different finite subtraction in that one row isn't excluded by any count or symmetry used here.
* **One absolute value.** [D352 PROBES](../d352/PROBES.md) sewed the actual scalar vertex and found a relative one-scalar response \(g_BQH(Q)/(4\pi h)\). In our units that is \(c_B=\tfrac{\sqrt\pi}2QH(Q)\). It vanishes as \(Q\to0\), so this cell adds nothing to \(c_B\) at minimum momentum degree. It is one separated ordinary component, not the full marked amplitude.

## 4. Exact countermodels

Choose \(y_0\) and \(y_1\) so that both protected rows vanish and multiply by \(\delta^8(Q)\). Every linear Ward identity then holds, and each of the last four rows of the table keeps its value of \(v_2-2v_1+v_0\). So the proposed cancellation **fails as an inference from cuts, protected zeros and linear supersymmetry**. The contacts have no closed-channel residue, so the cut rule holds trivially for them. None of these models is a proposed string vertex. A separated product of four cylinders with one photon on each also obeys D351's rule \(4m_0+2m_1=8\) exactly. That rule can't see the overall power of \(t\), and so only the count (2) removes such a term.

The stationary combination \((3v_2-4v_1+v_0)/3\) of TRANSFER §4 vanishes for any \(h\) factor that obeys the Ward relations, but not for the contacts or the four-photon term. Comparing the two routes would find a bad \(h\) factor if the other three are absent, but only once the absolute \(p_2\) and the radial \(c\) of TRANSFER are known. Neither is.

## 5. Conditional routes to zero

**Regular class.** \(v_2-2v_1+v_0=0\) if

1. the genus expansion holds at each fixed \(h\) on the same cycle, and is integrable at large \(h\);
2. the marked reduced vertices have a regular joint Taylor remainder in the charged pair and \(\chi\), with no \(h\log h\) term and no unsuppressed source map;
3. the isolated D(−1) disk depends on \(\chi\) and \(\lambda\) only through its broken-symmetry orbit;
4. the undotted Ward identity holds for the subtracted rows at minimum momentum degree;
5. the hard rows and the reduced integral use one finite subtraction, including the four-photon row;
6. the negative-weight vacuum terms vanish or cancel, as in D349;
7. the added scalars can be continued to zero momentum coefficient by coefficient.

Conditions 2, 4 and 5 carry most of the weight. With them this restates the D315 local result \(e_n=8b-(6+n)c\), which is linear in \(n\). What is added here is the reason the exterior and the actual insertions don't spoil it, not an independent proof.

**A soft scalar.** Suppose a zero-momentum bottom scalar acts on each physical row as a covariant \(\tau\) derivative. That derivative lowers \(t^p\) by a relative \(g_B\), so \(c+d_{n,j}=0\) for all 21 steps. Then \(v_n=u_n+(6+n)c\) and the mismatch is \(u_2-2u_1+u_0\), which still needs the eight-dilatino rows to match the reduced integral.

**First unsupported identification.** The finite part of the hard rows has to be the finite part of the reduced integral, with one regular source factor through \(h\sim\sqrt{g_B}\). No calculation shows it. Without it we have no numerical bound on \(v_2-2v_1+v_0\).

**Smallest test.** By (1), compute the four-photon row \(F_2(0)\) at order \(\sqrt{g_B}\) and subtract \(y_2-2y_1+y_0\) taken from the same subtraction. If the protected rows aren't assumed in that subtraction, compute \(F_0(2)\) and \(F_1(1)\) too. The eight-dilatino rows look easier, but they give only \(u_2-2u_1+u_0\). That decides the question on the soft-scalar route. It misses both contacts and the four-photon term.

A partial test is the \(h^1g_B^0\) coefficient of the one-dilatino and one-scalar responses in the marked section. At minimum momentum degree condition 3 requires both to vanish. A non-zero value would refute condition 3. Zero wouldn't exclude the contacts or the four-photon term.
