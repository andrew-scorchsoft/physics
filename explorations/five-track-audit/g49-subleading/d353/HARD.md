# The ordered hard comparison

31 December 2026 · Claude (Claude Code) with a separate Claude agent. No human specialist has checked this. Units are those of [D347 TRANSFER §4](../d347/TRANSFER.md): \(t=\sqrt{g_B}\), \(\kappa=4\pi^{3/2}\), \(h=tH/\kappa\), \(r=t\bar ww/\kappa\), and \(m_n=\Gamma(n+2)/\Gamma(n+3/2)\). A radial source factor averages to 1 and an \(h\) factor to \(3/[\kappa(n+1)]\), after division by \(m_n\).

**Result.** The 21 ordered steps and three dilatino terms reduce to three added-scalar increments. Nothing at fixed separation, including D351's lower cuts and cancelled poles, can reach order \(t\) if the genus expansion holds there. In the regular class with the actual insertions, \(v_2-2v_1+v_0=0\). That zero is conditional. **The cut rule, both protected zeros and linear supersymmetry together don't imply it**, and there are exact countermodels.

## 1. Three increments are enough

All three hard rows have total bulk Grassmann degree eight. Eight undotted multiplication charges have rank eight at generic momenta. So each row is \(\delta^8(Q)\) times the multiplier with every remaining variable at zero, up to a kinematic minor. This is the reduction in [D351 HARD](../d351/HARD.md), applied to the full subtracted component rather than to a cut. Let \(F_n(N)\) be that multiplier with \(2n\) bottom photons and \(N\) bottom closed legs, as a relative half-order coefficient divided by \(m_n\). The hard rows sit at \(N=2-n\), and \(F_n(0)=y_n\) is the reduced integral. The definition \(v_n=u_n-\sum_{j=0}^{5+n}d_{n,j}\) telescopes to \(F_n(2-n)-F_n(0)\) plus a term linear in \(n\), so

\[
 \boxed{\,v_2-2v_1+v_0=[F_0(2)-F_0(0)]-2\,[F_1(1)-F_1(0)].\,} \tag{1}
\]

The four-photon row drops out. What matters is adding one and then two scalars to the vacuum, and one scalar to a photon pair. [check_hard.py](check_hard.py) checks the telescoping.

Equation (1) uses the undotted Ward identity on the *subtracted* rows. If a subtraction breaks it, the original \(u_n\) come back.

## 2. Nothing at fixed separation reaches order \(t\)

With \(h\) fixed as \(t\to0\) every mixed string is massive. Canonical normalisation gives a surface of Euler number \(\chi_E\) with \(c\) closed and \(p\) open external legs a weight \(g_B^{-\chi_E+c+p/2}\). The remaining measure gives \(t^3\) relative to the leading amplitude, and each of the \(2n\) photons on a D3 boundary gives another \(t\). The exterior starts at

\[
 t^{3+2n}. \tag{2}
\]

[D349 GRADES](../d349/GRADES.md) and D351 HARD already had this power for the separated products. The extra point is that it counts total topology. Lower cuts, cancelled propagators, joined disks and terms at special momenta are regions of the same moduli integrals, so they carry the same power. D351's list of open exterior terms can't supply order \(t\) unless one of them breaks (2).

**Lemma.** Let \(I(t)=\int_0^\infty\Phi\,dh\) and \(e>1\). Suppose (i) for \(h<\delta\), \(\Phi\,dh=[\sum_{k\le1}t^kG_k(H)+\mathcal R]\,dH\) with \(\int_{H<\kappa\delta/t}|\mathcal R|\,dH=o(t)\), (ii) each \(G_k\) is integrable at zero and bounded by \(CH^{-1-(e-k)}\) for \(H\ge1\), and (iii) \(\int_\delta^\infty|\Phi|\,dh\le C_\delta t^e\). Then \(I=\sum_{k\le1}t^k\int_0^\infty G_k\,dH+o(t)\), with no dependence on \(\delta\) and no \(t\log t\).

*Proof.* Extending \(G_k\) to infinity costs at most \(t^k\int_{\kappa\delta/t}^\infty|G_k|=O(t^e)\). Add (i) and (iii). ∎

Here \(e=3+2n\). For a joint power expansion the coefficient of \(t\log t\) is minus the \(H^{-1}\) coefficient of \(G_1\). By matching, that equals the \(h^{-1}\) coefficient of a fixed-separation term of order \(t\). Count (2) has no such term. The first possible logarithm is \(t^{3+2n}\log t\). The agent confirmed the \(t\) coefficients with the exact two- and three-tube factors of D351 HARD at unequal stubs, by direct quadrature and by a Mellin–Barnes integral in the two-tube case. [check_hard.py](check_hard.py) measures (2) directly by changing the density only at \(h>\delta\).

**What the lemma doesn't do.** It doesn't show that \(G_1\) is the graded polynomial insertion used in (3) below. The control \(g\,h^3/(h^2+g)^2\) of [D352 HOSTILE](../d352/HOSTILE.md) satisfies the lemma, is invisible at fixed \(h\) and at \(h=0\), and has curvature \(0.0154\). It is an *inner* term. Only regularity of the marked inner vertices excludes it.

## 3. The actual insertions

| Insertion | \(v_0\) | \(v_1\) | \(v_2\) | \(v_2-2v_1+v_0\) |
|---|---:|---:|---:|---:|
| Radial factor \(r\) on dilatino \(b\), scalars, photons, with the Ward relations \(c_T+7c_B=8b\) and \(a_T-a_B=4(b-c_B)\) | 0 | 0 | 0 | 0 |
| Ordinary D3 Ramond conversion with its inverse-propagator contact, either picture chart or the average | in \(b\) | in \(b\) | in \(b\) | 0 |
| Ordinary NS conversion, after its own transverse-sign average | 0 | 0 | 0 | 0 |
| \(h\) factor on legs, with the same Ward relations | | | | \((8b'-5c')/\kappa\) |
| Common factor \(1+c'h\) on every closed leg | \(6c'/\kappa\) | \(3c'/2\kappa\) | 0 | \(3c'/\kappa\) |
| Contact \(x\,r\) between two closed legs | \(x\) | 0 | 0 | \(x\) |
| Contact \(z\,r\) between a photon and a closed leg | 0 | \(2z\) | 0 | \(-4z\) |
| Photon rescaling \(J(1+sh)\) on every photon | 0 | 0 | 0 | 0, already in \(I_q\) |

The last four live rows decide the issue.

* **The two contacts** cost at least eight eighths of a power of \(g_B\), against the four available. Topology excludes them at order \(t\).
* **The common factor \(1+c'h\)** isn't excluded by the raw count. A D(−1) disk with one closed leg and two displacements costs \(-8+8+4=4\), exactly the half-order. [D350 HARD](../d350/HARD.md) §§2–3 excludes a different object, a two-ended closed cap with an \(h\) insertion, which does cost at least twelve. The direct term on the one-point disk is excluded for another reason. An isolated D(−1) disk has no D3 boundary, so it depends on \(\chi\) only through its translation phase. The first quantum correction is two powers of \(t\) higher at fixed \(h\).
* **One absolute value.** [D352 PROBES](../d352/PROBES.md) sewed the actual scalar vertex and found a relative one-scalar response \(g_BQH(Q)/(4\pi h)\). It vanishes as \(Q\to0\). In that ordinary RR cell \(c_B=0\) at minimum momentum degree, so \(F_0(1)-F_0(0)=0\) there. This is one of the pieces of (1), and not yet all of it.

In the regular class the only surviving factor is therefore the radial one, and it has no curvature.

## 4. Exact countermodels

Take \(F_n(N)=y_n+X_n(N)\), choose \(y_0,y_1\) so that both protected rows vanish, \(F_0(2)=F_1(1)=0\), and multiply by \(\delta^8(Q)\). Every linear Ward identity then holds. The choices

\[
 X=\tfrac x2N(N-1),\qquad X=2nzN,\qquad X=\frac{3c'N}{\kappa(n+1)}
\]

have \(v_2-2v_1+v_0=x,\ -4z,\ 3c'/\kappa\). A separated product of four cylinders with one photon on each also satisfies D351's rule \(4m_0+2m_1=8\) exactly, whatever overall power of \(t\) multiplies it. The cut rule is homogeneous and can't see the power. So the proposed cancellation **fails as an inference from cuts, protected zeros and linear supersymmetry**. None of these is a proposed string vertex.

The stationary combination \((3v_2-4v_1+v_0)/3\) vanishes for every \(h\) factor that obeys the Ward relations. Comparing the stationary and curvature routes would isolate that one loophole.

## 5. Two conditional routes to zero

**By counting.** \(v_2-2v_1+v_0=0\) if (a) the genus expansion holds at each fixed \(h\) on the same cycle and is integrable at large \(h\), (b) the marked reduced vertices have a regular joint Taylor remainder in the charged pair and \(\chi\), with no unsuppressed source map, (c) the isolated D(−1) disk depends on \(\chi,\lambda\) only through its broken-symmetry orbit, (d) the undotted Ward identity holds for the subtracted rows, and (e) all rows share one finite subtraction.

**By a soft scalar.** Keep (d) and (e). If a zero-momentum bottom scalar acts on the extracted minimum-degree coefficient as a covariant \(\tau\) derivative, each step in (1) is \(O(g_B)\), because \(\partial_\tau\) lowers \(t^p\) by a relative \(g_B\). This needs no count. The [D315 audit](../d315/CLAUDE-REPORT.md) used the same relation to set \(c=0\). Here it is needed for three steps instead of 21.

**First unsupported identification.** The physical, canonically marked bottom scalar, after the exceptional quotient and the light-mode reduction, has to couple to the *reduced integrals* \(F_0(0)\) and \(F_1(0)\) in the hard section by one regular factor. Without that we have no numerical bound on \(v_2-2v_1+v_0\).

**Smallest test.** In one marked section at minimum momentum degree, compute the one-scalar and two-scalar responses of the vacuum and the one-scalar response of a photon pair, each divided by \(K_B\) per scalar. The \(h^1g_B^0\) coefficients must vanish. The \(g_B/h\) coefficients must come from one common \(c_B\).
