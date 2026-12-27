# D96 · Check of the Jacobi transfer

**Verdict.** I found no defect in the kick for a unit initial angular separation and zero initial relative velocity. The proof also gives the stated signed transfer for general fixed data. I checked the argument against the G30 metric and field equations and took the uniform bounds and choice of geodesic in [the detector proof](detproof.md) as inputs. This check does not re-establish the long-time existence estimates.

## Sign and normalisation

Write $h=\dot v$ and $\mathcal F=2m/r-1$. The normalised radial velocity is $U=(h,-Bh-1/(2Dh),0,0)$. The angular unit axis is parallel, since differentiating its $1/r$ factor cancels $\Gamma^\vartheta_{r\vartheta}=1/r$. I computed the Christoffel symbols and the angular curvature directly on a great circle. Before using any field equation, $-R^\vartheta{}_{U\vartheta U}=-\Gamma^r_{UU}/r=\ddot r/r$. Substitution of $(\log D)_r$, $(rB)_r$ and $\mathcal F_v=2\mu_v/r$ from G30 gives
$$
 K_\perp=\frac{q-1-\mathcal F}{2r^2}
 -\frac{h^2\theta^2+\tau^2/(4D^2h^2)}{2r^2}.
$$
This cancels $D_v$ without a smallness assumption. Setting the scalar derivatives to zero, $q=q_0$ and $\mathcal F=(r-b)^2$ returns $(r-b)/r$. The script `tide_check.py` verifies both routes and the static sign in SymPy. The concentrated term compresses the angular separation.

## Limits and fixed readings

On the common interval, the detector proof gives $\int G=C_\epsilon\in[c_-,c_+]$, $\int (r-b)^2G=O(\epsilon)$, $|s-s_*|\lesssim |r-b|$ and $|s_*-s_0|=O_e(\sqrt\epsilon)$. In particular
$$
 \int (t-s_0)^2G(t)\,dt=O_e(\epsilon),\qquad
 \int(|r(t)-b|+|t-s_0|)G(t)\,dt=O_e(\sqrt\epsilon).
$$
The retarded hyperbolic sine kernel is Lipschitz on the whole square, including the diagonal. The derivative kernel has a step. If $s$ and $s_0$ are separated by $d>0$, any mass put on the wrong side of that step lies at least $d$ from $s_0$. Its total is at most $O_e(\epsilon/d^2)$ by the second moment, or $O_e(\sqrt\epsilon/d)$ by the first. The smooth part costs $O_e(\sqrt\epsilon)$. These estimates justify the stated errors even using the coefficient over the **whole** window. No derivative limit at the centre follows. The fixed entry and future margins place $s_0$ in the interior, so a sufficiently small fixed spacing is available.

For either radius, the Wronskian $r\dot J-\dot r J$ is constant on each smooth piece. The integral representation keeps this constant across the comparison jump as well. Uniform positivity of both radii, the $O_e(\epsilon)$ entry speed error and the position estimate control the integral and its derivative. Every error for Jacobi data scales with $|j|+|v|$. Since $\Delta\dot r_c=-b C_\epsilon$, the derivative jump is exactly $-C_\epsilon J_c(s_0)$. The factor $J_c(s_0)$ does not depend on $C_\epsilon$ because the comparison radius up to $s_0$ is $b+y_0$. For $(j,v)=(1,0)$ it is at least $b/(b+e)$, so the drop is uniformly bounded away from zero by taking the spacing small first and then $\epsilon$ small. For general data the sign changes with the signed separation. Indeed, putting $R=b+e$ and $I_0=\int_0^{s_0}(b+y_0)^{-2}dt$, fixed data $v=\dot r_c(0)j/R-j/(R^2 I_0)$ kill the leading impulse. The radial comparison follows by variation of constants with $\|K_r-1\|_1=O(\epsilon)$ and a bounded free propagator on the fixed window.

## Optional sharper bound

The comparison equation on **each** side is $\ddot r_c=r_c-b$. Hence $|\ddot J_c|=|(r_c-b)J_c/r_c|\lesssim_e (|j|+|v|)|s-s_0|$. Combining this with the second-moment step estimate above gives
$$
 \dot J(s_0+\delta)-\dot J(s_0-\delta)
 =-C_\epsilon J_c(s_0)+
 O_e\big((|j|+|v|)(\delta^2+\sqrt\epsilon+\epsilon/\delta^2)\big).
$$
Thus a spacing $\delta=\epsilon^{1/4}$ would even give $O_e(\sqrt\epsilon)$ error for bounded data. The fixed-spacing conclusion already follows from the original weaker bound. Use a separate symbol for the reading spacing to distinguish it from the G30 delay constant. The decrease applies to the specified positive separation example. No assumption of a limiting impulse strength, no finite-body estimate and no post-window memory claim are needed.
