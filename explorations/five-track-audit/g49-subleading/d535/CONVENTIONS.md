# D535 shared conventions (so independently derived pieces can be compared)

Everything is stripped of one common overall phase (spin/cocycle, disk normalisation). Relative signs and factors are NOT stripped.

**Operators.** J=e^{-φ/2}S (weight 1, odd), O=e^{-φ}ΔS_dot (weight 1, odd), Y_d=∂ξ e^{-2φ} (weight 1, odd).
V=cJ, Y=cY_d, W=cO. External lower states D=c∂cη (ghost 3), Y (ghost 0), μ=c e^{-φ/2}ΔbarΘ (ghost 1).
PCO (SWY A.28): X=−½e^φG + c∂ξ − ¼e^{2φ}∂η b − ¼∂(e^{2φ}ηb); the last two are written −(∂_a+2∂_A)/4 acting on η(A)e^{2φ}(a)b(a) at A=a. X·Y → +¼.
Matter/φ/spin powers: e^{q1φ}(z)e^{q2φ}(w) ~ (z−w)^{−q1q2}; after spin/twist powers the products are rational:
J–O: (z−x)^{-1}; J–Y_d: (y−z)^{-1} (corrected 2 January 2027: the first version had (z−y)^{-1}, which gives X·Y = −¼); O–Y_d: (x−y)^{-2}; J–μ, O–μ: (·)^{-1}; Y_d–Y_d: (·)^{-4}; Y_d–μ: (·)^{-1}; D carries no φ charge;
e^{2φ}(a) with J: (a−z), with O: (a−x)^2, with Y_d: (a−y)^4, with μ: (a−r), with another e^{2φ}(p): (a−p)^{-4}.

**Upper disk, outgoing-node ket frame** (α=3, t=1/(2α), ρ_U=1/6):
g_±(w)=±t + w/[α²(1∓t w)], z(q)=g_±(iρ_U q), y(q)=g_±(−iρ_U q), u=g_±(0)=±t, W at x_e=∓t, 0<q≤1.
The upper sign is the collar where the closed string approaches one boundary edge of W, the lower sign the other. The mirror half exchanges z and y with relative sign −1.
On the collars the seam PCO is X0 about u; on the fill the PCO sits on Y.
Fill path in (ζ=z−x, x): from the + collar end at q=1, out to ζ=+iR with x=−t, x jumps to +t at ζ=iR, then on to the − collar end at q=1; the mirror half closes the contour. Total ζ contour is counterclockwise. R=2/5 is the reference choice.

**Attached primitive (D503):** K=(1/4)∮dζ∫_0^{x_e}dv J(ζ+v)O(v), no c.
**Collar primitive (D531 eq 2):** K_v = Σ_± (orientation) Σ_mirror ∫_0^1 dq Ξ [z′ J(z) c(y)Y_d(y) c(x)O(x) + y′ c(z)J(z) Y_d(y) c(x)O(x)], Ξ=ξ(u)−ξ(y); orientation +1 on the + collar, −1 on the − collar; mirror sign −1.
How K_v enters relative to K (sign and factor) is one of the things to be DERIVED, not assumed.

**Lower four-open chart:** the maps, orientation, PCO assignments, common stripped sign and word definitions of D531 sections 2–3 (`geom()` in `../d531/check_raised_lower.py`): word1=[D,Y,A,μ], word2=[Y,D,A,μ], D shifted to 0, μ at infinity, A at f_A, left neck NS, right neck R, r=q/(4α²).
L4[state] denotes that functional INCLUDING the left/compact/right pieces and both ξ joins.
Signed action combination: word1 − word2.

**Numbers already on record (D531, α=3, R=2/5), for +X0 K:** word1 −0.0003285387 i, word2 −0.0072159759 i.

**House rules.** Write only inside your own subfolder. Do not commit or push. Scripts must contain assertions and each finish within about a minute. Label every claim PROVED / NUMERICAL / CONJECTURE / FALSE. Keep failed arguments under a heading "What failed". Do not tune a sign to get a cancellation: say what fixes it. Plain UK English. Do not put any AI model identifier in files.
