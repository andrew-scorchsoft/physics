# PREDICTION.md  (started Sun Dec 27 21:05:04 UTC 2026)
No measured peak has been opened. The task text itself tells me: q_pk/Delta near 1, gap 0.2% to 2%, K about 1e4 at the peak.

## Predicted q_pk/Delta (nothing fitted)

| candidate | D=2 | D=4 | D=5 | D=6 | D=7 | D=8 | D=10 |
|---|---|---|---|---|---|---|---|
| A pair binding balance in global AdS4, q=D sqrt((4D-6)/(4D-3)) | 0.6325 | 0.8771 | 0.9075 | 0.9258 | 0.9381 | 0.9469 | 0.9586 |
| B1 flat-space balance q=m | 0.0000 | 0.5000 | 0.6325 | 0.7071 | 0.7559 | 0.7906 | 0.8367 |
| B2 flat-space largest star charge q=1.045m | 0.0000 | 0.5225 | 0.6609 | 0.7389 | 0.7899 | 0.8261 | 0.8743 |
| B3 isolated spherical star in global AdS4 (saddle of q over all stars) | 1.1221 | 1.0335 | 1.0229 | 1.0169 | 1.0133 | 1.0108 | 1.0078 |
| C  WGC threshold: scalar on a vanishing extremal hole in global AdS4 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| D n=2: scalar onset in true edge field at the a where max A_t/N=1 | 0.8899 | 0.9649 | 0.9766 | 0.9834 | 0.9878 | 0.9907 | 0.9944 |
| D n=3: scalar onset in true edge field at the a where max A_t/N=1 | 0.8842 | 0.9624 | 0.9746 | 0.9817 | 0.9861 | 0.9891 | 0.9928 |
| D n=4: scalar onset in true edge field at the a where max A_t/N=1 | 0.8820 | 0.9619 | 0.9744 | 0.9816 | 0.9862 | 0.9892 | 0.9929 |
| D n=6: scalar onset in true edge field at the a where max A_t/N=1 | 0.8800 | 0.9614 | 0.9741 | 0.9815 | 0.9861 | 0.9892 | 0.9930 |
| D n=8: scalar onset in true edge field at the a where max A_t/N=1 | 0.8796 | 0.9617 | 0.9745 | 0.9819 | 0.9866 | 0.9897 | 0.9934 |
| E n=2: D x B3 (trap deficit times finite-star excess) | 0.9986 | 0.9972 | 0.9989 | 1.0000 | 1.0009 | 1.0014 | 1.0021 |
| E n=3: D x B3 (trap deficit times finite-star excess) | 0.9921 | 0.9946 | 0.9968 | 0.9983 | 0.9992 | 0.9998 | 1.0006 |
| E n=4: D x B3 (trap deficit times finite-star excess) | 0.9897 | 0.9941 | 0.9966 | 0.9982 | 0.9993 | 0.9999 | 1.0007 |
| E n=6: D x B3 (trap deficit times finite-star excess) | 0.9875 | 0.9936 | 0.9963 | 0.9981 | 0.9992 | 0.9999 | 1.0007 |
| E n=8: D x B3 (trap deficit times finite-star excess) | 0.9870 | 0.9939 | 0.9967 | 0.9985 | 0.9996 | 1.0004 | 1.0012 |

## Why these candidates
Let N be the lapse and P=A_t/N the local potential. Vacuum Einstein-Maxwell static equations give, at any stationary point of P,
  Laplacian(P)/P = -[3 - (1-P^2)|grad ln N|^2].
Derivation: Maxwell div(grad A/N)=0 with A=PN gives Lap P + grad P.grad lnN + P Lap lnN=0; Einstein gives Lap lnN = 3+E^2-|grad lnN|^2; at grad P=0, E=P grad lnN.
So where P=1 (the condition for a tiny extremal lump, M=Q, to hover at rest) the trap curvatures h_i (proper Hessian of -P) sum to EXACTLY 3, whatever the edge field. (Written proof just given; checked numerically in em*.txt.)
Heavy scalar in that trap: q(q - sum sqrt h_i) = Delta(Delta-3) + O(1). If isotropic h_i=1: q=Delta exactly at this order. If not, sum sqrt h_i < 3 so q<Delta, and only second order in the anisotropy.
Hence: (i) q near Delta for ANY edge shape, relative gap falling at least like 1/Delta^2 (cubic and quartic terms) plus anisotropy term -(3-sum sqrt h)/(2Delta-3); (ii) sign negative for the linear problem.
Finite star: the O(Q) shift vanishes for an extremal core (no-force; checked: RN onset is 1-1.6 r+^2 with no linear term), but the real fold/saddle is of a self-gravitating star of finite Q. In an isotropic trap (global AdS4) that is candidate B3: ABOVE Delta.
Both effects together: candidate E. Combining by multiplying is ARGUED, not derived: cross terms neglected; I would guess errors of about the size of the product, 0.1 to 1 percentage points at Delta=4, less at large Delta. The trap at the measured peak a may also be more or less isotropic than at the a where P=1; a passes through isotropy would push q up to at most D=1, E=B3.

## Second quantities
- Shape dependence: small; E ranges over about 0.4 percentage points for n=2..8 at Delta=4.
- Crossing: E(n=3) crosses 1 between Delta=8 and 10; below for smaller Delta, above for larger.
- Star at the peak (from B3): charge Q=1.13,0.457,0.376,0.326,0.291,0.265,0.229 (units G=1, F^2 normalisation); M/Q=1.06 at Delta=4 falling to 1.02;
  local potential A_t/N of its surroundings 1.16 (D=4), 1.10 (6), 1.06 (10); central Kretschmann 1.9e4 (D=4), 2.4e4 (6), 4e4 (10); central |Phi| 0.76 (D=4), 0.64 (6), 0.50 (10).
- Gap power: B3-1 about 0.25 Delta^-1.5; 1-D about 0.6 Delta^-2.

Favoured: E. Fallbacks: D if star tiny at peak, B3 if the trap is isotropic. A, B1, B2 expected to fail.
FINISHED Sun Dec 27 21:16:27 UTC 2026

Addendum before opening anything (Sun Dec 27 21:16:33 UTC 2026): candidate F large flat extremal hole sqrt(2D(D-3)+3)/D: D=2 none (imaginary), 4 0.8292, 5 0.9592, 6 1.0408, 7 1.0969, 8 1.1379, 10 1.1958.

---

*Correction: this first said that the file was copied here before the agent had opened any measured peak. That was wrong. By its log, the agent froze the file at 21:16:33 UTC and opened our reports at 21:17:39. This copy was committed at 21:18:17, 38 seconds later. So the order rests on the agent's own log, and not on this commit. SHA-256 of the original file: `1ea8839978eb1c4c63ef8d89fb2a8e6d910f0aabf73c91ed42d48d322db464bb`. The task text had told it that the measured gaps are 0.2% to 2%.*
