# Charged AdS stars: is the 32/3 "numerical coincidence" exact? (27 December 2026)

> **Corrected after refereeing, 27 December 2026.** [The referee](referee/REPORT.md) got the same numbers with its own code, and the same heavy-limit equations. Four things below were wrong or unfair:
>
> 1. **1112.3979 does have the comparison.** It defines the balance charge and gives the merger charge beside it (1.259 against 1 at Δ = 2, squared). So in AdS4 the two were known to differ in 2011. It doesn't discuss the gap.
> 2. **What the balance charge is.** At 32/3, the lightest mode has the same energy per unit of charge as a small extremal black hole. It isn't where two particles in the lightest mode stop pulling on each other. That is 64/9.
> 3. **The 2011 authors left the question open.** They say themselves that the two numbers might only be very close. So this answers their question and doesn't correct them.
> 4. **Two charges were mixed up in the side findings.** Near the merger, the charge at the far end of the branch stays near 0.31, and the largest charge on it reaches 0.438. Neither runs away.
>
> 2007.15017 already described the merger as a "vanishing saddle point", so the saddle picture is theirs.


## Answer
Near miss, not exact. NUMERICAL: in global AdS5 with a massless scalar the two star branches merge at e_c^2 = 10.5313088627(1), not 32/3 = 10.6666667 (1.27% low in e^2, 0.64% low in e).
32/3 is exactly the balance charge, e_b^2 = Delta^2 (d-2)/(d-1) with d=4, Delta=4. KNOWN (1003.3232; general d in 2402.04552 eq. 14).
The value itself was already in print to 4-5 figures (1301.2452, 2013), in other units and with no comparison to 32/3.

## The passage (1112.4447, Dias, Figueras, Minwalla, Mitra, Monteiro, Santos; end of the introduction)
"The results of this paper appear to throw up a numerical coincidence for which we do not have an explanation. The value e^2=32/3 appears to be special for two different reasons. First it marks the smallest value of the scalar charge for which one can construct arbitrarily small hairy black hole solutions. Second it appears, within numerical accuracy, to mark the dividing line for solitonic solutions. [...] If these two different sharp changes do indeed occur at the same value of e^2, this coincidence requires an explanation that we do not yet have. Of course it is entirely possible that the solitonic shift in Chandrashekhar limit does not occur at e^2=32/3 but at a value that is coincidentally so near to this value that our numerics are unable to tell the two numbers apart."

## Who has what (sources opened)
| Paper | Has | Lacks |
|---|---|---|
| 1301.2452 Brihaye, Hartmann, Tojiev | AdS5 e_cr^2 = 1.3575, 2.3696, 2.6529 for m^2=-3,0,1; fit 2.4+m^2/3 | any comparison with 32/3 or the balance charge |
| 1112.3979 Gentle, Rangamani, Withers | AdS4 q_c^2 = 1.259 (Delta=2), 0.57 (Delta=1); merger picture; the balance charge | any remark on the gap, or other masses |
| 2007.15017 Liu, Lu, Pang | AdS4 Delta=2, q_c^2 = 1.2609, "vanishing saddle point" | same; 0.15% above mine and 1112.3979 |
| 1606.00830 Arias, Mas, Serantes | States for AdS4 massless that the bounds merge "in the upper limit e -> e_sr" and that for e >= e_sr the branches "fuse". e_sr^2 = 9/2 (AdS4), 32/3 (AdS5). Plots only e=2 and e=5 | a measured merger. Mine: 5.0213484, so FALSE as stated by 5.6% in charge |
| 2101.01203 Dias, Masachs | Box in flat space: e_c = 1.8545(5), e_S = 2.221, so no coincidence there | AdS |
| 1209.2378 Hu, Liu, Pando Zayas | AdS4, mL=10, two critical charges, figures only | values in the text |
| 2402.04552 Ishii, Nakayama | e_b in all d, small-star energy; links star to WGC | merger |
| 2611.37809 Le | heavy limit of AdS4 stars as Newtonian cloud, no-force charge, 1/(mL) corrections | merger, near-balance strong-field regime |
| 2612.08194 Orlando, Petri | small stars, binding energy and WGC | merger |
Search: INSPIRE citers of 1112.4447 (145), 1112.3979 (59), 1301.2452 (24), 1003.3232 (120), 1209.2378 (15), 1112.6315 (15): all titles read; full text of about 80 searched by keyword. Web searches, arXiv listing, Zenodo and GitHub (nothing relevant). Citers of 1709.07880 (146): titles listed, a filtered list read, seven likely ones searched by keyword, nothing on star mergers. 1103.4152 is a double-beta-decay paper: wrong number in the brief.

## Method
Equations derived from (1/8piG)[(R+d(d-1))/2 - F^2/4 - |Dphi|^2 - m^2 phi^2]. For given (phi0, B0=eA/N at centre, e^2) let F be the growing part of the scalar at infinity. Stars are F=0. Merger = saddle of that level set: F = dF/dphi0 = dF/dB0 = 0, with negative Hessian determinant. Tracing the curves just either side (10.530, 10.532) shows the main branch switch from ending at finite charge to unbounded.
1. Outward 8th-order shooting, long double, exact second derivatives, Newton. 2. Chebyshev collocation boundary-value solver, e^2 as an unknown. Agreement: 4e-10 (AdS5, 4), 1e-12 (AdS4, 2), 7e-9 (AdS5, 15), 6e-8 (AdS4, 10); AdS4, 15 only 3e-5 because collocation wasn't converged.
Published tests: see MINE.md. 1301.2452's numbers need e^2 = (40/9) theirs. That factor fits three values to 3e-4, but its printed action gives 80/9: probably 8piG meant.

## Table: see MINE.md. Main values of e_c/e_b
AdS4: 1.122034 (2), 1.056340 (3), 1.033534 (4), 1.016930 (6), 1.007823 (10), 1.004529 (15), 1.001963 (30).
AdS5: 1.024826 (2.25), 1.002627 (3), 0.993635 (4), 0.990574 (6), 0.992083 (10), 0.994044 (15), 0.997486 (40). Crosses 1 at Delta = 3.18367; lowest 0.990568 at 6.146.

## Side findings on 1112.4447
- Its closest run, e=3.245, has e^2=10.5300, just below the true merger. At e^2=10.60, still below 32/3, I find the main branch unbounded.
- The charge does not diverge logarithmically at the merger. The paper called a finite value "unlikely sounding", but allowed it. At the merger the largest charge on the branch is q~ = 0.438446.

## Heavy limit
ARGUED (formal expansion, no rigorous proof). At e = e_b with mass m, the leading equations are those of extremal charged dust: N = 1/U, spatial metric U^{2/(d-2)} dx^2, any density allowed. The kinetic term, trap and charge defect are all 1/Delta smaller, in a star of size Delta^{-1/2}. Evaluating the action on this family and varying U gives, with s=d-2, X = r sqrt(Delta), e = e_b(1+c/Delta), k = d+2c:
  lap U = -Phi^2 U^{(s+2)/s}
  lap Phi + [k U^{2/s} + L U^{(s+2)/s}] Phi = 0
  lap L + 2d U^{2/s-1} + (2k/s) Phi^2 U^{2/s-1} + ((s+2)/s) L Phi^2 U^{2/s} = 0
No parameter but k. NUMERICAL: its saddle gives c = -0.106322629 (AdS5), +0.051356997 (AdS4).
Extrapolating the full equations independently gives -0.10632265 and +0.05135698. Next term (fit): +0.2140/Delta^2, +0.2006/Delta^2.
So ratio -> 1 as 1 + c/Delta. The merger star is NOT a Newtonian cloud: the central clock rate tends to 0.1686 (AdS5) and 0.1110 (AdS4) of its value outside the star.

## What it explains
The closeness is partly explained: balance makes stars of every depth equal in energy, so only 1/Delta effects decide the merger. Not explained: why c is as small as 0.1, or its sign. Closeness at Delta=4 also gets help from terms of opposite sign. Closeness is not general: AdS4 massless is 5.6% off.
32/3 plays no other exact role found: not a planar limit (that threshold is e^2=3, KNOWN), not the zero of two-particle binding in AdS5 (64/9 at Delta=4, from KNOWN formula).

## Localised source (1709.07880)
The dust balance is local, so it should hold in any smooth surroundings: for heavy scalars a localised-source critical charge should also tend to the weak gravity charge, with a 1/Delta correction whose size and sign depend on the surroundings. That makes values either side of 1 unsurprising. It doesn't predict 0.982 to 1.002: the global AdS4 star is 12% high at Delta=2, so c from this problem can't be carried over. Nor does it support or refute their claim of an exact match at finite Delta.

## Comparison with earlier agent (opened after MINE.md)
All their ratios agree to every digit given (4 to 6 figures), including 10.53, the crossing near 3.2 and c about +0.05, -0.11. No mismatch. They also gave the dust idea first; the reduced equations and values of c are added here.

## New, as far as this search found
No earlier example of: the comparison showing the 32/3 match fails; the 1606.00830 correction; e_c/e_b against Delta; the reduced heavy equations and c. Not refereed. No specialist has checked it.

## Leaves open
- A closed form or sign argument for c, and its dependence on dimension.
- Does the localised-source problem have the same 1/Delta law, and with what coefficient?
