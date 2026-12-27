# MINE: final numbers, written before looking at the earlier agent's files
Units: action (1/8piG)[ (R+d(d-1))/2 - F^2/4 - |Dphi|^2 - m^2|phi|^2 ], AdS radius 1, Delta(Delta-d)=m^2. Balance charge e_b^2 = Delta^2 (d-2)/(d-1).
Conversions: 1112.4447 same units. 1112.3979: e^2=2q^2 (balance q=Delta/2). 1301.2452: e^2 = e_theirs^2*40/9 fits all three values to 3e-4; its printed action with gamma=16piG gives twice that.
Merger = saddle point of the level set F(phi0,B0;e^2)=0 (F = growing-mode coefficient; B0=eA/N at centre): F=F_phi=F_B=0, Hessian det<0.
Method 1: outward 8th-order shooting, long double, exact second-order jets, Newton on 3 equations. Method 2: Chebyshev collocation BVP in z=1/sqrt(1+r^2).
Agreement: 4e-10 (AdS5 Delta=4), 1e-12 (AdS4 Delta=2), <=1e-8 where converged up to AdS5 Delta=15; AdS4 Delta=10 6e-8, Delta=15 3e-5 (N=56 not converged).

AdS5 massless: e_c^2 = 10.5313088627(1), against 32/3 = 10.6666667. Ratio e_c/e_b=0.99363485; e_c^2 ratio 0.98731021. NOT exact. At merger: q~=0.438446, m=0.774677, lapse at centre 0.120825.
| d+1 | Delta | e_c^2 | e_c/e_b | Delta(e_c/e_b-1) | central lapse |
|---|---|---|---|---|---|
| 4 | 2 | 2.517921892 | 1.12203429 | 0.2440686 | 0.07483 |
| 4 | 3 | 5.021348384 | 1.05634047 | 0.1690214 | 0.08846 |
| 4 | 4 | 8.545536143 | 1.03353375 | 0.1341350 | 0.09401 |
| 4 | 5 | 13.077794858 | 1.02285072 | 0.1142536 | 0.09713 |
| 4 | 6 | 18.614654570 | 1.01693042 | 0.1015825 | 0.09919 |
| 4 | 8 | 32.696670567 | 1.01082687 | 0.0866149 | 0.10184 |
| 4 | 10 | 50.785342794 | 1.00782283 | 0.0782283 | 0.10351 |
| 4 | 12 | 72.877946993 | 1.00607838 | 0.0729406 | 0.10466 |
| 4 | 15 | 113.521283639 | 1.00452878 | 0.0679318 | 0.10586 |
| 4 | 20 | 201.266703229 | 1.00316176 | 0.0632352 | 0.10710 |
| 4 | 30 | 451.768288521 | 1.00196284 | 0.0588852 | 0.10838 |
| 4 | 38 | 724.173920339 | 1.00150435 | 0.0571654 | 0.10892 |
| 5 | 2.25 | 3.544657497 | 1.02482627 | 0.0558591 | 0.09615 |
| 5 | 2.5 | 4.287955994 | 1.01445031 | 0.0361258 | 0.10234 |
| 5 | 3 | 6.031563685 | 1.00262686 | 0.0078806 | 0.11077 |
| 5 | 3.5 | 8.113425103 | 0.99673498 | -0.0114276 | 0.11650 |
| 5 | 4 | 10.531308863 | 0.99363485 | -0.0254606 | 0.12083 |
| 5 | 5 | 16.371817304 | 0.99111505 | -0.0444248 | 0.12722 |
| 5 | 6 | 23.549673979 | 0.99057378 | -0.0565573 | 0.13192 |
| 5 | 8 | 41.912727493 | 0.99112540 | -0.0709968 | 0.13862 |
| 5 | 10 | 65.615214577 | 0.99208277 | -0.0791723 | 0.14326 |
| 5 | 12 | 94.654775823 | 0.99296891 | -0.0843731 | 0.14667 |
| 5 | 15 | 148.218454953 | 0.99404378 | -0.0893433 | 0.15038 |
| 5 | 20 | 264.164466037 | 0.99529732 | -0.0940537 | 0.15440 |
| 5 | 30 | 596.067520192 | 0.99671755 | -0.0984736 | 0.15878 |
| 5 | 38 | 957.594520350 | 0.99736210 | -0.1002404 | 0.16073 |
| 5 | 40 | 1061.309936122 | 0.99748587 | -0.1005651 | 0.16110 |

AdS5 ratio crosses 1 at Delta=3.183666, minimum 0.990568 at Delta=6.146. AdS4 ratio >1 for all Delta computed (1 to 38).
Checks: 1112.3979 q_c^2: mine 1.258961 (theirs 1.259), Delta=1: 0.56808 (theirs 0.57). 2007.15017: 1.2609 (0.15% off mine). 1301.2452: mine 1.35710,2.36954,2.65261 (theirs 1.3575,2.3696,2.6529).
Heavy limit: reduced equations on extremal Majumdar-Papapetrou background give e_c/e_b = 1 + c/Delta + c2/Delta^2...
 c(AdS5) = -0.106322628975, c(AdS4) = +0.051356996577 ; fits to full numbers: -0.10632265, +0.05135698 ; c2 (fit) 0.21401, 0.20059. Central lapse in limit 0.168606 (AdS5), 0.111005 (AdS4).
