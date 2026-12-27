# Charged boson stars of arXiv:2209.07978: reproducing the curves, and why e = 0.45 stops

> **Refereed since, 27 December 2026.** [The referee](referee/REPORT.md) confirmed the main results and corrected the throat radius at e = 0.46 to 11.249 (not 11.063) and at e = 0.455 to 8.608. It also found that the 13/6 limit only holds for a weak enough self-interaction. The text below is as first written.

Blind run. I read only the paper's LaTeX and figure files. I did not read anything under `explorations/charge-limit` or the repository's history.
All results are NUMERICAL unless labelled. Nothing here is a proof, and no fresh agent has refereed it.

## Short answer

Lambda = -1/6, alpha = 0.1, nodeless stars, mu = eta = 1 (paper's units, AdS radius sqrt(18) = 4.2426).

| e | how the family that starts at psi(0) = 0 ends |
|---|---|
| 0.4 | Inward spiral. psi(0) grows without limit, Omega -> 1.2145163224, M -> 0.5013468442, Q_N -> 3.540568062. No throat (N_min stays near 0.46-0.50) |
| 0.45 | psi(0) turns back at 1.74028, then falls to 0.59971 while an endless throat forms: N_min -> 0 at x = 7.3477534321, lapse at the centre -> 0, M and Q_N finite |
| 0.5 | psi(0) turns back at 1.38197, then the star grows without limit: M, Q_N, Omega -> infinity, M ~ Omega^3, Q_N ~ Omega^2, psi(0) -> 0.6970. No throat at finite radius |
| 1 | Same as 0.5, with psi(0) -> 0.29905 |

**Why the paper's e = 0.45 curve stops (ARGUED).** The plotted points sit on a grid of 0.01 in psi(0), so psi(0) looks like the stepping parameter. psi(0) cannot exceed 1.7403. The last segment of their curve jumps from (Omega, psi0) = (1.5528, 1.71) to (1.7522, 1.72). On our curve psi0 = 1.72 has two solutions, Omega = 1.5670 on the way up and 1.7521 on the way back. So their last point is already on the returning branch, and stepping psi(0) upwards cannot follow it. The curve carries on to Omega = 4.4996. For e = 0.5 their last point is psi0 = 1.38 (Omega 1.8441, ours 1.8443); the next grid value, 1.39, is above the maximum, 1.38197. The authors do not say how they stepped, so this is an inference from the plotted points.

## 1. Reproducing the paper

I read the curves out of the vector figures (psi(0), Q_N and the condensate for alpha = 0.1).

| curve | psi(0) against Omega | Q_N against Omega | psi_+ against -Phi |
|---|---|---|---|
| 0.25 | 7e-5 | disagrees after the peak | 4e-4 |
| 0.4 | 6e-5 | 1.3e-4 median, disagrees after the peak | 7e-4 |
| 0.45 | 7e-5 | 8e-5 | 1.4e-3 |
| 0.5 | 7e-5 | 7e-5 | 2e-3 |
| 1 | 8e-5 | 9e-5 | 7e-4 |

Numbers are median distance as a fraction of the axis length, which is about the plotting resolution. The largest distances are at the first plotted points, below where our tables start, and at the end of e = 0.25, past where our table stops. The linear limit Omega = sqrt(2) also matches.

**One real disagreement.** For e = 0.25 and 0.4, past the maximum of Q_N, the plotted Q_N differs from ours by up to about 9%, while psi(0), Omega and psi_+ at the same points agree. At e = 0.4, psi(0) = 3.16: paper 3.071, ours 3.210. Our value agrees between shooting and collocation (3.2101), and our curves satisfy the first law dM = alpha Omega dQ_N to about 3e-4. I do not know the cause. It does not affect e = 0.45 or 0.5.

**Conventions that are unclear or look like slips**
- The Q_N formula gives a negative number for omega - eV > 0. The figures plot it positive. I use Q_N > 0 and Q_e = e Q_N.
- The rescaling is written x = r/mu. The equations need x = mu r.
- sigma -> 1 at infinity and V(0) = 0, so omega is the central value and Omega = omega - e Phi is the gauge-invariant one.
- Mass: m -> M + Lambda x^3/6 - alpha Q_e^2/(2x). M is in units with 4 pi G = alpha.

## 2. Tables along each family

"Lapse at centre" is sigma(0), with sigma(infinity) = 1 and N(0) = 1. N_min = 1 at x = 0 means N rises all the way from the centre and has no interior minimum. That holds for the whole e = 1 family.

e=0.4 main family
| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |
|---|---|---|---|---|---|---|---|---|
| 0.13000 | 1.411364 | 1.40006 | 0.0282483 | 0.0162953 | 0.115342 | 1 | 0 | 0.99 |
| 1.13089 | 1.308058 | 0.852002 | 1.14014 | 0.536411 | 3.93873 | 0.8584 | 1.4372 | 0.5832 |
| 2.80179 | 1.201188 | 0.504385 | 1.74201 | 0.49353 | 3.47927 | 0.4945 | 0.624166 | 0.0958 |
| 4.03235 | 1.216188 | 0.520898 | 1.73822 | 0.507837 | 3.59404 | 0.4962 | 0.0649806 | 0.01572 |
| 5.05389 | 1.214399 | 0.522397 | 1.73001 | 0.500051 | 3.5299 | 0.4822 | 0.00739781 | 0.002214 |
| 5.94197 | 1.214514 | 0.521596 | 1.73229 | 0.501517 | 3.54197 | 0.4747 | 0.000838398 | 0.0002911 |
| 6.73378 | 1.214519 | 0.521738 | 1.73195 | 0.501332 | 3.54045 | 0.4705 | 9.41624e-05 | 3.685e-05 |
| 7.45420 | 1.214516 | 0.521722 | 1.73199 | 0.501347 | 3.54057 | 0.4678 | 1.05213e-05 | 4.544e-06 |
| 8.11886 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4659 | 1.17163e-06 | 5.5e-07 |
| 8.73858 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4646 | 1.30153e-07 | 6.568e-08 |
| 9.32113 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4636 | 1.44316e-08 | 7.762e-09 |
| 9.87231 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4628 | 1.59785e-09 | 9.096e-10 |
| 10.39659 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4621 | 1.76702e-10 | 1.059e-10 |
| 10.89747 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4616 | 1.95218e-11 | 1.226e-11 |
| 11.37776 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4612 | 2.15493e-12 | 1.412e-12 |
| 11.83977 | 1.214516 | 0.521723 | 1.73198 | 0.501347 | 3.54057 | 0.4608 | 2.37705e-13 | 1.621e-13 |
e=0.4 second family
| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |
|---|---|---|---|---|---|---|---|---|
| 12.12464 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 9.072e-15 |
| 11.69459 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 7.164e-14 |
| 11.06561 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 1.29e-12 |
| 10.46333 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 1.773e-11 |
| 9.82708 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 2.417e-10 |
| 9.08040 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 4.23e-09 |
| 8.34976 | 1.412571 | 0.0311766 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 5.627e-08 |
| 7.55725 | 1.412571 | 0.031177 | 3.45349 | 1.52309 | 11.5246 | 0.1201 | 1.47212 | 7.349e-07 |
| 6.68498 | 1.412557 | 0.031175 | 3.45346 | 1.52301 | 11.524 | 0.1201 | 1.47204 | 9.352e-06 |
| 5.59978 | 1.412461 | 0.0310835 | 3.45344 | 1.5223 | 11.519 | 0.12 | 1.47129 | 0.0001461 |
| 4.44605 | 1.415354 | 0.031456 | 3.45975 | 1.54009 | 11.6448 | 0.1222 | 1.48818 | 0.001676 |
| 2.90156 | 1.408153 | 0.0513716 | 3.39195 | 1.52089 | 11.5105 | 0.1322 | 1.49408 | 0.02419 |
| 1.54929 | 2.277923 | 0.000271205 | 5.69413 | 9.15209 | 52.2189 | 0.0002734 | 3.68243 | 0.0006803 |
| 1.54087 | 2.287727 | 1.35101e-09 | 5.71932 | 9.2803 | 52.7806 | 1.341e-11 | 3.69139 | 3.399e-09 |
e=0.45
| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |
|---|---|---|---|---|---|---|---|---|
| 0.12905 | 1.413431 | 1.39931 | 0.0313807 | 0.0161219 | 0.114031 | 1 | 0 | 0.9901 |
| 0.28936 | 1.410583 | 1.34305 | 0.15007 | 0.0761654 | 0.539269 | 1 | 0 | 0.9528 |
| 0.69677 | 1.401154 | 1.09003 | 0.691381 | 0.333109 | 2.36761 | 0.9851 | 0.989483 | 0.783 |
| 1.02124 | 1.402463 | 0.856996 | 1.21215 | 0.563706 | 4.01398 | 0.894 | 1.4577 | 0.6231 |
| 1.41469 | 1.435420 | 0.574078 | 1.91409 | 0.890348 | 6.32153 | 0.7302 | 1.68167 | 0.4282 |
| 1.62962 | 1.494296 | 0.404832 | 2.42103 | 1.19138 | 8.37893 | 0.6115 | 1.81735 | 0.3192 |
| 1.71251 | 1.556053 | 0.314484 | 2.75904 | 1.46409 | 10.1674 | 0.5415 | 1.94696 | 0.2681 |
| 1.74002 | 1.634451 | 0.245419 | 3.08674 | 1.81493 | 12.3667 | 0.4834 | 2.11568 | 0.2338 |
| 1.73312 | 1.704139 | 0.204098 | 3.33342 | 2.14768 | 14.3598 | 0.4451 | 2.26698 | 0.2146 |
| 1.69978 | 1.808086 | 0.160489 | 3.66133 | 2.69286 | 17.4635 | 0.3995 | 2.49077 | 0.1938 |
| 1.65349 | 1.913353 | 0.129042 | 3.96514 | 3.31287 | 20.7946 | 0.3608 | 2.71325 | 0.1767 |
| 1.56053 | 2.095818 | 0.0916748 | 4.45365 | 4.56736 | 27.0481 | 0.3036 | 3.08844 | 0.1503 |
| 1.42664 | 2.331677 | 0.0615854 | 5.04465 | 6.56138 | 36.0464 | 0.2406 | 3.55589 | 0.1184 |
| 1.14957 | 2.768767 | 0.0319055 | 6.08192 | 11.5028 | 55.3749 | 0.1457 | 4.37844 | 0.06672 |
| 0.82471 | 3.358145 | 0.0123637 | 7.43507 | 21.0889 | 86.5743 | 0.05773 | 5.41932 | 0.02247 |
| 0.66606 | 3.897902 | 0.00317581 | 8.65495 | 33.2964 | 120.163 | 0.01434 | 6.33544 | 0.004991 |
| 0.61338 | 4.287256 | 0.000387424 | 9.52638 | 44.4407 | 147.373 | 0.001509 | 6.98837 | 0.0005614 |
| 0.60346 | 4.425055 | 4.96197e-05 | 9.83334 | 48.8976 | 157.604 | 0.0001499 | 7.22032 | 7.021e-05 |
e=0.45 deep (quad)
| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |
|---|---|---|---|---|---|---|---|---|
| 0.60227 | 4.446591 | 2.54749e-05 | 9.88126 | 49.6194 | 159.231 | 6.971e-05 | 7.25683 | 3.592e-05 |
| 0.60103 | 4.470756 | 7.73858e-06 | 9.935 | 50.4375 | 161.066 | 1.749e-05 | 7.29798 | 1.087e-05 |
| 0.59996 | 4.493925 | 3.15002e-07 | 9.9865 | 51.2301 | 162.834 | 4.018e-07 | 7.33782 | 4.409e-07 |
| 0.59976 | 4.498555 | 1.10614e-08 | 9.99679 | 51.3895 | 163.189 | 7.419e-09 | 7.3459 | 1.547e-08 |
| 0.59972 | 4.499382 | 5.11376e-10 | 9.99863 | 51.418 | 163.252 | 1.871e-10 | 7.34735 | 7.151e-10 |
| 0.59971 | 4.499558 | 2.33821e-11 | 9.99902 | 51.424 | 163.265 | 4.626e-12 | 7.34767 | 3.27e-11 |
| 0.59971 | 4.499598 | 6.02889e-13 | 9.99911 | 51.4254 | 163.269 | 5.736e-14 | 7.34774 | 8.431e-13 |
| 0.59971 | 4.499604 | 2.64782e-14 | 9.99912 | 51.4256 | 163.269 | 1.347e-15 | 7.34775 | 3.703e-14 |
| 0.59971 | 4.499605 | 1.20455e-15 | 9.99912 | 51.4257 | 163.269 | 3.296e-17 | 7.34775 | 1.684e-15 |
| 0.59971 | 4.499605 | 3.78225e-17 | 9.99912 | 51.4257 | 163.269 | 5.169e-19 | 7.34775 | 5.289e-17 |
| 0.59971 | 4.499605 | 1.0818e-18 | 9.99912 | 51.4257 | 163.269 | 7.246e-21 | 7.34775 | 1.513e-18 |
| 0.59971 | 4.499605 | 6.09525e-20 | 9.99912 | 51.4257 | 163.269 | 2.293e-22 | 7.34775 | 8.523e-20 |
e=0.5
| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |
|---|---|---|---|---|---|---|---|---|
| 0.12907 | 1.415706 | 1.39823 | 0.0349521 | 0.0161947 | 0.114454 | 1 | 0 | 0.9901 |
| 0.64532 | 1.451634 | 1.09624 | 0.710783 | 0.325104 | 2.27123 | 0.9938 | 0.831824 | 0.803 |
| 1.08955 | 1.543984 | 0.713084 | 1.6618 | 0.795038 | 5.41804 | 0.8619 | 1.65195 | 0.5671 |
| 1.33409 | 1.708494 | 0.441508 | 2.53397 | 1.42355 | 9.28826 | 0.7206 | 2.0443 | 0.4104 |
| 1.38194 | 1.891728 | 0.305259 | 3.17294 | 2.17444 | 13.4577 | 0.6373 | 2.40169 | 0.3378 |
| 1.31280 | 2.212914 | 0.191635 | 4.04256 | 3.85075 | 21.609 | 0.5538 | 3.00562 | 0.2708 |
| 0.98776 | 2.970241 | 0.0994486 | 5.74158 | 10.2503 | 46.1209 | 0.4519 | 4.37226 | 0.1713 |
| 0.63047 | 4.130817 | 0.0578642 | 8.14591 | 28.7139 | 97.6723 | 0.3846 | 6.33578 | 0.08578 |
| 0.50612 | 6.115060 | 0.0303179 | 12.1695 | 94.3032 | 224.138 | 0.3965 | 9.55559 | 0.03603 |
| 0.69407 | 9.834548 | 0.0115733 | 19.6459 | 393.289 | 592.387 | 0.6219 | 15.5142 | 0.01275 |
| 0.77469 | 16.412832 | 0.00336189 | 32.8189 | 1828.77 | 1663.77 | 1 | 1.19455 | 0.00422 |
| 0.68730 | 24.127329 | 0.00157034 | 48.2515 | 5809.7 | 3604.29 | 2.829 | 38.2791 | 0.001965 |
| 0.68965 | 50.791873 | 0.000396638 | 101.583 | 54201.7 | 15999.4 | 12.01 | 80.6606 | 0.0004692 |
| 0.71443 | 74.509530 | 0.000185517 | 149.019 | 171106 | 34438.9 | 25.68 | 118.344 | 0.0002235 |
| 0.69738 | 127.013282 | 6.60636e-05 | 254.026 | 847575 | 100089 | 74.35 | 201.753 | 8.034e-05 |
| 0.69432 | 264.298132 | 1.65251e-05 | 528.596 | 7.63683e+06 | 433414 | 321.5 | 419.836 | 1.986e-05 |
| 0.69917 | 349.564329 | 9.66175e-06 | 699.129 | 1.7669e+07 | 758179 | 562.2 | 555.283 | 1.163e-05 |
| 0.69705 | 3828.362905 | 9.96426e-08 | 7656.73 | 2.32097e+10 | 9.09386e+07 | 6.742e+04 | 6081.39 | 1.203e-07 |
| 0.69679 | 7031.761935 | 3.12174e-08 | 14063.5 | 1.43821e+11 | 3.06797e+08 | 2.274e+05 | 11170 | 3.766e-08 |
| 0.69712 | 13021.259561 | 9.62225e-09 | 26042.5 | 9.1325e+11 | 1.05203e+09 | 7.799e+05 | 20684.4 | 1.161e-08 |
| 0.69698 | 23257.015422 | 3.17809e-09 | 46514 | 5.20347e+12 | 3.35606e+09 | 2.488e+06 | 36944 | 3.835e-09 |
| 0.69698 | 48022.711948 | 7.95829e-10 | 96045.4 | 4.58111e+13 | 1.43092e+10 | not recorded | - | 9.602e-10 |
e=1
| psi(0) | Omega | omega (V(0)=0) | -Phi | M | Q_N | N_min | x at N_min | lapse at centre |
|---|---|---|---|---|---|---|---|---|
| 0.06487 | 1.423820 | 1.40587 | 0.0179545 | 0.00419829 | 0.0295858 | 1 | 0 | 0.9975 |
| 0.33865 | 1.771269 | 1.15728 | 0.613987 | 0.192167 | 1.20238 | 1 | 0 | 0.9229 |
| 0.38317 | 3.569952 | 0.710773 | 2.85918 | 2.99902 | 11.3148 | 1 | 0 | 0.7604 |
| 0.27710 | 12.981282 | 0.562345 | 12.4189 | 155.569 | 177.731 | 1 | 0 | 0.5667 |
| 0.30536 | 32.320967 | 0.454155 | 31.8668 | 2404.44 | 1113.71 | 1 | 0 | 0.4584 |
| 0.29744 | 121.724535 | 0.330621 | 121.394 | 128449 | 15826.4 | 1 | 0 | 0.3362 |
| 0.29927 | 333.526840 | 0.261991 | 333.265 | 2.64234e+06 | 118834 | 1 | 0 | 0.2659 |
| 0.29900 | 1151.867739 | 0.196073 | 1151.67 | 1.08844e+08 | 1.4174e+06 | 1 | 0 | 0.1992 |
| 0.29903 | 3074.197325 | 0.156036 | 3074.04 | 2.06915e+09 | 1.0096e+07 | 1 | 0 | 0.1585 |
| 0.29907 | 6875.799264 | 0.129344 | 6875.67 | 2.31508e+10 | 5.05049e+07 | 1 | 0 | 0.1314 |
| 0.29904 | 21732.243461 | 0.0989259 | 21732.1 | 7.30987e+11 | 5.04541e+08 | 1 | 0 | 0.1005 |
| 0.29905 | 58435.527028 | 0.0785657 | 58435.4 | 1.42111e+13 | 3.64789e+09 | 1 | 0 | 0.07979 |
| 0.29905 | 167405.352816 | 0.0614811 | 167405 | 3.34121e+14 | 2.99382e+10 | 1 | 0 | 0.06244 |
| 0.29905 | 657313.866574 | 0.044705 | 657314 | 2.02262e+16 | 4.61565e+11 | 1 | 0 | 0.0454 |

## 3. The throat at e = 0.45

Limits as N_min -> 0, reached down to N_min = 2.3e-22:

| quantity | limit |
|---|---|
| throat radius | 7.3477534321(1), or 1.7319 AdS radii |
| psi(0) | 0.5997112014 |
| Omega | 4.499605501 |
| M | 51.425686 |
| Q_N | 163.269095 |

How: three routes, each extrapolated in N_min with a power 0.4181 (derived in section 5, not fitted): the position of N_min; the radius from M; the radius from Q_N, using the extremal relations. All agree to 1e-10. The radius is close to sqrt(3) AdS radii (7.348469) but differs by 7e-4, far more than the error, so it is not that number.

Outside, against extremal Reissner-Nordstrom-AdS of radius x_h (M = x_h(1 + x_h^2/9), alpha Q_e^2 = x_h^2(1 + x_h^2/6)), for the star with N_min = 8.7e-14:

| x | N star | N black hole | relative difference |
|---|---|---|---|
| 7.3992 | 0.000923088 | 0.000922503 | 6e-4 |
| 7.9967 | 0.13222874 | 0.13222242 | 5e-5 |
| 14.569 | 8.2757905 | 8.2757693 | 3e-6 |
| 79.913 | 354.578695 | 354.578688 | 2e-8 |

M and Q_N separately give the same horizon radius to 1e-15 at the last point. Omega equals e Q_e/x_h to 9 figures. So the outside becomes the bald extremal black hole, and the scalar outside goes to zero. Inside, the star keeps a finite scalar: psi rises from 0.600 at the centre to about 0.82 near x = 4.6-5, then falls into the throat.

## 4. Checks

- Shooting in proper distance (extrapolation integrator) in double, 80-bit and 128-bit precision. They agree on N_min to about 9 figures at N_min = 1.0e-3, 1.5e-4 and 3.0e-5.
- A second integrator (8-stage implicit Gauss-Legendre, 128-bit) at N_min = 7.4e-9, 2.2e-11 and 8.7e-14: same N_min to 11 or more figures, same radius to 16. It shares the equations and the starting series with the first.
- An independent method: collocation (scipy `solve_bvp`, double) on the paper's own radial equations. It passes both psi(0) maxima and agrees to 5 to 7 figures at e = 0.45 up to Q_N = 80 (N_min = 0.0714), and at e = 0.5 up to Q_N = 46. It ran out of mesh beyond that, so the deep throat rests on the shooting codes only.
- The unused Einstein equation holds to about 1e-28 in 128-bit runs. In 80-bit runs the residual was 1e-15 to 1e-13.

## 5. The scalar in the throat

It decays without oscillating. Measured at e = 0.45: psi ~ exp(-0.4456 l) in proper length l, or psi ~ (lapse)^(-0.7513).

On AdS2 x S2 of radius x_h the linear scalar goes as (lapse)^(-1/2 +- nu), with
nu^2 = 1/4 + (1 - A^2)/k^2, k^2 = (1 + x_h^2/3)/x_h^2, A^2 = e^2 (1 + x_h^2/6)/(alpha (1 + x_h^2/3)).
At x_h = 7.34775 this gives nu^2 = 0.06299, nu = 0.25098, so the exponents are -0.7510 and -0.2490. The star follows the steeper one, -0.7510.

nu^2 > 0 means the throat is above the oscillation threshold. That threshold is at x = 6.005 for e = 0.45, so the throat sits outside it.

**Why the steep one (ARGUED).** The scalar outside must match a fixed mix of the two modes. Over a long throat the slow mode would swamp that mix, so the slow mode must be tuned away inside, which fixes the radius. This predicts, with no fitted number:

| scaling with N_min | predicted | measured (N_min = 1e-15 to 1e-21) |
|---|---|---|
| lapse at centre | 0.8329 | 0.8329-0.8330 |
| psi_+ | 0.6255 | 0.6251-0.6256 |
| x_h - x_min | 0.4181 | 0.4174-0.4189 (above N_min = 1e-17) |

## 6. Extra findings

- **e = 0.4 has a second, separate nodeless family** that does not connect to psi(0) = 0. One end is a spiral (Omega 1.412571, M 1.52309, Q_N 11.5246). The other is an endless throat at x_h = 3.69139067, Omega = 2.28773, Q_N = 52.7806. There nu = 0.622, and the predicted scalings (0.7228, 0.8110) match the measured ones (0.7228, 0.8109).
- **The switch.** Following the family from psi(0) = 0: spiral at e = 0.41 and 0.415; throat at 0.42, 0.43, 0.44, 0.45 and 0.455. So the endings swap between 0.415 and 0.42.
- **Throat radius against e** (80-bit, N_min about 1e-7 to 1e-9, not extrapolated):

| e | x at N_min | radius where nu = 0 |
|---|---|---|
| 0.42 | 4.538 | 2.909 |
| 0.43 | 5.126 | 3.537 |
| 0.44 | 5.956 | 4.436 |
| 0.45 | 7.348 | 6.005 |
| 0.455 | 8.597 | 7.480 |
| 0.46 | 11.063 | 10.590 |

- At e = 0.464 the run stopped at N_min = 1.8e-5, x = 15.6, unfinished. At e = 0.47 the star was growing without limit (N_min bottoms out at 0.0121 near Omega = 15 and has risen to 0.035 by Omega = 41, x = 68).
- **CONJECTURE:** the throat radius goes to infinity at e^2/alpha = 13/6 (e = 0.4655), where nu = 0 for an infinitely large throat, and above that the star grows without limit. The radii above are consistent with it. I did not test closer.
- **What the growing stars look like inside (e = 0.5, 1).** The middle region settles to a scaling geometry with constant psi: at e = 0.5, psi = 0.445 and lapse ~ x^2.910. Solving the algebraic fixed-point equations gives psi = 0.4449, z = 2.9098. The lapse at the centre falls as size^-(z-1): measured 1.909 at e = 0.5 (predicted 1.910) and 0.233 at e = 1 (predicted 0.233). M/Omega^3 -> 0.41365 and Q_N/Omega^2 -> 6.205 at e = 0.5. N at the shell minimum grows as 0.0328 x^2/18, so it never reaches zero.

## 7. What failed or is unchecked

- My first e = 0.4 runs at large central frequency were wrong: the starting series was used outside its range, and they showed a false tiny throat at x = 0.085. The constraint check exposed it (residual about 1e3 instead of 1e-14). I fixed the starting radius and reran. The bad files are kept with names starting `BAD_`, except the e = 0.25 one, which I overwrote. The e = 0.45, 0.5 and 1 runs were not affected (residuals 1e-15 or so).
- 80-bit runs stop resolving the e = 0.45 throat below about N_min = 1e-9. 128-bit runs reach about 1e-22.
- Collocation did not reach the throat (section 4).
- The second e = 0.4 family and the other values of e were checked with the shooting codes only, not by collocation.
- I followed the families from psi(0) = 0, plus the one extra at e = 0.4. I did not search for all other separate families.
- I did no stability analysis and no literature search, so I make no claim about whether any of this is already known.

## Files

In `code/`: final solver `star3.cpp`, second integrator `star2.cpp`, `bvp.py` (collocation), `cmp.py` (paper comparison), `rh.py` (radius and exponents), `ext.py` (black-hole comparison), `lif.py` (scaling geometry), `t45.q` (128-bit throat run). The paper's own files aren't copied here.
