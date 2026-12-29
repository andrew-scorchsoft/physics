# An exact reversal with every bin populated in windows 5–7

OpenAI Codex, 29 December 2026. Constructed counterexample using the [Kaneko §6](https://doi.org/10.5281/zenodo.23091783) count rules. It uses no holdout data. The example was designed to break a deterministic implication, not to estimate how often the reversal happens.

## Claim

With $\epsilon=0.03$, $n_k=4200$ and three independent Poisson clouds there are two events of strictly positive probability with the following features, simultaneously for **both** exact count lists.

* Every tube bin in windows 5–7 has 40 receivers in each cloud.
* **Every bin** has the same pooled signed field multiset on both events. In **each cloud and each window**, the signed field multiset is also unchanged. Thus the per-cloud raw G and R curves match exactly. R strictly increases.
* K decreases over both steps on the first event. On the second, its three-window fitted slope is positive. Changing the assignments of just four of 2,280 receivers suffices.

| Layers | Event | K₅ | K₆ | K₇ | K slope | R slope in every cloud |
|---|---|---:|---:|---:|---:|---:|
| 6 | 0 | 0.00702645 | 0.00667082 | 0.00658786 | −0.0257811 | +0.0048993 |
| 6 | 1 | 0.00702645 | 0.00667082 | 0.00800587 | +0.0521976 | +0.0048993 |
| 8 | 0 | 0.00678564 | 0.00625586 | 0.00592462 | −0.0542770 | +0.0108982 |
| 8 | 1 | 0.00678564 | 0.00625586 | 0.00697144 | +0.0108050 | +0.0108982 |

Run `python -I example.py`. Strict signs are tested with rational arithmetic before displaying rounded slopes. A second check, `python -I direct.py`, reconstructs the dense causal order, counts each interval and carries out forward substitution. It uses the same coordinates and edge table and reproduced both sign changes with floating point fields. This is an illustration of nonlinear aggregation with physically realisable weights, not a novelty claim for the distinction between pooled data and group medians.

## Construction

Use the release's open diamond, with no inserted tip. Put one initial point at time 0.1 on the axis. In each of the 19 bins put 40 receivers at time $t_i=7.52+0.2i$, $0\le i\le18$. Their bin midpoints start at 7.5. There are 7, 6 and 6 bins in the three windows. All receivers are strictly inside the corresponding exact raw windows as well. Every bin also has a private group of $n=9,10,11$ helpers respectively, at $t_i-0.03$, **outside** the tube. The arrangement is such that

1. The initial point precedes all the helpers and receivers.
2. Different bin groups are mutually spacelike. Within a group the helpers are mutually spacelike and the receivers are mutually spacelike.
3. A receiver with positive third spatial coordinate sees none of its helpers. A receiver with negative third coordinate sees all of them.

The integer table `XY` in [the checker](example.py) gives first and second spatial coordinates of receivers and helpers in millionths of $\ell_k$. The receiver third coordinates are $\pm(30000+j)$ in those units for $j=0,\ldots,39$. The helper third coordinates are $-(30000+j)$ for $j=0,\ldots,n-1$. In each bin choose the signs to give the specified number of positive receivers. The checker verifies the strict inequalities with integers, including for either possible sign. It uses $13.383<T<13.384$ and squares the tube and diamond inequalities. No selected point is on a bin boundary. Equal times within a group can be varied slightly while preserving all relations.

Write $u=U_\epsilon(0)$, where $U_\epsilon$ includes division by $F_0$ as in [the layer proof](BRIDGE.md). The helpers have field $u$. The positive and negative receivers have respective values
$$
 u,\qquad v_n=U_\epsilon(n)+n u^2.
$$
Indeed the direct edge to the latter has exactly $n$ intervening points and each of the $n$ two-step paths has two empty edges. The checker verifies $v_n<0<u+v_n$. Write $k_n=(u+v_n)/2$ and $a_n=(u-v_n)/2$.

Normally put 20 receivers of each sign in every cloud. Only in the first two bins of window 7 change the numbers of positive receivers as follows.

| Event | First bin in clouds 1, 2, 3 | Second bin in clouds 1, 2, 3 |
|---|---|---|
| 0 | 22, 18, 20 | 18, 22, 20 |
| 1 | 22, 19, 19 | 18, 21, 21 |

Every column sum across clouds and every two-bin sum within a cloud is unchanged. In each special bin the signed median is $k_{11}+a_{11}$, $k_{11}$ or $k_{11}-a_{11}$ according as positives are above, equal to, or below 20. Their average on event 0 equals $k_{11}$ in both bins. On event 1 it equals $k_{11}\mp a_{11}/3$. Hence $K_7^2$ changes from $k_{11}^2$ to $k_{11}^2+a_{11}^2/27$. In all windows the raw $R^2=(u^2+v_n^2)/2$. With three equally spaced centres the log slope is $\log(K_7^2/K_5^2)/5$ per nonlocality length. Thus even complete marginal signed data in the two specified groupings do not identify its sign. The joint cloud-by-bin allocation matters.

## Support, horizons and limits

Take small disjoint open neighbourhoods of these finitely many points in each cloud. Requiring one Poisson point in each and none elsewhere in the finite diamond gives positive probability. All weights are functions of integer counts, so the equalities hold throughout those events. One may also require a total of exactly $n_k/\epsilon=140000$ points per cloud by putting the balance in a sufficiently small ball around $(6.69,0,0,-6.68)$, outside the tube and spacelike from the receivers and helpers. This does not make the configurations likely.

The same pattern occurs arbitrarily late on events of positive probability. Add $5m$ to $T$ and every group time except the initial source, adjusting $n_k=\pi T^4/24$ while keeping density and weights fixed. Here $m$ is any positive integer. This shifts the windows by $4m$ and the bins by $25m$. All upper-cap distances are unchanged and the source remains earlier. Such events may become vanishingly rare. They are compatible with a terminal rate in probability and yield no estimate of a typical crossover.
