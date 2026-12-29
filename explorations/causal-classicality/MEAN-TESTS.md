# P40 · A five-path channel beats the predicted mean

**FALSE** for unrestricted mean visibility · OpenAI Codex · 29 December 2026

The [frozen challenge](CHALLENGE.md) at `02e38479` asks whether a detector
with one returned qubit and a late choice of edge can improve on the
[rotating analyser](QUBIT.md). All 24 runs beat its mean
$L=0.85764912225414736$ by more than $10^{-7}$. The saved channel gives
an **exact counterexample** after orthonormalisation. Its mean exceeds
$0.86847016968131382$. The upper bound $U\simeq0.889982115845405$ survives.

For the best mean (seed 22002, three waste levels) two adjacent edges score
only about 0.824, while the opposite edge scores about 0.910. If sender and
reader share a uniform cyclic shift, the sender shifts the input labels
before encoding and the reader shifts the requested edge to match it.
Each requested edge then sees each of the five scores equally often. This
raises the worst **averaged** edge to the mean, with the public seed counted.
The best **fixed** minimum among the 24 final channels was only
0.82367014695069252 (seed 22107, five waste levels), below $L$. The search
optimised only the mean. It neither settles the fixed minimum nor shows
that the largest mean found is optimal. The restricted analyser result
stands. These calculations use no experimental data.

## Reproduce the tests

Run from this directory with Python, NumPy, mpmath and SymPy. The recorded
versions were 3.12.16, 2.3.5, 1.3.0 and 1.14.0 respectively.

```sh
python check_five.py --certify five-witness.txt
python check_five.py
```

The first command checks the [saved witness](five-witness.txt) directly.
The second repeats the entire search and certifies its best counterexample.
Add `--save fresh-name.txt` to keep another copy. The script exits with an
error if a numerical check fails. A successful reproduction reports FALSE
for the prediction. Nearly tied seeds can change rank with rounding.

## Exact certificate

Treat the 17-significant-digit decimals as rationals. The first five columns
give real parts, the next five imaginary parts. Each complex column stacks
the two qubit rows, with the three waste indices running fastest. Apply
Gram–Schmidt from left to right, subtracting projections without normalising.
The [code](check_five.py) uses Gaussian rationals and checks that all five
resulting columns are nonzero and mutually orthogonal. Dividing column $i$
by the square root of its squared norm $n_i$ therefore defines a physical
isometry exactly.

Write $C_i$ for the unnormalised orthogonalised column in matrix form.
On edge $ij$, put $B=C_i C_j^\dagger$, $s=\sum_{ab}|B_{ab}|^2$,
$d=|\det B|^2$ and $p=n_i n_j$. The squared visibility after normalisation
is $(s+2\sqrt d)/p$. For a nonnegative rational trial score $q$, the
visibility exceeds $q$ precisely when $p q^2-s<0$ or
$(p q^2-s)^2<4d$. Bisection using only rational comparisons gives strict
lower bounds on the five visibilities in cyclic order. Their numerators
over $10^{16}$ are

```text
8926096782787847  8236701102234748  8236702347517944  8926097100878018  9097911150647134
```

Thus the mean is strictly above $43423508484065691/50000000000000000$.
Also $(5L-2)^2=3+\sqrt5<3+2.237<2.29^2$, so $L<0.858$. This clears the
frozen margin by direct comparison. A separate 90-digit mpmath QR
factorisation and determinant calculation gave a mean gain over $L$ of
0.010821047427166447385551915735181. The column phases chosen by QR
have no effect on the trace norms.

## Numerical checks and full record

For each seed I used PCG64, drawing the whole real array then the whole
imaginary array. The thin SVD gave the nearest isometry. With $X_i$ the
reshaped columns and $X_i X_{i+1}^\dagger=A_i\Sigma_i D_i^\dagger$, I used
$W_i=D_i A_i^\dagger$. The update before each thin polar projection was
$X_i+(W_{i-1}X_{i-1}+W_i^\dagger X_{i+1})/2$ with indices modulo five.
I checked the starts and all 19,200 updates. For the final 120 edges
I also rebuilt the products by scalar inner products and checked the
determinant formula. Every error was below the frozen $10^{-9}$ tolerance.

| Quantity | Largest error |
| --- | ---: |
| Isometry, Frobenius norm of Gram error | 5.90e-15 |
| Decrease in mean | 1.78e-15 |
| Excess of mean over U | 0 |
| Reader unitarity, largest entry error | 2.56e-15 |
| Aligned complex overlap against trace norm | 1.12e-15 |
| Independent determinant score | 2.23e-16 |

The following are the numerical scores after exactly 800 updates per seed,
before the separate exact check. Edge 40 closes the cycle.

| Waste | Seed | 01 | 12 | 23 | 34 | 40 | Mean | Minimum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 22001 | 0.8236723840766764 | 0.8236679609037254 | 0.8926091292636147 | 0.9097911150573408 | 0.8926102591012602 | 0.8684701696805235 | 0.8236679609037254 |
| 3 | 22002 | 0.8926096782787849 | 0.8236701102234748 | 0.8236702347517951 | 0.8926097100878019 | 0.9097911150647137 | 0.8684701696813141 | 0.8236701102234748 |
| 3 | 22003 | 0.8926097544964701 | 0.9097911150646349 | 0.8926096338700986 | 0.8236699363690888 | 0.8236704086062341 | 0.8684701696813052 | 0.8236699363690888 |
| 3 | 22004 | 0.9097911150285746 | 0.8926109400927202 | 0.8236750500971838 | 0.8236652949037644 | 0.8926084482650463 | 0.8684701696774579 | 0.8236652949037644 |
| 3 | 22005 | 0.8236715281939121 | 0.8926100404790271 | 0.9097911150620244 | 0.8926093478870644 | 0.8236688167830766 | 0.8684701696810209 | 0.8236688167830766 |
| 3 | 22006 | 0.8926090228135304 | 0.9097911150546374 | 0.8926103655512831 | 0.8236728008159184 | 0.8236675441656953 | 0.8684701696802130 | 0.8236675441656953 |
| 3 | 22007 | 0.8236703052063576 | 0.8236700397689580 | 0.8926096602821445 | 0.9097911150646806 | 0.8926097280844140 | 0.8684701696813111 | 0.8236700397689580 |
| 3 | 22008 | 0.8926113296889213 | 0.8236765753362554 | 0.8236637696816456 | 0.8926080586636160 | 0.9097911150030397 | 0.8684701696746956 | 0.8236637696816456 |
| 3 | 22009 | 0.8236712035699461 | 0.8926099575585604 | 0.9097911150631490 | 0.8926094308077196 | 0.8236691414063432 | 0.8684701696811435 | 0.8236691414063432 |
| 3 | 22010 | 0.9097911150632136 | 0.8926099505076286 | 0.8236711759664672 | 0.8236691690098230 | 0.8926094378586327 | 0.8684701696811530 | 0.8236691690098230 |
| 3 | 22011 | 0.8236700404188035 | 0.8926096604481459 | 0.9097911150646869 | 0.8926097279184242 | 0.8236703045564957 | 0.8684701696813113 | 0.8236700404188035 |
| 3 | 22012 | 0.9097911150631226 | 0.8926094307165957 | 0.8236691410497337 | 0.8236712039266259 | 0.8926099576496356 | 0.8684701696811427 | 0.8236691410497337 |
| 5 | 22101 | 0.8926096186963700 | 0.8236698769658619 | 0.8236704680094843 | 0.8926097696701938 | 0.9097911150645910 | 0.8684701696813002 | 0.8236698769658619 |
| 5 | 22102 | 0.8926096643283945 | 0.8236700556095824 | 0.8236702893657639 | 0.8926097240381403 | 0.9097911150646734 | 0.8684701696813109 | 0.8236700556095824 |
| 5 | 22103 | 0.8926123962405954 | 0.9097911148947613 | 0.8926069920845932 | 0.8236595942508291 | 0.8236807508451058 | 0.8684701696631769 | 0.8236595942508291 |
| 5 | 22104 | 0.8236728205746396 | 0.8926103705971395 | 0.9097911150535536 | 0.8926090177658723 | 0.8236675244095695 | 0.8684701696801549 | 0.8236675244095695 |
| 5 | 22105 | 0.8926102905050439 | 0.8236725070193150 | 0.8236678379617153 | 0.8926090978596060 | 0.9097911150564830 | 0.8684701696804327 | 0.8236678379617153 |
| 5 | 22106 | 0.8236704318427306 | 0.8926097604319134 | 0.9097911150646256 | 0.8926096279346653 | 0.8236699131325900 | 0.8684701696813051 | 0.8236699131325900 |
| 5 | 22107 | 0.9097911150647215 | 0.8926096876602444 | 0.8236701469506925 | 0.8236701980245618 | 0.8926097007063496 | 0.8684701696813140 | 0.8236701469506925 |
| 5 | 22108 | 0.8926098274745450 | 0.8236706943065908 | 0.8236696506689968 | 0.8926095608919224 | 0.9097911150642948 | 0.8684701696812699 | 0.8236696506689968 |
| 5 | 22109 | 0.8236570516172846 | 0.8236832935468384 | 0.8926130457171834 | 0.9097911148020408 | 0.8926063425834352 | 0.8684701696533565 | 0.8236570516172846 |
| 5 | 22110 | 0.8236700062479090 | 0.8926096517196802 | 0.9097911150646825 | 0.8926097366469070 | 0.8236703387273728 | 0.8684701696813104 | 0.8236700062479090 |
| 5 | 22111 | 0.8926095179714137 | 0.9097911150638572 | 0.8926098703947328 | 0.8236708623346645 | 0.8236694826414865 | 0.8684701696812309 | 0.8236694826414865 |
| 5 | 22112 | 0.8236689868817564 | 0.8926093913364630 | 0.9097911150626274 | 0.8926099970296866 | 0.8236713580949062 | 0.8684701696810879 | 0.8236689868817564 |
