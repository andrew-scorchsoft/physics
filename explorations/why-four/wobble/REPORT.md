# Does the area of a ball's edge wobble on a random web, and is four dimensions special?

**Verdict: just units.** If you count N points and convert the count into an edge area, the scatter in that area goes as
R^(D/2 - 2). It's independent of size only in D = 4. But that happens because area (length^(D-2)) is the square root of
spacetime volume (length^D) when D = 4, and the square root of N is the Poisson scatter. Any other quantity picks out its
own dimension in the same way. Other fair definitions of "the area fluctuates" pick a different dimension or none. On a
flat web the ball's edge doesn't move at all: what varies is our estimate of it.

This was worked out from the question alone. No repo notes were read and no literature search was done. No sources were opened, so
results marked KNOWN are from memory. Nobody else has checked this.

Units: density rho = 1/l^D, so l is the web's spacing. Diamond volume V = 2 B R^D / D and edge area
A = (D-1) B R^(D-2), where B is the volume of the unit ball in D-1 dimensions.

## 1. The definitions, and what each one gives

"Special D" is where the wobble doesn't depend on R.

| # | What is held fixed, and how area is read | Wobble in A | Power of R | Special D | Label |
|---|---|---|---|---|---|
| 0 | The ball itself; area from the background geometry | 0 | none | none | PROVED (trivial) |
| 1 | N points in the diamond; volume varies | (D-2)/D * A / sqrt(rho V) | D/2 - 2 | **4** | PROVED below, simulated |
| 2 | R fixed; area estimated from N | same to leading order | D/2 - 2 | **4** | PROVED, same algebra |
| 3 | R fixed; how far the edge can shrink before a point drops out | (D-1)(D-2) l^D / (2 R^2) | -2 in every D | none | leading order derived; gap simulated |
| 4 | Points counted in a tube around the edge, width of order l | c l^((D-2)/2) sqrt(A) | (D-2)/2 | 2 | PROVED (Poisson count) |
| 5 | Linked pairs straddling the edge and its horizon ("molecules") | about sqrt(A) | 0.55 +- 0.02 in D = 3, expected 1/2 | 2 | NUMERICAL (D = 3) |
| 6 | Maximal points of the diamond (their mean grows like A) | expected sqrt(A) | expected (D-2)/2; see caveat | 2 | CONJECTURE |
| 7 | Radius from the longest chain | A * sd(L)/L | D - 3 + b, with b = 0.35, 0.26, 0.20 for D = 2, 3, 4 | between 2 and 3 | NUMERICAL |
| 8 | Discrete (Benincasa-Dowker) action, whose mean should go as A | bigger than A itself | fits 1.3, 2.5, 3.7 for D = 2, 3, 4, still falling with size | none in 2 to 4 | NUMERICAL |
| 9 | N fixed, but the ball's shape is free | of order A | D - 2 | 2 | argument: one number can't fix a shape |
| 10 | Each l-sized patch of edge moves in or out by l, independently | (D-2) sqrt(A) l^(D/2) / R | D/2 - 2 | **4** | algebra, given the assumption |

In D = 4, definition 1 gives sd(A) = **sqrt(6 pi) l^2 = 4.34 l^2**, at every size.
In D = 2 the edge is two points, so definitions 1 to 3 give exactly zero.

**Proof for 1.** Grow a ball until its diamond holds N Poisson points. Then rho V follows the Gamma(N) law exactly. With
A = a V^s and s = (D-2)/D, Var A = a^2 rho^(-2s) [G(N+2s)/G(N) - (G(N+s)/G(N))^2], where G is the Gamma function. For large N this
tends to a^2 rho^(-2s) s^2 N^(2s-1), which is constant only if s = 1/2, so D = 4. There a = sqrt(24 pi), which gives sqrt(6 pi) l^2. QED.
This is the statistics textbook fact that the square root of a Poisson count has the same variance (1/4) whatever its mean (KNOWN).

**Why 10 agrees with 1.** The diamond holds about (R/l)^2 times as many cells as the edge has patches, because the edge is
two dimensions smaller than spacetime. Averaging a jitter of l over the patches then matches averaging a jitter of R over
all the points. For a surface c dimensions smaller than spacetime, 1 gives D = 2c and 10 gives D = c + 2. They agree only at c = 2.
So 10 isn't independent support: it's square-root counting again, with the size of the jitter put in by hand.
It also leaves out the extra area from the crinkles, which scatters as sqrt(A) and would swamp it.

### Simulations

- **Definition 1**, points in a growing ball, D = 4: N = 100, 1,000, 10,000 and 100,000 give 4.46, 4.61, 4.46 and 4.61, each +- 0.18.
  Together they sit 2 sigma high, so N = 1,000 was repeated with 8,000 fresh webs: 4.334 +- 0.034 against the exact 4.341.
  In D = 3 the wobble falls from 0.75 to 0.28 between N = 100 and 40,000, matching the formula. In D = 2 it's zero.
- **Definition 7**, D = 4, up to 31,000 points: sd(A) grows from 20 to 98 l^2 as R goes from 2 to 11 l. Same webs, very different answer from 4.34.
- **Definition 5**, D = 3, R = 7 to 45 l: variance over mean stays near 10, as expected for a count proportional to the edge.
- **Definition 3**: the mean gap matches R/(D rho V) to within about 6% in all three dimensions.
- **Caveat on 6.** In D = 3 the scatter over sqrt(mean) levels off near 1.4. In D = 4 it's still rising (1.1 to 2.3), and the
  fitted power is 1.4 to 1.6, not the expected 1. We haven't shown that it settles. Either way it isn't 0.
- **Caveat on 8.** The action's coefficients are from memory. Our first D = 3 prefactor was wrong: the mean grew like volume.
  Halving it fixed that. The powers are fits at small sizes, not limits.

## 2. Is D = 4 only units plus square root of N? Yes

Take any quantity Q = R^p. Its wobble from a count is p/D * Q / sqrt(rho V), so it goes as R^(p - D/2). The special dimension solves **p = D/2**.

| Quantity | p | Special D |
|---|---|---|
| Length or duration | 1 | 2 |
| Fixed-dimension surface, length^k | k | 2k |
| Space volume | D - 1 | 2 |
| **Edge area** | D - 2 | **4** |
| Surface three dimensions down | D - 3 | 6 |
| Spacetime volume | D | none |
| Curvature | -2 | none (would need D = -4) |
| Curvature times spacetime volume | D - 2 | 4, with nothing about an edge in it |

So any quantity with the units of length^(D-2) gives D = 4.

**Other scatter laws.** If N scatters as N^a, the special dimension is 2/a: 4 for Poisson, 3 for a = 2/3, 6 for a = 1/3.
If only the boundary scatters (a jittered lattice, which isn't Lorentz invariant), the wobble goes as R^((D-5)/2) and the special
dimension is **5**. In D = 4 our lattice wobble falls from 2.65 to 1.10 l^2 between R = 2.6 and 13 l, a power of about -0.55 against the expected
-0.5 (NUMERICAL).

**Other regions.** Count points in the ball for a fixed duration T, not in its diamond, and the wobble goes as R^((D-3)/2). The special
dimension is then **3**.

## 3. Does it mean anything physical?

Not as a moving surface. Take D = 4 and l equal to the Planck length.

- **Size.** 4.34 Planck areas, or 1.1e-69 m^2. For a ball 1 m in radius the radius shifts by 4.5e-71 m. The number depends on the choice of l:
  if l^2 = 8 pi G, it's 25 times bigger.
- **Entropy.** A/4G shifts by sqrt(6 pi)/4 = **1.09**, at every size. That's less than the entropy a black hole typically loses with one
  Hawking photon (a few units), so it's about one quantum.
- **Against sqrt(S).** Ordinary thermal scatter, and the edge-counting definitions 4 and 5, give an entropy scatter of order sqrt(S). For a black hole
  of the Sun's mass, S is about 1e77 and sqrt(S) about 3e38. The fixed-N wobble is smaller than that by the same factor.
- **Who could measure it?** Nobody we can think of. You'd need to know N exactly, and no detector counts spacetime points. Given the ball, its edge
  area is fixed. The wobble is an error bar on a conversion from count to area.
- **One caveat.** The wobble would be a real spread if a theory of the web held N fixed as a physical condition while the geometry
  varied. That's an extra assumption. It would make the constant meaningful, but the choice of D = 4 would still come from units.

## 4. Kill tests

| Test (from KILL.md) | Result |
|---|---|
| Units: does p = D/2 explain it? | Killed. It explains all of it. |
| Scatter law: does it move? | Killed. 5 for a jittered lattice, 2/a in general. |
| Definition: does it move? | Killed. We get 4, 2, between 2 and 3, or none. |
| Shape: does it move? | Killed. 3 at fixed duration. |
| Meaning: can anyone measure it? | Killed, unless a theory fixes N. |

**Warning for anyone linking this to another "why four" fact.** Any quantity with units of length^(D-2), set against the square root of a spacetime volume,
balances at D = 4. A second fact built from the same two units would agree automatically, so that agreement is no evidence of a link.

**What this leaves open.** Does the scatter in the number of maximal points of a four-dimensional diamond settle to sqrt(area)?
It's a small question about Poisson points, and our sizes are too small to say.

## Files

- `growth.py`, `growth.txt`: fixed-N areas, exact and simulated, plus the jittered lattice.
- `web.c`: chains, maximal points, gaps, action and molecules. `analyse.py` turns its output into `web-results.txt`.
- Molecules: pairs x before y with nothing between them. x is a last point before t = 0 (no other t < 0 point follows it), inside the ball's future horizon
  r + t = R. y is a first point after t = 0 and outside that horizon.
