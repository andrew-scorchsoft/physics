# One explicit vibration that breaks the bound everywhere

**30 December 2026. PROVED, with computer algebra. No specialist has checked it.** Found by an agent that was given the question but not [Gravity 36](../../../papers/gravity/gravity-36/README.md)'s equations. A fresh referee checked it and made the whole numbers about 100 times smaller.

**What it adds.** Gravity 36 proved that every solution in the flag-space family has a growing mode by expanding a 12 × 12 determinant with 35,460 terms. It asked for one trial vibration that would do the same job. Here it is, one formula on each piece of the curve.

## The idea

- After removing the warp factor, the kinetic energy of the fluctuations (h, c) in the 8 is K = ½|h|² + ⅙(tr h)² + |c|², up to an overall factor. That's positive.
- The constraints say exactly that a fluctuation is at right angles, in K, to every change of coordinates or of three-form gauge.
- The equations keep those constraints. They're symmetric in K on the 12 modes that the trial belongs to, which was checked exactly.
- So the lowest m² is the smallest value of ⟨v, V v⟩ / ⟨v, K v⟩ over fluctuations v that obey the constraints, where V is the potential energy. **Any** such v gives an upper limit on it.

## The trial

Scale the sizes so that a₁ + a₂ + a₃ = 1, with a_i = A_i. Let β_i be the fluxes with β₁ + β₂ + β₃ = 0, x_i = β_i/a_i, e₃ = a₁a₂a₃, and d(v)_i = v_j − v_k with i, j, k in cyclic order.

| | Curved triangle | Boomerangs |
| --- | --- | --- |
| τ_i | 74 − 100 a_i | 40 + 605 e₃/a_i |
| p_i | −1 + 3 a_i² | −4 + 7 a_i + e₃/a_i² |
| s_i | −5 d(x)_i − 11 x_i d(a)_i + 12 d(β)_i − 24 a_i d(β)_i | −9 d(x)_i + 40 d(aβ)_i + 10 a_i d(x)_i + 26 β_i d(a)_i |
| δ | −7 Σx | −51 Σaβ − 12 Σx |

- τ and p build the metric part. τ is the diagonal part, and p mixes different root planes.
- s and δ build the three-form part.
- The rest of the vibration follows from the constraints. The map from (τ, p, s, δ) to h and c is in [B1-certificate-blind.md](B1-certificate-blind.md), "Explicit solution of the constraints", and in `vec` in [gram.py](checks/b1/gram.py).

## The result

Along the curve, m²L² for this trial is a ratio of two polynomials in one parameter m, with rational coefficients. They're listed in [simpleq.json](checks/t1/simpleq.json). The two parameters are related by u = 4(m + 64)/(m − 2), where u is Gravity 36's.

- **Triangle**, 18 + 2√31 ≤ m ≤ 68: always below −4.07.
- **Boomerangs**, 2 ≤ m ≤ 18 − 2√31: always below −4.07.

So every member breaks the bound of −4. The last step needs only whole-number arithmetic: [check-trial.py](checks/check-trial.py) changes variables on each interval and finds that all the coefficients have one sign. Working out the ratio in the first place still needs a computer.

With larger whole numbers the original trial reaches −4.13 and −4.20. Neither gets to −4.45. For that you need the exact determinant.

## Checks

- The quotient of the original trial agrees with a separate code, built from an action with no gauge fixed, at 60 points on each piece, to 2.4 × 10⁻¹⁰. The smaller trial agrees too.
- Adding a random change of gauge doesn't alter the potential energy, so the negative value isn't an artefact.
- The trial overlaps 93 to 99% with the one true mode below −4.
- Both codes start from the same eleven-dimensional equations. The outside checks on those are Martin and Reall's formula at the symmetric point, and the AdS₅ × S⁵ masses ([F1](F1-final-referee-theorem.md)).

## What it leaves open

The coefficients came from a fit. Nobody has a geometric reason for them, and one formula that covers both pieces hasn't been found. The best attempt reached −3.78.

Reports: [B1](B1-certificate-blind.md), [referee](T1-trial-referee.md).
