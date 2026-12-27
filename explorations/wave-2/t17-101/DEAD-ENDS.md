# Dead ends for T17-101 and T17-102

- **"Spin-0 pieces of the 16bar are left over."** This was the spark of T17-101, and it's wrong. A complex scalar can always pair with its own conjugate. So the first example, SL(22,C) with Λ²V + 18V*, already gives three families cleanly.
- **SU(p,q).** No search needed. Conjugate equals dual, so everything is mirrored.
- **SO(10,C).** Fails for the only embedding there is.
- **Hoping leading terms pin down SO(14,C) uniquely.** They don't. A sum of two products allows two extra types of embedding, and both work exactly.
- **T17-101 as one sentence.** "Three copies put in by hand" can mean copies of matter, or a threefold piece inside V, and the answers differ. State which.
- **Three families with rank two, V x V-bar excluded, and no multiplet three times.** Impossible by counting: at most 32 spin-1/2 states and 45 are needed.
- **SL(n,C) with n below 12 at rank two.** Exhaustive. Nothing, for any number of copies.
- **No repeats at all, V = (2,1) + 5 + singlets, antisymmetric multiplets only.** Nothing with three families for n from 7 to 26. At most two copies: only n = 15, 16 and 17, up to n = 18.
- **Both spin rules at rank two.** Gauge bosons of whole-number spin, and fermions only in half-integer-spin multiplets: no families in any SL group. An earlier version said the gauge-boson rule alone was enough. That's **FALSE**: SL(32,C) with V = (2,1) x 16 and matter 28V + Λ²V* has 28 families. With that rule alone the number is even, so three is still impossible (the referee's argument, not checked by a fresh referee).
- **Both spin rules at rank three with V = (2,1) x 16.** "Families come only in multiples of 3,584" is **FALSE**: an exact set has 512 ([check](../../joining-up/one-group/scripts/check_512.py)). With 5, 10, 15 or (4,2,1) in place of 16, none at all.
