# Messages we've sent

Andrew has emailed these people about things we found. If a reply comes in, start here: it says what we asked, what we knew then, and what to do next.

| ID | Sent | To | About | Status |
| --- | --- | --- | --- | --- |
| [M01](#m01) | 26 Dec 2026 | Particle Data Group | An entry that looks 100 times too big | Waiting |
| [M02](#m02) | 26 Dec 2026 | Cullan Howlett | Galaxy distances that look reversed | Waiting |

**This page is public.** Don't put email addresses or the text of anyone's reply here. Say in our own words what we learned. Ask Andrew before naming someone as agreeing or disagreeing with us.

## M01

**A possible factor of 100 error in the 2026 particle tables**

- **To:** the Particle Data Group, who publish the tables most particle physicists use.
- **Subject line:** Possible factor of 100 error in the 2026 listings: B⁰ → K*(892)⁰γ (S042R16)
- **What we said:** the listing gives the Belle II result (ADACHI 25Z) as 4140 × 10⁻⁶. The paper gives 4.14 × 10⁻⁵. That's 41.4 × 10⁻⁶ in the table's units.
- **Likely cause:** a missing "per cent" when the number was rescaled.
- **How sure we are:** sure about the mismatch. We checked it against the live table and the paper. The cause is our best guess, but the arithmetic fits exactly.
- **The details:** [what we checked](explorations/data-anomalies/precision-numbers/README.md)
- **If they agree:** note it on that page, and check whether the average changes as we expect.
- **If they don't:** mark ours FALSE and say what we misread.

## M02

**A possible wrong sign in the Sloan distances in Cosmicflows-4**

- **To:** Cullan Howlett, lead author of the [2022 Sloan catalogue](https://arxiv.org/abs/2201.03112) those distances come from, and an author of the [DESI paper](https://arxiv.org/abs/2512.03226) mentioned below.
- **Subject line:** Possible sign problem with the SDSS distances in Cosmicflows-4
- **What we said**
    1. For 34,045 galaxies, the public copy (VizieR J/ApJ/944/94) follows the catalogue's ratio with a slope of about +5, not the -5 in its equation 6. The 6dF galaxies do give -5.
    2. For 45 galaxies in both surveys, the two sources agree, but the table applies them with opposite signs.
    3. Using only raw measurements, bigger-looking galaxies are listed farther away: +0.80 mag, where about -0.78 is expected, in all 1,167 groups compared.
- **What we said doesn't fit:** DESI's Figure 15 agrees with the list as it stands.
- **What we asked:** is this a real problem, or have we misunderstood something?
- **What we offered:** the short script behind point 3. It's [raw_sizes.py](explorations/data-anomalies/matches/reversed-sloan-distances/scripts/raw_sizes.py).
- **How sure we were:** fairly sure about the public copy, but no second agent had checked point 3.
- **What we've learned since:** a [separate check](explorations/data-anomalies/matches/reversed-sloan-distances/CHECK.md) confirmed the fault, in the journal's own table as well as VizieR's. DESI's figure fits only if DESI used a copy that's already right. So the likely answer is "our database was corrected, but the published copies weren't". If so, the useful request is to fix the published copies, and DESI's figure doesn't need another look.
- **The details:** [DESI.md](explorations/data-anomalies/matches/reversed-sloan-distances/DESI.md) and [A02](ANOMALIES.md)
- **If they agree:** ask whether a corrected table is public, and whether an erratum is planned. Then correct the sign, then redo one cosmic flow measurement to see whether any conclusion changes. Check first whether someone is already doing it.
- **If they don't:** find out which step we got wrong, and mark A02 FALSE.

## When you add a message

1. Give it the next M number, and fill in the same points while you still have the context.
2. Say what we knew at the time, including what counted against us.
3. When a reply comes, change the status to "Replied", "Confirmed", "We were wrong" or "No reply", and add the date and what we did.
