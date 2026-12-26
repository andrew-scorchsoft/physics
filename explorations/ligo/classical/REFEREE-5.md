# Fifth referee's report on the draft paper

**26 December 2026. A hostile AI referee, reading `paper/note.pdf` cold. I did the derivations and wrote the code before I opened anything else in this folder. No specialist has read this.**

## Verdict

**Ready for a specialist after the five fixes below.** I couldn't break either theorem, the conversion from LIGO, the Pathfinder route or the copper limit. The weakest step, "nothing drains the heat", comes out stronger than the paper says. The main fault is missing credit: heat has been used against classical gravity before.

| Item | Paper | Mine |
| --- | --- | --- |
| K in the loss | 8π²G²/c³ | the same, no ħ, no missing 2 or π |
| Least ∫\|∇m\|², radius 1 | 45/4π | 3.5810, reached by 1−r² |
| LIGO's cap on 1/α | 2.4 × 10⁻⁶⁷, 8.5 × 10⁻⁶⁸ | 2.44 × 10⁻⁶⁷, 8.47 × 10⁻⁶⁸ |
| Pathfinder's cap | 1.0 × 10⁻⁵⁵ | 1.01 × 10⁻⁵⁵ (sphere), 1.04 × 10⁻⁵⁵ (cube) |
| Least (α−β) × noise in Newton's pull | 25/9 | 2.7778 |
| Heat at 3 Å and 1 Å, LIGO | 580, 1.4 × 10⁵ W/kg | 584, 1.42 × 10⁵ |
| Gaps, LIGO | 6 × 10¹², 1.4 × 10¹⁵ | 5.8 × 10¹², 1.4 × 10¹⁵ |
| Gaps, Pathfinder | 60, 1.4 × 10⁴ | 59, 1.4 × 10⁴ |
| Slowing needed to hold copper at 0.01 K | 150 per second | 149 per second (energy at 298) |
| Gravity's own drag | "more than 10 powers of ten too weak" | about 21 powers of ten too weak at 10¹³ Hz and LIGO's cap |
| Sodium, mean cluster | 640 (beam average) | 672 (mean cluster; `verify.py` has 668) |
| 1 MDa at 25 m/s | 19 | 19 |

## 1. The theorems

**Theorem 1 holds.** Any centre works, even one that depends on where the particles are, because the bound is taken one arrangement at a time. The share can be negative in places. It doesn't cover forces that depend on speed, such as spin-orbit or nuclear forces. That does no harm if each nucleus is treated as one particle.

**Theorem 2 holds.** The Schur-multiplier step is right, and so is the use of the trace norm. The condition m ≥ 0 is never used. "Bounded" is used only to keep N bounded.

## 2. What can drain the heat

I integrated out all ten components of the field, using the linear action of 2605.05375, at 300 random momenta and values of α and β.

- **If the matter conserves energy and momentum, its pull on itself is exactly that of linearised general relativity.** α and β drop out (to 2 parts in 10¹¹). The reason is short: when T is conserved, some field h solves G[h] = 8πG T, so shifting h by it removes the average history from the action altogether.
- **So there is no extra scalar drain.** The scalar wave shakes matter, but conserved matter doesn't drive it. Neither the double resonance nor the leftover term in the average density survives. Both appear in the published "dust" kernel only because matter held at rest, with no stress, isn't conserved. That was the open doubt in `heating/REFEREE.md`.
- **Cooling through correlations is already in this.** The full integral over the field contains every link between matter and field. What comes out is the loss, a noise term that is never negative for slow matter, and Einstein's pull.
- **What's left is gravitational radiation.** One copper atom at 10¹³ Hz slows at 3 × 10⁻³³ per second. If every atom within a reduced wavelength moved in step, it would be 3 × 10⁻²⁰. At any thermal frequency it's about Gρ/ω, and never above about 3 × 10⁻³ per second.
- **Needed:** 150 per second at LIGO's cap. At Pathfinder's cap the energy must drain at 3 × 10⁻⁹ per second. Both assume full thermal motion at 0.01 K. A real lattice holds far less energy, so it needs far more. The margin is at least 20 powers of ten at 10¹³ Hz for LIGO. For Pathfinder it's ten, or six if the drag acts at the low frequencies typical of 0.01 K.
- **Using the published dust kernel as printed** changes one atom's drag only by (5+3r)/3, where r = (α−β)/(α−3β). There is no build-up with time. I rebuilt that kernel and it matches, up to sign convention. It gives twice Newton's constant for slow matter, because its matter term carries an extra 3ψ. With the usual coupling to φ alone, Newton's constant is right. **So don't build on that kernel.** I may have misread its convention.
- **Terms that go the wrong way are tiny.** The momentum part of the loss has a negative sign, and is smaller by (ωa/c)² = 4 × 10⁻⁹. The loss itself breaks conservation, which leaves a term of relative size 6 × 10⁻⁵⁰. That is an estimate, and it stays below 10⁻²² even if the field remembered everything since the Big Bang.

**No steady state at low temperature is possible in the linear theory for slow matter.** Status: the shift argument is a short proof. The radiation bound and the last two estimates are NUMERICAL, not proofs. Nobody has checked this section.

## 3. LIGO and Pathfinder

- **It is the same α.** The noise term gives ⟨□h □h⟩ = (4/α)P. The loss is (8πG)²(α−β)/8, from the same matrix, with the trade-off at its limit. If the trade-off isn't at its limit, the loss is larger.
- **LIGO.** I summed the modes directly: Ω = ω³/(12π²α H₀³). 2608.23477 gives 7.5 × 10⁻¹⁰ and 2.6 × 10⁻¹⁰ at 25 Hz for index 3, at 95%.
- **The build-up is milder than the paper says.** With the real expansion the cap is 6% tighter, not looser. 77% of the waves date from after redshift 1. Nothing is needed from the early universe.
- **Pathfinder.** Inverting the scalar action gives (3α−8β)/(4α(α−3β)k⁴), white in time. The force average, the factor of 2 for a one-sided spectrum and the c³ are all right.

## 4. The copper

2109.14980 says what the paper says it does. At LIGO's cap the 17 kg stage would make 10 kW. At Pathfinder's cap and 3 Å it would make 100 nW, against 0.26 nW seen. Neither could hide. 1801.06857 does quote 10⁻¹⁰ W/kg as reached. CUORE's 3 µW at 10 mK is in 1904.05745.

## 5. Credit, quotations and claims

I opened all 16 arXiv sources in the list, 1407.6995 and the blog post. **Every quotation matches.** Titles and first authors match too, against arXiv's records. I didn't check the Nature reference for the sodium paper. I didn't open Banks, Peskin and Susskind.

**Earlier uses of heat against classical gravity are missing** (fix 1):
- 2109.14980, which the paper cites only for collapse models, ends by turning the same copper limit on "classical channel gravity".
- 2402.17844, also cited, says non-relativistic models "are ruled out by both the trade-off" and "tests of anomalous heating" "unless another length scale is introduced".
- 2307.02557, also cited, says theories with a cut-off below 10⁻¹⁵ m "are inconsistent with experiments due to excess heating".

**Is the condition clear?** It is repeated often, but the abstract never says how far it stretches: 17 powers of ten in length.

**Does it make the paper trivial?** No, but only because of a point the paper doesn't make. 2605.05375 sets molecules at 10⁻⁷ m against LIGO at 10⁷ m, and publishes a "viable window" of four and a half powers of ten. That already treats the strength as equal at both ends. On that footing heat asks for 1/α of at least 10⁻⁵⁴, and the window is gone. The paper should say so.

## 6. Earlier work

**We found no earlier example of a heating limit on this theory set against LIGO's or Pathfinder's cap.** Searched 26 December 2026: five arXiv listings, four web searches, and INSPIRE's citing papers for 2511.00644 (3), 2511.10738 (5), 2605.05375 (2), 2603.29230 (3), 2603.26075 (10), 2602.19377 (4), 2109.14980 (11) and 1706.01856 (first 45 of 71). Newest seen: 2612.39828 (23 December), 2611.38148, 2611.17642. I word-searched those three, and none does it. INSPIRE works if you search by its record number. That fills the gap left by Semantic Scholar's limits.

## Fixes needed

**1. Credit.** Replace "Adler and Vinante [7] and Vinante and Ulbricht [8] set heat in cold solids against collapse models." with:

> Adler and Vinante [7] set heat in cold solids against collapse models. Vinante and Ulbricht [8] set it against the Diósi–Penrose model and against an earlier model of classical gravity. Oppenheim's group [17] say that older, slow-matter models of classical gravity "are ruled out by both the trade-off" and "tests of anomalous heating" "unless another length scale is introduced", crediting Tilloy and Diósi (arXiv:1706.01856) for the heating.

**2. Assumption 5.** Replace with:

> Nothing drains the heat. In the linear theory only gravity's pull on matter could. For matter that conserves energy and momentum, that pull is the one in ordinary linearised general relativity, whatever α and β are. So the only drain is gravitational radiation. At 10¹³ hertz it slows atoms by about 10⁻¹⁹ per second at most, where holding copper at 0.01 kelvin at LIGO's cap needs at least 150. One AI derived this and nobody has rechecked it. Something outside the linear theory, such as added friction, could still drain the heat.

In the status box, replace "the estimate of the drain (assumption 5), which is the second AI's own (we repeated only the arithmetic)" with "the argument about the drain (assumption 5), which is a later AI referee's own".

**3. The size of the leap, in the abstract.** After "a disagreement by a factor of about 6 × 10¹²." add:

> That stretches one strength over 17 powers of ten, from LIGO's waves to atoms.

**4. Why it isn't trivial.** After assumption 2 add:

> The published window [12] makes the same kind of leap, from molecules to LIGO. If the strength is equal at every scale, heat closes it, on the assumptions listed here.

**5. Two statements that are off.**
- Assumption 3: replace "and waves have built up since the early universe" with "and waves have built up over billions of years (about three quarters of them since redshift 1)".
- Blurred gravity mixes two measures of size. Replace the first two sentences with: "If gravity feels only mass smeared over a radius of more than about 0.11 micrometres (a Gaussian width of 0.04), the heat fits LIGO's limit. For Pathfinder's limit a radius of 0.7 nanometres is enough. Sodium needs a Gaussian width of about 15 nanometres."

## Optional

- Say after equation (1): "This is the least loss the theory allows for a given noise." It strengthens the result.
- "The 17 kg copper stage would make 10 kilowatts" is clearer than watts per kilogram.
- After quoting Oppenheim's worry, add his own words on heating: "Whether this happens in PQG is unclear".
- Drop "m ≥ 0" from Theorem 2. In Theorem 1 write "some centre, which may depend on the positions".
- "Is the full theory linear?" could add that for conserved matter the leftover term vanishes, so the matter's evolution stays linear after the field is integrated out.
- 2402.17844 says the direction one constant runs in "depends on the initial value". One clause would be fair.

## Does it add something?

**Yes, a modest amount.** The formula, the limit and the worry are all known. Putting them together with one consistent α is new as far as we found, and so is the bound for any layout of the mass. A specialist could redo it in an afternoon, and will say the authors expected it. The value is in the size of the number, and in the Pathfinder route, which needs no waves. It shows that the published window doesn't survive its own assumption.

**What would change my mind:** a derivation showing that the strength in waves and the strength at atoms differ in the linear theory, or a slow-matter drain that isn't gravity.

## Against the other work in this folder

- `heating/REFEREE.md` has 594 W/kg from a rounded cap. The unrounded 584 is right.
- It estimated the drain with a day's build-up, and flagged a stronger resonance that it hadn't solved. For conserved matter there is no such resonance. For the published kernel the drag doesn't build up.
- It said the leftover term in equation (99) vanishes by about (speed/c)². For conserved matter it vanishes exactly.
- Kicks: they have 13 a second per atom at 3 Å for rubidium. I get 7 for copper, which agrees after scaling by mass squared. I also thought of picokelvin clouds, and their reason for dropping them is right.
- `verify.py` runs in 15 seconds and passes. Its friction check agrees with mine to 6%.

## What I didn't check

- Gloos and others' original paper, or any textbook on cryogenics.
- The sodium beam average, the 0.34 beyond a rough check, the random draws, and rows 1, 3, 4 and 5 of Table 1.
- The wave-energy claims under "Blurred gravity" (10⁴ and 10¹⁶), and the one-loop figure.
- Whether the linear theory is right at 3 Å. The authors don't claim it is.
- Penington's thread, and the 26 citing papers of 1706.01856 I didn't list.

## Code

- `scripts/referee5_drain.py`: the field integrated out, the published kernel rebuilt, and the drag. 3 seconds.
- `scripts/referee5_numbers.py`: every number in the table. 1 second.

One slip: I ran `git status` once. It is read-only and changed nothing.
