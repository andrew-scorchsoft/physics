# Dead ends

What failed or had to change, kept so that nobody repeats it. 27 December 2026.

## Statements that are FALSE

- **"Causality limits how much heat fast matter can cause."** FALSE. In [the model](PROOF.md#3-a-causal-flash-model-with-a-finite-glow) it grows as any power above 2 that we choose. What limits it is a bounded look-back time, or a massless pusher.
- **"Kicks made from local fields can't be quiet, because they must sometimes fire in empty space."** They must fire, but as rarely as we like if they look back long enough and the pusher has a mass gap.
- **"A relativistic pair pull forces the whole two-point function to be relativistic."** FALSE. The pull is linear in phi_2 and the heat is quadratic, and only the first is fixed.
- **"Local bounded kicks are automatically causal."** FALSE in general. A kick spread over a region can carry signals from one part of it to another. Here the look has to come wholly before the push, and an extra energy term H is needed on species 2.

- **"Fast matter is heated."** FALSE as we put it. The heat is made in the *other* species, around the fast matter. What the fast matter suffers is a loss of coherence. The referee found it.
- **"The rate must grow faster than the boost squared."** Too strong. What's proved is that a sum over packets converges. It means that only if the price follows a power, or never falls with speed.
- **"The glow is finite", full stop.** Only the average is. The mean square is infinite in our model, and in every product-kick model with a finite average and bounded damage (given assumption W).
- **"A relativistic law gives assumption W."** FALSE. The kicks that deliver the pull could come from ever further off as matter moves faster.
- **"Massless pushers can't have a finite glow."** Only shown if the law is relativistic for each event, not just in total.
- **"A sum over velocities makes any flash relativistic."** FALSE for lopsided flashes. A change of frame turns them. Use round ones, or sum over rotations too.
- **"A small norm for the left-over is enough."** Not for matter of one exact momentum: a narrow spike has a small norm and a large value. It must be small at every momentum.

## Ideas that didn't work

| Tried | What happens |
| --- | --- |
| A flash of one fixed shape, boosted to every speed | Infinite glow: species 2's local operator never leaves the vacuum alone, by the same amount at each boost (Theorem 4) |
| Rare, violent squeezing of species 1, as in joint-kicks | Its average response isn't linear in its strength, so the law changes shape as flashes get rarer. Random shifts of the field are linear exactly, and as cheap |
| A sudden shear, exp(i kappa ∫ f phi_1²) at one instant | The odd part of the response is linear in kappa, but the particle number grows as kappa², so rarity gains nothing |
| Weak, frequent kicks instead of violent ones | They work, but then fast matter loses coherence at a rate with a frame. That's the parent's section 5.2 in another form |
| Test species 2 over a large region at one time, then push | The push would have to wait until it's in the future of the whole region. A look-back region inside one past cone avoids that |
| Use the matching between pair and number amplitudes under p → -p to tie heat to pull | Momentum conservation keeps them apart when the source is linear in the field: one lives at timelike momentum, the other at spacelike |
| Source T_2 = :phi_2²: | Matter at rest sets off flashes of every speed. The heat then seems to have no limit. Only sketched |
| Bounded proper look-back time as an invariant region | The points within a fixed proper time of the past cone's tip include its whole edge, and for a massive field that edge already holds everything. So this doesn't forbid flashes. A bounded *region*, boosted, does |

## Slips on the way

- We called the glow finite without saying "on average", though the parent folder says it of its own flash example.
- Our causality proof left out someone acting between the look and the push. The referee closed it. The extra term H turned out to be what puts the flash's parts in time order.

- We first bounded the damage by all kicks everywhere, which is infinite in endless space. It has to be the kicks in a window round the packet.
- The first run of `inequalities.py` had the flash's phases the wrong way round, so part 2 showed no pull. The inequalities weren't affected.
