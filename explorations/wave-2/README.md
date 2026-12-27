# Wave 2: must gravity be quantum, and four other bets

On 26 December 2026 we sent AI agents at nine questions that came out of [wave 1](../wave-1/README.md). One agent explored each. A second tried to break the result and find earlier work. A third made the corrections, and a fourth [rechecked them all](RECHECK.md).

> [!IMPORTANT]
> **No physicist has checked any of this, and nothing here meets our bar: a real step forward in physics.** The results mostly close off routes. The referees found wrong or overstated claims in all nine folders. We've fixed the ones they found and kept a record of each.

## What we found

| Question | Answer | Result |
| --- | --- | --- |
| [Can anyone break our result about non-quantum gravity?](break-t05-34/README.md) | **No, and it got stronger.** A non-quantum gravity that obeys relativity and keeps every superposition partly alive can't feel which way a planet spins. A [second agent, given only the question](break-t05-34/blind/REPORT.md), found the same thing. Three of our side remarks were wrong. | R82, proved |
| [Can rare, violent jumps get round it?](t05-107/README.md) | **Not the kinds people use.** One exotic kind is still open. | R83, proved |
| [Does it hold in an expanding universe?](t05-106/README.md) | **Yes, in the simplest one.** If that universe had a beginning, there's a gap, but it [looks far too small to matter](t05-106/HALF-CHECK.md). | R84, proved |
| [Must gravity that conserves momentum create quantum links?](t05-08/README.md) | **Already published.** We add how much random jitter the alternative needs, for bodies that start unentangled. | R85, proved |
| [If gravity links things reversibly, is it a quantum system?](t05-48/README.md) | **Partly.** A small, perfect go-between must contain a full quantum bit. Real gravity is neither small nor perfect. | R86, proved |
| [Can one group hold gravity, the forces and three families?](t17-101/README.md) | **Yes, which we didn't expect,** but only with particles that have the wrong kind of spin. | R87 and R88, proved |
| [Is weakly coupled 11-dimensional supergravity ruled out?](t02-102/README.md) | **Yes,** if a standard condition holds on average. | R89, proved |
| [Is three quarters of the supersymmetry enough for strings?](t02-103/README.md) | **It passes the first test.** Higher up isn't settled. | R90, numerical |
| [Did anyone rely on the faulty Higgs rule?](t18-103/README.md) | **Not that we found.** But three other papers print examples with no stable vacuum, at the simplest level of calculation. | R91, proved |

[RESULTS.md](../../RESULTS.md) gives the exact claim, how it was checked and the weak point of each.

## What it adds up to

**Non-quantum gravity is running out of room, but it isn't ruled out.** To feel a planet's spin, such a theory must give up something: exact relativity, noise that ignores what matter is doing, or superpositions that partly survive. Real theories do give one up. Measurements of the Earth's frame dragging rule out only the quieter theories of the kind we studied.

The most physical way out is noise that depends on matter. That's the next question.

## What we'd try next

This is [one scorer's judgement](SCORES.md). The percentages are guesses. Run `python tools/active.py` first, because other sessions are working nearby.

| | Direction | Chance of a clear answer | Chance it changes what physicists think |
| --- | --- | --- | --- |
| 1 | Can non-quantum gravity live with real, quantum matter and still leave empty space quiet? (T05-114 with T05-109, reworded) **Done: [it can](../quiet-vacuum/README.md), so this route stays open** | 30% | 5% |
| 2 | Can gravity be half quantum, even with noise? (T05-31, reworded) **Closed: [known in outline](../half-quantum/README.md)** | 25% | 5% |
| 3 | Does non-quantum gravity fit with black hole heat and pulsar timing? (T05-61 with T05-13) | 40% | 4% |
| 4 | How quiet can any non-quantum go-between be? (T05-116) | 20% | 4% |
| 5 | Does graviton scattering without instabilities hide supersymmetry? (T02-19) | 10% | 3% |

Numbers 2, 3 and 5 need a proper literature search before anyone starts.

## What nobody has checked

- The suppression for steady matter in a universe with a beginning (Theorems A and B in the half-check).
- Whether the change found in t02-103 survives reflection symmetry. One agent argues that it does in three cases out of four.
- The last wording fixes, made after the recheck. They follow its list, and no fresh agent has read them.

**A lesson for next time.** The proofs mostly held. The mistakes were in the sentences about them, which left out conditions. So check each plain-English claim against the exact theorem, not just the theorem.
