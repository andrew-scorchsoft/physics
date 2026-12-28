# A quiet vacuum or a relativistic average

**Gravity 23 · Version 2, 27 December 2026 · Research draft for review**

[Read the paper](quiet-vacuum-or-relativistic-average.pdf) · [LaTeX](manuscript.tex) · [Notes, referees' reports and code](../../../explorations/joining-up/README.md) · [Search for earlier work](../../../explorations/joining-up/paper/SEARCH.md)

If gravity isn't quantum but still acts linearly on quantum states, it has to jostle matter at random. If that jostling looks the same to every observer, and has no memory, it makes particles out of empty space without limit. The tempting repair is to give only the *jostling* a preferred state of rest, and keep gravity's *average* pull just as Einstein has it.

**We show that this repair isn't enough, for two wide kinds of theory.** The least jostling is fixed by the average effect. So if the average looks the same to every observer, the least jostling does too. (For Theorem 1 the "average effect" is a response to matter in superposition with nothing. An agent that first checks whether anything is there escapes it.)

| | Gravity... | What must look the same to every observer | Then |
| --- | --- | --- | --- |
| Theorem 1 | can't entangle, at any strength | its response to a superposition of matter and empty space (not zero), and the extra heat | the particles made per unit volume in a run of length T number at least of order T³ |
| Theorem 2 | can't entangle, is weak, and never gives two kinds of matter one joint kick | pull and drag | the rate can't be both finite and first order |
| Theorem 3 | is a classical field with otherwise independent noise | pull (not pure friction) | light is made at an infinite rate |

The paper also lists the ways out, with an example of each that we know. One meets data. If the pull is only *late*, on a cosmic clock, and never stronger than Einstein's, the delay that keeps space dark is millions of times longer than the double pulsar allows. That holds if Einstein's pull on light holds down to 40 micrometres. The filters we know that survive are finely tuned, or act through a medium whose sound is slower than light.

## What isn't ours

- That relativistic noise makes endless particles goes back to Banks, Susskind and Peskin (1984) and to Pearle (1990).
- The inequality behind Theorem 1 is a case of one by Verch and Werner (2005). The least noise behind Theorem 3 is standard.
- Yang and others (2015) have the braking of a star by delayed gravity, and the pulsar limits. [Caponi's note](https://zenodo.org/records/25095781) (2026) says that such a theory needs an average delay of zero, and that a filter of frequency must then amplify.

We found no earlier example of the three theorems as stated, of the causal flash model, or of a least delay set by the night sky. We searched on 27 December 2026.

## How it was checked

**No specialist has checked it.** AI agents that hadn't written the proofs refereed them. Then [one refereed the whole paper](../../../explorations/joining-up/paper/REFEREE.md), [one read only the PDF](../../../explorations/joining-up/paper/COLD-READ.md), and [one checked the corrections](../../../explorations/joining-up/paper/FINAL-CHECK.md). They found false sentences in earlier drafts, and we fixed them. No other agent has read the last changes of wording, or the credits and shorter proof of Lemma 5 that we added after the final search.

## What it doesn't show

- **It doesn't show that gravity is quantum.** It says what a non-quantum theory of these kinds has to give up.
- It's all in flat space, and Theorems 2 and 3 are at lowest order.
- The count in Theorem 1 includes particles made by switching the force on and off. For single bosons that respond throughout the run, a second part shows that no finite long-run rate exists.
- Most published models of classical gravity treat only slow matter, and the theorems don't touch those.
- The pulsar numbers stretch Einstein's law from masses to light, and from static fields to changing ones.

## Check it yourself

~~~sh
bash build.sh    # needs pdfLaTeX with the packages in style.tex
~~~

The code is in the notes, not here. The main pieces:

| What | Where |
| --- | --- |
| Theorem 1: the inequality, the count, an example, and where it stops | [exact](../../../explorations/joining-up/exact/README.md) |
| Theorem 2 | [no-entangling](../../../explorations/joining-up/no-entangling/README.md) |
| Theorem 3 and the 0.7 MeV figure | [glow](../../../explorations/joining-up/glow/README.md) |
| Causal flashes and their price | [causal-flashes](../../../explorations/joining-up/causal-flashes/README.md) |
| Delay, pulsars and slow sound | [way-out](../../../explorations/joining-up/way-out/README.md), and [a blind check](../../../explorations/joining-up/delay-blind/REPORT.md) |
| Which published models it touches | [MODELS.md](../../../explorations/joining-up/paper/MODELS.md) |

## What it leaves open

Is there a full theory with Einstein's pull, a drag that has a rest frame, and a quiet vacuum? Can a real medium supply the slow sound? Can flashes driven by energy keep slow matter cool? And how much entangling does gravity need, for a given pull, if space is to stay dark?
