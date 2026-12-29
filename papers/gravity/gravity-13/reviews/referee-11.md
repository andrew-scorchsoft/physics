# Cold read of version 11: the new Section 9

*29 December 2026. One fresh AI reader, asked to break it. I read Section 9 and redid its proofs before opening any record. No specialist has checked the paper.*

## Verdict

**Theorem 16 is right, and so are the formulas in Section 9. It isn't ready to publish, because the text around them claims more than they show.** Every required change is to wording, a condition, a credit or one digit. No theorem needs to change.

The four that matter most:

1. **"A mass that changes in time can be handled quietly" is false as it stands.** It holds for a few switches or a one-way drift. If the mass goes up and down for ever, the rule's noise takes off, faster than it does at a wall.
2. **The de Sitter kernel isn't a better rule in the sense this paper cares about.** Its average is right only for a while, and its mean square is infinite.
3. **Section 6 still makes K_m look safe.** Section 9 says that its error adds up until it passes the signal.
4. **"Two programs agree on what follows" covers things that only one program did.**

## What I redid

| Item | Result |
| --- | --- |
| Theorem 16(a) | **Correct.** Poisson moments, J₀(√μ τ), independence, Mecke's formula, the sign, the bound on E\|K\| and uniqueness all hold |
| Theorem 16(b) | **Correct.** One insertion at most, and E N² = ρV + ρ²V² |
| Fixed number of switches, one-way drift | **Correct** (records, B1 and B2). Both reread |
| κ√(κ² + 4μ₀) = A²/2ρ | **Correct.** With A = μ₀ = m², κ is exactly the σ of Theorem 1(iii). At μ₀ = 0 it's Chen and Dalang's rate |
| All five values of c | **Correct**, from the volumes in D = 2 and from Gibbons and Solodukhin's eq. (73) in both dimensions |
| 15%, and mt ≈ 650 | **Correct.** I get 15.4%, and 652 |
| Sign of δ | **Consistent.** The extra wave is −δ times the link term's, so 1 + δ cancels it. The records' κ is −δ |
| 0.07% | **Doesn't follow from the 0.117 in the text.** It needs 0.1174 |
| Section 9 against Theorem 1, eq. (5) and Section 7 | No clash in the maths. The letter μ changes meaning |

**Sources opened.** Bally and Kohatsu-Higa, eqs. (1.5) to (1.7). Henry-Labordère, Tan and Touzi, eqs. (2.6) and (2.7). Chen and Dalang, Theorem 3.1 and Corollary 3.3. Gibbons and Solodukhin, eq. (73). X, Dowker and Surya, Section 3.1 and eq. (64). All the numbers quoted are right.

## Two findings of my own

Nobody has checked either.

### An oscillating mass

I ran Theorem 16's rule in D = 2 with new code, at ρ = 1, with μ taking the values 1 and 2. The table gives the mean square for a unit source.

| | τ = 8 | 16 | 24 | 32 | 48 |
| --- | --- | --- | --- | --- | --- |
| One switch, half way | 0.10 | 0.088 | 0.087 | 0.077 | 0.076 |
| Drift from 1 to 2 | 0.059 | 0.059 | 0.059 | 0.079 | 0.12 |
| Wall standing still | 0.14 | 0.43 | 1.4 | 3.7 | 34 |
| **Switching every 6 units of time** | 0.13 | 0.52 | 3.0 | 120 | **4,100** |

- There were 4,000 sprinklings up to τ = 24, then 600 (1,500 more for the last row) and 300. A second seed at τ = 48 gave 4,800. The errors there are about 10%.
- The typical size grows too. In the last row the median reaches 41 at τ = 48.
- The true wave doesn't grow like that. I solved it without a sprinkling and got 0.050 at τ = 48.
- For every kind of mass, the averages at τ = 8, 16 and 24 agree with the true wave within 2 standard errors, as (a) says they should.
- At ρ = 4 the mean square still grows, more slowly: 0.057 at τ = 24 and 0.45 at 36.

This is NUMERICAL. **Before the paper quotes a number from it, rerun it in the records.**

### The de Sitter kernel

Put ε = H²/2ρ and let v be the mean count. The kernel's average is Σ e^(−v) vⁿ k(n)/n!, and the true wave is g = ½F(−ν, ν+1; 1; 1 − e^(εv)).

1. If the average is right on any open range of v, then the numbers k(n)/n! are the Taylor coefficients of e^v g(v). So there's only one such kernel.
2. Going round v = 2πi/ε brings the argument of F back to 0 on another branch, where F has a logarithm. Its strength goes as sin πν, which isn't zero for m > 0. So the series converges only for v < 2π/ε. That's cosh(Hτ/2) < e^π, or Hτ < 7.67.
3. So k(n) grows like (n!/n)(ε/2π)ⁿ, with a sign that keeps changing. Then Σ vⁿk(n)²/n! diverges for every v > 0.

I computed k(n) to n = 90 with 120 digits, for three choices of ε and mass. The growth matches step 3. The average matches the true wave inside the range, and its partial sums blow up beyond it.

**How much does it matter?** With many points per Hubble volume, the growth starts at counts that a simulation never meets. Cutting the kernel off there should give a rule that's nearly right and quiet. So it's no use as an exact cure, but it isn't useless. The records call the changing-mass rule built on it "exact and quiet", and a comment in the sixth referee's output calls the true wave "an entire function of V". Both need correcting.

## Required changes

Each block gives the text to find, then what replaces it. I applied all of these, and the optional ones, to a temporary copy. It built with no missing references and no overfull lines, and stayed at 63 pages.

| # | Change | Where |
| --- | --- | --- |
| 1 | A mass that oscillates in time breaks the rule | `changing.tex` |
| 2 | Follows from the last change | `changing.tex` |
| 3 | The summary overclaims | `changing.tex` |
| 4 | "What we add" | `noise.tex` |
| 5 | "Limits" | `noise.tex` |
| 6 | First open question | `noise.tex` |
| 7 | The de Sitter kernel is right only for a while, and isn't quiet | `changing.tex` |
| 8 | Section 6 makes K_m look safe | `noise.tex` |
| 9 | "Two programs agree on what follows" isn't so | `changing.tex` |
| 10 | The error quoted is at a kind moment | `changing.tex` |
| 11 | "5 to 10 times later" needs its basis | `changing.tex` |
| 12 | Theorem C is missing conditions | `changing.tex` |
| 13 | 0.117 doesn't give 0.07% | `changing.tex` |
| 14 | A proved result that bears on this is left out | `changing.tex` |
| 15 | Open question on expanding universes | `noise.tex` |
| 16 | Missing credit for the link term in curved spacetime | `changing.tex` |
| 17 | Missing credit for earlier rules with a varying coupling | `changing.tex` |
| 18 | Two new references | `noise.tex` |
| 19 | Two meanings of μ, and "most masses" | `changing.tex` |
| 20 | "How it was checked" | `noise.tex` |

### 1. A mass that oscillates in time breaks the rule

The biggest fault. The section, its summary, "What we add" and Section 10 all say that the rule handles a mass that changes in time. Theorem 16(b) and the drift bound cover a fixed number of switches and one-way drifts. The records' bound needs the total change along a chain to grow more slowly than τ. A mass that goes up and down for ever isn't covered, and in my runs it's worse than the wall (table below). If you'd rather not quote my numbers before they're rerun in the records, leave out the sentence that starts "At $\rho=1$".

Find:

```latex
\textbf{It fails for a wall standing still.} If the mass differs between two regions of \emph{space}, a chain can cross the boundary again and again. In our runs the noise then grows with time. \lab{NUMERICAL}
```

Replace with:

```latex
\textbf{It fails if the mass keeps going back and forth.} What counts is how much $\mu$ changes in total along a chain. If the mass differs between two regions of \emph{space}, a chain can cross the wall between them again and again. If it goes up and down in \emph{time} for ever, a long chain can meet every change. In our runs the noise grows with time in both cases. At $\rho=1$, with $\mu$ switching between 1 and 2 every 6 units of time, the root mean square passes 60 by $\tau=48$, where the true wave is about 0.05. \lab{NUMERICAL}
```

### 2. Follows from the last change

"There" would now point at the wrong thing.

Find:

```latex
Whether some other rule that uses only the order can be exact and quiet there is open.
```

Replace with:

```latex
Whether some other rule that uses only the order can be exact and quiet at a wall is open.
```

### 3. The summary overclaims

Same fault as the oscillating mass. It also says that a mass differing from place to place "can't yet" be handled, though the records cross a wall by rebuilding positions.

Find:

```latex
\textbf{In short.} A mass that changes in time can be handled quietly, exactly in $D=2$ and roughly in $D=4$. A mass that differs from place to place for ever can't yet.
```

Replace with:

```latex
\textbf{In short.} A mass that switches a few times, or drifts one way, can be handled quietly in flat spacetime. The average is exact in $D=2$ and rough in $D=4$. A mass that goes up and down for ever, in time or from place to place, makes this rule noisy.
```

### 4. "What we add" (noise.tex)

Same fault.

Find:

```latex
A rule for a mass that changes in time, using only the order and the local mass, with a limit on what any exact rule can do (Section~9).
```

Replace with:

```latex
A quiet rule for a mass that switches or drifts one way in time, using only the order and the local mass, with a limit on what any exact rule can do (Section~9).
```

### 5. "Limits" (noise.tex)

Same fault as the oscillating mass.

Find:

```latex
Section~9 lets it change in time, within limits, but not from place to place.
```

Replace with:

```latex
Section~9 lets it switch a few times or drift one way, but not go up and down for ever, in time or from place to place.
```

### 6. First open question (noise.tex)

Same fault.

Find:

```latex
Section~9 has one for a mass that changes in time. For a wall standing still we have none that uses only the order,
```

Replace with:

```latex
Section~9 has one for a mass that switches a few times or drifts one way in time. For a wall standing still, or a mass that goes up and down for ever, we have none that uses only the order,
```

### 7. The de Sitter kernel is right only for a while, and isn't quiet

The paper says that a rule told H "can do better". I rederived the kernel. Its average is right only for Hτ below about 7.67. At every τ > 0 its mean square is infinite. Reason below. Nobody has checked my argument, so have it read, or cut the sentence.

Find:

```latex
A rule that's told $H$ can do better: in two-dimensional de~Sitter space there's a kernel of the count and $H$ with the right average.
```

Replace with:

```latex
Telling the rule $H$ helps less than it seems. In two-dimensional de~Sitter space exactly one kernel of the count and $H$ has the right average, and only while $H\tau$ is below about 7.6. Its values grow like a factorial of the count, so strictly its mean square is infinite.
```

### 8. Section 6 makes K_m look safe (noise.tex)

It calls K_m approximately right and quotes 0.009 at mℓ = 0.3. Section 9 says that at the same mℓ the error reaches 15% of the signal, then passes it. A reader who stops at Section 6 is misled.

Find:

```latex
compared with its size at $\tau=0$, which is $m^2/8\pi$, is 0.009 at $m\ell=0.3$ and 0.09 at $m\ell=1$. \lab{NUMERICAL}
```

Replace with:

```latex
compared with its size at $\tau=0$, which is $m^2/8\pi$, is 0.009 at $m\ell=0.3$ and 0.09 at $m\ell=1$. \lab{NUMERICAL} That sounds small, but for long waves the error adds up with time, and in the end it passes the signal (Section~9).
```

### 9. "Two programs agree on what follows" isn't so

The third referee didn't rerun the wall. The comparison with one average-mass kernel is theirs alone, and so are the late times at which noise passes signal. Also, the rule in D = 4 needs m² = μ(x) spelled out.

Find:

```latex
With $K_m$ from~(\ref{k4}) in place of $k_\mu$, the same formula runs in $D=4$. Two programs that share no code agree on what follows, for one switch and one drift that double the mass squared, and with a smeared source and detector. \lab{NUMERICAL}
```

Replace with:

```latex
With $K_m$ from~(\ref{k4}) in place of $k_{\mu(x)}$, and $m^2=\mu(x)$, the same formula runs in $D=4$. We tried one switch and one drift that double the mass squared, with a smeared source and detector. Two programs that share no code agree on the size of the average's error, and on the noise up to $m\tau=20$ for the switch and 16 for the drift. The rest of the list comes from one program. \lab{NUMERICAL}
```

### 10. The error quoted is at a kind moment

The numbers match the record (1.79, 0.16, 0.046) but they need "switch half way". The same record calls that column "kind" and has 0.83 for the same spacing at a worse moment. And from mℓ = 1 to 0.5 the error falls 11 times, where ρ^(−1/2) gives 4.

Find:

```latex
\item The average is wrong at fixed density, and the error falls roughly as $\rho^{-1/2}$. After a switch from $m$ to $\sqrt2\,m$ it's 1.8 times the signal at $m\ell=1$, 0.16 times at $m\ell=0.5$ and 0.046 times at $m\ell=0.25$, at $m\tau=12$.
```

Replace with:

```latex
\item The average is wrong at fixed density. Once $m\ell$ is below about 0.5 the error falls roughly as $\rho^{-1/2}$. With a switch from $m$ to $\sqrt2\,m$ half way, it's 1.8 times the signal at $m\ell=1$, 0.16 times at $m\ell=0.5$ and 0.046 times at $m\ell=0.25$, at $m\tau=12$. It's worse sooner after a switch: with the switch at $mt=20$ and $m\ell=0.5$, it's 0.83 times the signal at $m\tau=30$ and 0.25 times at 40.
```

### 11. "5 to 10 times later" needs its basis

It's for the switch only. At mℓ = 0.71 and 0.5 the late times (45 and beyond 80) come from an integral that drops some correlations. The runs didn't reach them. The record also says that noise isn't the first thing to fail.

Find:

```latex
\item Noise passes the signal 5 to 10 times later than if the mass is added step by step.
```

Replace with:

```latex
\item After a switch, noise passes the signal 5 to 10 times later than if the mass is added step by step. The later times come from a formula for the main part of the noise, not from runs. At the densities tried, the error in the average passes the signal sooner still.
```

### 12. Theorem C is missing conditions

The record's rule sees labels at y, at x and between them. The last step of its proof uses that. The section also requires μ ≥ 0, so it needs A ≤ μ₀. And the supremum of G_μ² needs a range.

Find:

```latex
In $D=2$, suppose a rule sees $\mu$ only on the elements, but may also know every position. Ask that its average be exactly right for \emph{every} smooth $\mu$ with $|\mu-\mu_0|\le A$, where $\mu_0>0$. Then for every $s<\kk$ there's one such mass for which the mean square, divided by $1+\sup G_\mu^2$, is at least $e^{s\tau}$ at a sequence of ever later times, where
```

Replace with:

```latex
In $D=2$, suppose a rule for $K(y,x)$ sees $\mu$ only at $y$, at $x$ and on the elements between them, but may also know every position. Ask that its average be exactly right for \emph{every} smooth $\mu$ with $|\mu-\mu_0|\le A$, where $0<A\le\mu_0$. Then for every $s<\kk$ there's one such mass for which the mean square, divided by 1 plus the largest $G_\mu^2$ between $y$ and $x$, is at least $e^{s\tau}$ at a sequence of ever later times, where
```

### 13. 0.117 doesn't give 0.07%

The cancellation is fine enough for the fourth digit to matter. At mℓ = 0.3 and mt = 100, I get 0.069% left over with 0.1174 and 0.103% with 0.117. The record's constant is 0.11743.

Find:

```latex
[0.117+
```

Replace with:

```latex
[0.1174+
```

### 14. A proved result that bears on this is left out

The records prove, with a referee, that in D = 2 a rule that's exactly right on every nearly flat sprinkling must be repeated insertion. Without that, the reader is left thinking that an exact quiet rule may be waiting to be found.

Find:

```latex
\cite[Section~3.1]{xds}, but its noise grows.
```

Replace with:

```latex
\cite[Section~3.1]{xds}, but its noise grows. There's a reason. In $D=2$, a rule whose average is exactly right on \emph{every} nearly flat spacetime has to be repeated insertion (\lab{PROVED}, in the \href{https://github.com/andrew-scorchsoft/physics/blob/main/explorations/changing-mass/referee-4/REPORT.md}{records}). So a quiet one must accept some error.
```

### 15. Open question on expanding universes (noise.tex)

As written, it doesn't say that the exact version is already ruled out in D = 2.

Find:

```latex
that isn't told how fast it expands?}
```

Replace with:

```latex
that isn't told how fast it expands?} In $D=2$ it can't be exactly right on every nearly flat spacetime (Section~9), so how small can its error be?
```

### 16. Missing credit for the link term in curved spacetime

I opened it. Equation (64) has the error term R_ab x^a x^b, and the paper says that it vanishes when the Ricci tensor is proportional to the metric. The sixth referee marks this KNOWN.

Find:

```latex
With matter or radiation in $D=4$, the strength of the link term is wrong too.
```

Replace with:

```latex
With matter or radiation in $D=4$, the strength of the link term is wrong too, as X, Dowker and Surya's calculation shows~\cite[eq.~64]{xds}.
```

### 17. Missing credit for earlier rules with a varying coupling

I opened both. Albertini and others, after eq. (5.13): each local potential "may vary from element to element". Hawkins, Rejzner and Zalel, remark (i) after Definition 2.3: the coupling can "vary from point to point". The section also isn't all in flat spacetime.

Find:

```latex
This section is in flat spacetime.
```

Replace with:

```latex
All of this is in flat spacetime, up to the warnings at the end. Others already let a coupling differ from element to element~\cite{albertini,hrz}. They add it by repeated insertion, and don't study the noise.
```

### 18. Two new references (noise.tex)

For the credit above. Titles copied from the papers.

Find:

```latex
\bibitem{bally}
```

Replace with:

```latex
\bibitem{albertini} E. Albertini, F. Dowker, A. Nasiri and S. Zalel, \emph{In-in correlators and scattering amplitudes on a causal set} (2024). \arx{2402.08555}, after eq.~(5.13).
\bibitem{hrz} E. Hawkins, K. Rejzner and S. Zalel, \emph{Causal set QFT from deformation quantisation} (2026). \arx{2611.38386}, remark after Definition~2.3.
\bibitem{bally}
```

### 19. Two meanings of μ, and "most masses"

Section 3 defines μ = m²/2ρ and writes the kernel as ½L_n(μ). Section 9 writes ½L_n(μ/2ρ) and calls it the kernel of Theorem 1. That's right, but only once you notice that μ has changed. And "most masses come from a Higgs field" is false as physics: most of ordinary matter's mass doesn't. "Limits" has it right.

Find:

```latex
Most masses come from a Higgs field, which can change. Here $\mu(z)\ge0$ is the mass \emph{squared} at the element $z$, and a rule
```

Replace with:

```latex
Most known elementary masses come from a Higgs field, which can change. From here on $\mu(z)\ge0$ is the mass \emph{squared} at the element $z$ (in Section~3, $\mu$ was $m^2/2\rho$). A rule
```

### 20. "How it was checked" (noise.tex)

The second program didn't run the wall.

Find:

```latex
A second program repeated the runs in $D=4$.
```

Replace with:

```latex
A second program repeated the runs in $D=4$, except for the wall standing still.
```

## Optional changes

### O1. Label the drift bound

It's proved in the records but has no label here.

Find:

```latex
(\href{https://github.com/andrew-scorchsoft/physics/blob/main/explorations/changing-mass/check-repairs/THEOREMS.md}{proof in the records}). Quiet doesn't mean accurate. After a switch, noise between two single elements can still outlast the signal.
```

Replace with:

```latex
(\href{https://github.com/andrew-scorchsoft/physics/blob/main/explorations/changing-mass/check-repairs/THEOREMS.md}{proof in the records}). \lab{PROVED} Quiet doesn't mean accurate. After a switch, noise between two single elements can still outlast the signal.
```

### O2. Point to the right result of Bhatt's

The reference list gives Proposition 10.1. The project's search says that the cost of a correct average is 10.2. I didn't open it.

Find:

```latex
Bhatt~\cite{bhatt} has
```

Replace with:

```latex
Bhatt~\cite[Proposition~10.2]{bhatt} has
```

### O3. Tell the reader that Theorem 16 is caught too

Otherwise (a) and the no-go look as if they clash.

Find:

```latex
\textbf{This is not a no-go for grainy spacetime.}
```

Replace with:

```latex
The rule of Theorem~16 is exact for all these masses, so it's noisy for some of them too. \textbf{This is not a no-go for grainy spacetime.}
```

### Others, without wording

- **After the no-go,** you could say that with A = μ₀ = m² its rate is the σ of Theorem 1(iii). It ties the two halves of the paper together.
- **In D = 4** the records prove that noise after one switch can't grow exponentially, and a referee has read the proof. The paper doesn't say so.
- **The fix for the massless wave.** On sprinklings at mℓ = 1, the third referee found that it cuts the total error after a switch from 0.85, 1.09 and 1.21 of the signal to 0.45, 0.32 and 0.51. The paper says only that it isn't in the rules above.
- **A mass that varies slowly in space and never changes in time** is noisy too, according to the records. The paper mentions only a wall.
- **The same overclaim sits outside the paper.** The records' README says "Yes for a mass that changes in time", and the pages built from the registry should be checked for it.

## What I didn't check

- The proofs in the appendices, and the old numbers in Sections 1 to 8. I read the main body once for clashes with Section 9, and found only those listed here.
- The runs in D = 4. I compared the paper with the reports and ran nothing. The only new sums I did there were for the massless wave.
- The proof that an exact rule in D = 2 must be repeated insertion. I read it and its referee's report, and didn't redo it.
- The no-go's proof line by line. I rederived the rate and read the proof for its conditions.
- The phase formula against exact waves, and the strength of the link term in an expanding universe. For those I rely on the sixth referee.
- Bhatt's paper, and any fresh search for earlier work.
- The placeholder for this reader, as asked.
