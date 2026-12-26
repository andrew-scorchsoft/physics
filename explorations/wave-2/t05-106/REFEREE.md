# Referee report on T05-106

By a fresh AI agent, 26 December 2026. It had no part in the work, attacked the claims before opening the folder, and is not a human specialist. Units H = c = hbar = 1.

## Verdict: holds with changes

- **Claims 1 and 3 hold.** I read the proof line by line and found no gap. An argument I made before opening the folder reaches the same place by another route.
- **Claim 2 holds only with its conditions stated.** The version sent to me leaves out that the response shares the symmetry. Without that it is false.
- **Claim 4 is true for one particular packet, not for "a packet of wavenumber k".** The README's headline reading of it, that any response to fine detail is suppressed by about exp(-k/2H), is **false**.
- **Claim 6 ("not settled") can be settled, and the answer is yes.** On the expanding half alone a causal spin-2 response with finite, invariant decoherence exists. I give one. So the way out is real there, not "a small gap". Nobody has checked my example yet.

## My attack before opening the folder

1. *A decoherence form that acts like local white noise.* For a scalar source, D = integral of b^2 is invariant, finite and lets a local record work. If a spin-2 version existed, claim 1 would fail. It doesn't. In a contracting patch, at fixed comoving k, every unitary spin-2 wave is a sum of e^{+-i k eta cosh t}. So any functional bounded by D has no frequencies between -k and k. A function with a frequency gap can't vanish on a half-line unless it is zero. Causality makes it vanish for all late eta. So it is zero. This supports claim 1 without using blind sources, but it assumes the list of unitary representations, which the author's proof doesn't need.
2. *The same argument on the expanding half.* There causality only gives a finite interval of eta, so the argument stops. That suggested a counterexample, and I found one (below).
3. *A trace-driven response that picks out a frame.* This breaks claim 2 as sent.

## Claim by claim

### Claim 1. PROVED. Holds

Checked: read line by line, plus my own route above, plus my own code for parts (`referee/check_proof.py`).

| Step | Follows? |
| --- | --- |
| Rescaling, X.xi > 0 is the contracting half and contains its own past | Yes |
| Lemma 1 (infinite past). Pieces cost e^{-q\|t\|}, there are e^{3\|t\|} of them, q > 3 | Yes. Invariance of D gives one constant for all pieces, because the comoving frame is only boosted by a bounded amount inside a small region. The answer doesn't depend on the potential, for the reason given |
| Lemma 2. Blind sources are smooth and fall like e^{-(l+2)\|t\|} at both ends | Yes. The Fourier transform cos(k eta)/k is right and only the fast-falling solution appears |
| C\*C eigenvalue (l-1)l(l+1)(l+2) | Yes. Redone by hand for helicity 2 |
| Lemma 3 (blindness) | Yes. At these whole-number points the representation is reducible, so "one form only" needs care. The script's calculation allows handed forms and finds one. A cross-check: the infinite-dimensional part contains three-sphere harmonics (n, m) with \|m\| <= 2 only, at a real lambda >= 5/2. As I recall the list of unitary representations, none looks like that. I didn't open a source for the list |
| Step 2, electric potentials | Yes. f'' - k^2 f checked separately from the Ricci tensor |
| Step 3, near eta = 0 | Yes. eta^{-3} regions times eta^4, integrated d eta/eta, is finite |
| Step 4, density | Yes. The spherical Bessel series reaches every power from eta^0 up, after dividing by eta^2. My own fit of an unrelated smooth function, with two derivatives, on 20 blind waves has error below 1e-4 |
| Step 5, momenta near 0 | Yes. Causality limits the shift y, so the eps^3 bound works |
| Theorem 1 | Yes. b - c_n is traceless, c_n misses the past of K, so the law doesn't change |

**It can probably be made stronger.** The proof says it is unknown whether every compact traceless source is C\*(W). On de Sitter space this should follow from a known fact. The sequence (vectors, traceless tensors, Weyl tensors, traceless tensors, vectors) resolves the conformal Killing fields. [Gover and Peterson, math/0408229](https://arxiv.org/abs/math/0408229), say in the introduction that the complex "is locally exact and extends to give a resolution". The obstruction is then the third compactly supported cohomology of R x S^3, which is zero because the first cohomology of S^3 is zero. If someone writes that out, the "supported in that patch or C\*(W)" condition goes. I haven't written it out in full.

### Claim 2. PROVED if reworded

Corollary 1 is right. Its proof is neat: fix the source, and treat the *record* as the traceless test source. That is why the trace of the matter doesn't matter. But it needs three things the claim as sent, and partly README claim 2, leave out:

- the mean response is unchanged by the de Sitter group (README has this, the claim sent to me doesn't);
- it is causal (README leaves this out);
- D is finite, invariant and continuous on **all** conserved sources, with trace too (README leaves this out; the setting only gives D on traceless ones).

**Without the shared symmetry it is FALSE.** Take D(b, b) = integral of (tr b)^2. Let the mean metric shift be (tr b) n_mu n_nu, with n a fixed field of cosmic observers. It is linear and causal. By Cauchy-Schwarz it meets the trade-off with noise M(a, a) = (1/4) integral of (a^{mu nu} n_mu n_nu)^2, which is finite. Its Weyl tensor isn't zero. This doesn't touch Claim 1, since it depends on the trace only.

### Claim 3. PROVED. Holds

The helicity weights 1 : (1/2 - lambda)/(1/2 + lambda), the blind waves, the need for l >= 2 and the powers of eta all check. "The same as claim 1" includes the condition on the source: in the patch, or dF with F of compact support.

### Claim 4. PROVED for one packet. FALSE for packets in general

The proof of Theorem 2 is right for the packet it names: a Gaussian in time, centred where the physical wavenumber is q, **with width sqrt(q) in k eta**. (The exponent uses this *physical* wavenumber, not the comoving one. The mass measure must have at most power growth.)

The exponent comes from the choice of width. A Gaussian of width w has a factor of about exp(-w^2/2) at the lowest frequency the waves have. Setting w^2 = q gives exp(-q/2). Other widths give other answers (`referee/expanding_half.py`, graviton kernel, amplitude per unit norm):

| q = k/H | w = 1 | w = 3 | w = sqrt(q) |
| --- | --- | --- | --- |
| 20 | 1.1 | 0.04 | 2.6e-4 |
| 80 | 1.1 | 0.04 | under 1e-16 |
| 320 | 1.1 | 0.04 | at rounding error |

So this is the ordinary statement that a slowly changing source doesn't shake waves of short wavelength. It isn't a limit set by the horizon.

**Flat limit.** The README says the escape goes to zero as the horizon goes to infinity. The bound does so only because the packet's lifetime, 1/sqrt(kH), goes to infinity too. For a packet of fixed lifetime T the amplitude tends to a non-zero number, about exp(-(kT)^2/2). The exact flat-space theorem of wave 1 gives zero. Theorem 2 doesn't recover it.

### Claim 6. Settled, by example: a causal response exists on the expanding half

**Example.** Take B_i, X.xi and f^{ij} as in PROOF.md section 2. Let f be smooth, compact, transverse and traceless on the boundary at the infinite future. Let G be a smooth function of compact support in a < v < b, with a > 0. Define

F_{mu nu}(X) = integral d^3x' f^{ij}(x') B_i B_j G(X.xi(x')), and g(b) = integral of F.b over eta < 0.

- **Causal.** With tau = -eta, X.xi = (tau^2 - r^2)/(2 tau). So F is zero for tau < 2a, and otherwise lives in r^2 < tau^2 - 2a tau. That is inside the past of the compact set {tau = 2a, |x| <= R_f + a}, where R_f is the size of f. (Because sqrt(tau^2 - 2a tau) <= tau - a.)
- **Bounded by a finite invariant D.** Write G as a Mellin integral of v_+^{-7/2 - i nu}. Each v_+ power is a mix of (v + i0) and (v - i0) powers, and those are exactly the massive spin-2 waves with m^2 = 9/4 + nu^2. At helicity 2 the transform is elementary: phi(tau) = 2 pi tau times the integral of e^{-ikz} v^2 M(v) dz, with v = (tau^2 - z^2)/(2 tau) and M' = G. The coefficients of the normalised waves are the Mellin transform of v^2 M, times factors of size at most a constant. They fall faster than any power of nu. So |g(b)|^2 <= c D(b, b), with D a power-weighted sum of ordinary massive spin-2 kernels, inside the paper's own family.
- **Not zero** on traceless sources with transverse waves.
- **A complete classical model.** Let the record be g(J) plus Gaussian noise of variance s^2, and the coherence exp(-D/2). It is consistent once s^2 >= c/4.

Checks: the one-dimensional formula against a direct integral, the wave expansion at three times (error falling to 3e-6, 4e-5 and 7e-4 as heavier fields are added), and the decay of the coefficients. Status: a short derivation with NUMERICAL support, by me, **unrefereed**.

It doesn't contradict Theorem 1. Continued to the other half, F spreads outside the past of K, so it isn't causal on the whole space.

**It isn't exponentially small at short wavelength.** With G narrow (width about 1/k) and a packet lasting a fifth of a Hubble time, the response divided by its largest allowed value is:

| k/H | 10 | 20 | 40 | 80 |
| --- | --- | --- | --- | --- |
| response / bound | 0.38 | 0.33 | 0.27 | 0.22 |
| exp(-k/2H) | 7e-3 | 5e-5 | 2e-9 | 4e-18 |

**Still open:** whether such a response can also share the symmetry. My example picks out a place. The author's Theorem 1 doesn't assume a symmetric response, so the example does show that Theorem 1 fails on the expanding half.

## Points I was asked to press

- **Infinite past.** Sound. This was the likeliest place for a gap, and Lemma 1 plus step 3 deal with it.
- **Density of blind sources.** Sound, including u(0) not zero.
- **Static masses.** No contradiction. Losing coherence isn't a record. D bounds the coherence from below, and Theorem 1 says later sources can undo the loss.
- **Flat limit.** Theorem 1 agrees with flat space. Theorem 2 doesn't recover it (above).

## What must change

1. README, short answer: "There may be a small gap" and "any response to fine detail is suppressed by a factor like exp(-k/2H)", with the 1 mm figure. Remove, or limit to the named packet and give its lifetime. Remove "As the horizon goes to infinity, it goes to zero".
2. README claim 4: state the packet, its width sqrt(k/H) in phase and its lifetime. Say that shorter packets aren't suppressed.
3. README, "The size of the gap" and "What this doesn't say": the table is about one family of packets. "It couldn't give a force that depends on where things are within a laboratory" doesn't follow. Mark it FALSE as an inference.
4. README claim 6 and PROOF.md section 5, "What is not proved": a causal response exists (example above), once a fresh referee has checked it.
5. README claim 2: add "causal" and "D finite on sources with trace too". Any registry text must include that the response shares the symmetry.
6. PROOF.md, remark after the key proposition: add the cohomology argument, or cite it as a likely route.
7. README, "Check it": the first script took about 2.5 minutes for me, with the second running at the same time.

## Their scripts

Both run and pass, and the numbers in the README and LOG match. Section 5 of `verify.py` tests only the width sqrt(q). Its planted "fast" packet, which isn't suppressed, already hinted at the problem. LOG section 9's "inconclusive" one-half test is what my example would lead you to expect.

## Earlier work

Opened on 26 December 2026:

- [Sun, 2111.04591](https://arxiv.org/abs/2111.04591), eqs (4.55) and (4.56): the helicity weights. Quoted correctly. KNOWN.
- [Bonifacio and others, 1812.08167](https://arxiv.org/abs/1812.08167), section 3.5: "a result of relative signs between the helicity components". Quoted correctly. They "expect" non-unitarity by a continuity argument, not a proof.
- [Danielson, Satishchandran and Wald, 2301.00026](https://arxiv.org/abs/2301.00026), eq (4.9): the scaling is quoted correctly.
- [Strohmaier and Witten, 2303.16380](https://arxiv.org/abs/2303.16380), abstract and introduction: the timelike tube theorem, A(U) = A(E(U)). **Worth citing.** It is the nearest general theorem I found to the density step, which says sources outside the past of K already span everything. It doesn't give that step: the timelike envelope of a late slab doesn't reach back before the slab. It is about algebras of quantum fields, not classical records.
- [Gover and Peterson, math/0408229](https://arxiv.org/abs/math/0408229), introduction only: the complex mentioned above.

Seen in search results, not opened: [Bros and Moschella, gr-qc/9511019](https://arxiv.org/abs/gr-qc/9511019), a Reeh-Schlieder theorem for de Sitter free fields. That is density with complex coefficients, which is weaker than the real density needed here.

Searches (web and arXiv's API, 26 December 2026): classical gravity with a de Sitter-invariant decoherence kernel; postquantum gravity with a cosmological horizon; Reeh-Schlieder and time-slice for generalised free fields in de Sitter; timelike tube theorem; conformal deformation complex; "classical-quantum" with "de Sitter". We found no earlier example of claims 1 to 3. I didn't search GitHub or go through citing papers.

## What I didn't check

- Every algebra line of Lemma 2 part 3 for helicities 1 and 0. I relied on the author's exact check.
- Lemma 1 of wave 1's t05-34, beyond reading it: it is Cauchy-Schwarz on the joint state and is fine.
- Claim 5 (that every invariant D is in the family). It stays a CONJECTURE.
- The neighbouring folder's proof. I didn't read its referee report.
