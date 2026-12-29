# What could an experiment see at fixed mass?

D259 · 29 December 2026 · Claude Code agent, experimentalist and falsifier. No specialist has checked this.

**Verdict.** Change a body's internal frequencies at fixed total energy and the $1/r$ clock shift around it does not move. That holds in ordinary gravity and in the closest scalar rival, for a stationary body with weak self-gravity. No laboratory clock can test it: the whole field of 10 kg is $4\times10^5$ times below the best resolution. Two other tests are far stronger.

- **The source test.** The Moon has already been used to ask whether nuclear and electronic energy attract like other energy. They do, to about one part in $10^{10}$ and $10^{7}$ by our conversion.
- **The response test.** What does depend on internal frequencies is how the body answers a tide. That extra field scales as $1/\omega^2$. It has been measured for Earth, the Moon and Jupiter, and now touched by clocks.

Neither supports vibration as the origin of gravity. The first removes room for it. The second is ordinary gravity.

## 1. What ordinary gravity says changes

INPUT: general relativity (GR) or Newton, universal coupling. The mass, centre and undisturbed shape are fixed, and walls are included.

| Piece of the outside field | Changes if only internal frequencies change? |
|---|---|
| Static $GM/rc^2$ | No. KNOWN. For stationary bodies the stress terms cancel once walls count ([SOURCE](../oscillating-phase/SOURCE.md)) |
| Breathing motion, exactly spherical | No outside change at all in GR. KNOWN (Birkhoff). A scalar field would radiate |
| Spin at fixed shape | Yes. It drags frames, falls as $1/r^3$, and a rate comparison of clocks at rest sees none of it at first order |
| Shape oscillations | Yes. A field at the mode frequency, falling as $1/r^{\ell+1}$ |
| Zero-point and thermal shape noise | Yes, with zero mean |
| **Induced field when another body raises a tide** | **Yes, even from the ground state** |
| Inside the body | Can change. Pressure gravitates locally, then the wall cancels it outside ([gr-qc/0510041v1](https://arxiv.org/abs/gr-qc/0510041), eq. 1.4) |

## 2. The response relation

Let $k_2$ be the geophysical Love number: the induced potential divided by the applied tidal potential at radius $R$.

**PROVED (non-relativistic).** Assume a non-rotating body with its centre held, in a spherically symmetric ground state, with velocity-independent forces that may include its own Newtonian gravity. Let $\omega_1$ be the lowest excited frequency a quadrupole can reach, and $I=\tfrac23M\langle r^2\rangle$. Then
$$k_2\;\le\;\frac{2GM\langle r^2\rangle}{R^5\omega_1^2}=3\,\frac{I}{MR^2}\,\frac{GM/R^3}{\omega_1^2}.$$

*Proof.* The tide couples through $F=\sum_i m_i\,\tfrac12E_{jk}x_jx_k$, with $E$ symmetric and traceless. Only kinetic terms fail to commute with $F$, so
$$\sum_n\hbar\omega_n|F_{n0}|^2=\tfrac12\langle[F,[H,F]]\rangle=\tfrac{\hbar^2}{2}\sum_i m_i\langle|E\mathbf x_i|^2\rangle=\tfrac{\hbar^2}{6}E^2M\langle r^2\rangle .$$
The static induced value is $|\delta\langle F\rangle|=2\sum_n|F_{n0}|^2/\hbar\omega_n\le 2(\hbar\omega_1)^{-2}\sum_n\hbar\omega_n|F_{n0}|^2$. Write $Q=-\lambda E$. Then $|\delta\langle F\rangle|=\tfrac12\lambda E^2$ and $\lambda=k_2R^5/3G$. Substituting gives the result. ∎

What follows:

- The left-hand sum depends on the mass distribution alone. **Multiply every internal frequency by $s$ at fixed mass distribution and fixed relative mode weights, and $k_2$ becomes $k_2/s^2$.** This is what the oscillations are indispensable for.
- By Cauchy–Schwarz, the ground-state quadrupole variance obeys $\langle F^2\rangle\le\hbar\sqrt{M\langle r^2\rangle\lambda/24}\;E^2$. A static measurement caps the quantum noise with no second coefficient. At high temperature the variance is $\tfrac12k_BT\lambda E^2$.
- A structureless point has $k_2=0$, and so does an ideally rigid ball.

**NUMERICAL** ([observe_response.py](observe_response.py)). Direct linear response agrees with the mode sum for four quantum wells. The bound is an equality for a uniform fluid ($3/2$). It gives 0.5210 against 0.5198 for an $n=1$ polytrope, and the exact value is 93.5% of the bound for an incompressible elastic ball. For Earth it gives 0.406 against a measured 0.301. Earth rotates and is layered, so that comparison is only illustrative.

**Prior work.** The parts are KNOWN: a double-commutator sum rule and Cauchy–Schwarz. [Chan et al., 1408.3789v2](https://arxiv.org/abs/1408.3789), eq. 4.5 and Table II, link the fundamental quadrupole frequency, a mass moment and the Love number by a variational estimate. [Kehagias and Riotto, 2607.26686v2](https://arxiv.org/abs/2607.26686), bound the *dynamical* Love number by the static one and the lowest frequency. In two web searches and these papers we did not find the inequality above. That is not a full search.

## 3. Ranking

Rows marked *source* or *weight* ask what happens if one form of energy gravitated with weight $1+\kappa$. The signal is for $\kappa=1$, so the ratio is roughly $1/\kappa_{\rm limit}$, barring cancellation between energy forms. Other rows give a measured value over its uncertainty. The two kinds should not be compared as if they tested the same thing. Run [observe_rank.py](observe_rank.py).

| Observable at fixed mass | Signal / uncertainty | Ratio | Kind |
|---|---|---:|---|
| Free fall Ti/Pt, nuclear binding | $8.6\times10^{-4}/2.7\times10^{-15}$ | $3\times10^{11}$ | weight |
| **Moon, Al/Fe active mass, nuclear binding** | $4.9\times10^{-4}/3.9\times10^{-14}$ | $1\times10^{10}$ | **source** |
| Free fall Ti/Pt, electron orbital motion | $\sim3\times10^{-6}/2.7\times10^{-15}$ | $\sim10^{9}$ | weight |
| **Moon, Al/Fe active mass, electron orbital motion** | $4\times10^{-7}/3.9\times10^{-14}$ | $1\times10^{7}$ | **source** |
| Saturn mode frequency read by its rings | 1860.75/0.03 °/day | $6\times10^4$ | GR, frequency |
| Earth $k_2$, laser ranging | 0.301/0.001 | 300 | GR, response |
| Moon $k_2$, GRAIL | 0.02416/0.00022 | 110 | GR, response |
| Jupiter $k_{22}$, Juno | 0.565/0.006 | 94 | GR, response |
| Beam shaken at 42 Hz, near field | 6.67/0.15 (its 2.3% offset taken as error) | 45 | GR, motion |
| Saturn mode amplitude, same wave | 1.389/0.035 (fit only; about 40% overall) | 40 (about 3) | GR, motion |
| Frame dragging, LARES and LAGEOS | 0.99/0.03 | 33 | GR, spin |
| Earth's core resonance in tidal gravity | 0.0179/0.0008 | 22 | GR, dynamic |
| Lab attraction, F/Br nuclear binding | $9.8\times10^{-4}/5\times10^{-5}$ | 20 | source |
| Clocks 692 km apart, whole tide | 0.95/0.11 | 8.6 | GR, response |
| Frame dragging, Gravity Probe B | 37.2/7.2 mas/yr | 5 | GR, spin |
| Jupiter $k_{22}$ minus hydrostatic value | 0.025/0.006 | 4, model dependent | GR, dynamic |
| Pulsar triple, Brans–Dicke at the Cassini limit | $3\times10^{-6}/0.9\times10^{-6}$ | 4 | scalar rival |
| Clocks, induced $k_2$ part alone | $0.25/0.11$ (our estimate) | 2 | GR, response |
| Lab swap: pure $^{178m2}$Hf (not obtainable in bulk) | $1.5\times10^{-5}/1.2\times10^{-5}$ | 1 | source |
| Lab swap: chemical, H₂+O₂ | $1.5\times10^{-10}/1.2\times10^{-5}$ | $10^{-5}$ | source |
| **Clock at 0.2 m from 10 kg, the entire field** | $1.9\times10^{-26}/7.6\times10^{-21}$ | $2\times10^{-6}$ | source |
| Lab swap: 1 eV per atom | $2\times10^{-11}/1.2\times10^{-5}$ | $2\times10^{-6}$ | source |
| Lab swap: flywheel rim | $10^{-11}/1.2\times10^{-5}$ | $10^{-6}$ | source |
| Lab swap: steel heated 100 K | $6\times10^{-13}/1.2\times10^{-5}$ | $5\times10^{-8}$ | source |
| Lab swap: elastic strain | $10^{-13}/1.2\times10^{-5}$ | $10^{-8}$ | source |
| Lab swap: 1 kJ of light in 10 kg | $10^{-15}/1.2\times10^{-5}$ | $10^{-10}$ | source |

The laboratory energy densities are order-of-magnitude inputs, not sourced. Swaps use 11.6 ppm, the best single claim for $G$. Published values of $G$ spread by about 500 ppm ([Nature commentary](https://www.nature.com/articles/d41586-018-06028-6.pdf)). A modulated swap could beat an absolute $G$ measurement, but needs a gain of $10^5$ even for chemistry. For the benchmark sphere, an induced clock shift from a 10 kg neighbour is $3\times10^{-43}$, and the ground-state shape noise is $8\times10^{-46}$ at 0.2 m.

## 4. The numbers and their limits

- **Moon as source.** [Singh et al., 2212.09407v1](https://arxiv.org/abs/2212.09407), Table 1 and §3, give $3.9\times10^{-14}$ for the active/passive mass ratio of Al against Fe. If crust and mantle attracted each other unequally, the Moon would push itself along. The limit assumes a two-layer Moon and includes the authors' factor of five for such assumptions. We converted it with [AME2020](https://www-nds.iaea.org/amdc/ame2020/mass_1.mas20.txt) binding energies. The electron row uses [Carlip, gr-qc/9909014v1](https://arxiv.org/abs/gr-qc/9909014), eqs. 8 and 10, with Fe scaled from Cu.
- **Weight.** [MICROSCOPE, 2209.15487v1](https://arxiv.org/abs/2209.15487): $[-1.5\pm2.3\pm1.5]\times10^{-15}$. This tests passive mass. Action and reaction must hold before it constrains sources. We treated the alloys as pure Ti and Pt.
- **Laboratory source.** Kreuzer's $5\times10^{-5}$ is quoted from [Will, 1403.7377v1](https://arxiv.org/abs/1403.7377). We did not open the original.
- **Clocks.** [2611.14293v2](https://arxiv.org/abs/2611.14293) fits $0.95\pm0.11$ of the predicted tide over 353 days. The M2 amplitude is $4.77\times10^{-18}$, of which ocean loading is $1.42\times10^{-18}$. A second pair gives $0.96\pm0.27$ ([2612.26534v1](https://arxiv.org/abs/2612.26534)). Holding $h_2=0.606$ and the ocean model fixed, we get $k_2=0.25\pm0.11$. With $k_2=0$ the first fit should have returned 0.69. This uses M2 to stand for the full template, so it is rough. Clock resolution is from [2109.12238](https://arxiv.org/abs/2109.12238).
- **Earth's response.** [Rutkowska and Jagoda](https://ilrs.gsfc.nasa.gov/lw16/docs/papers/sci_9_Rutkowska_p.pdf) get 0.3016 and 0.3006 from two satellites, with formal errors of 0.0001. We use 0.001. [Ducarme et al.](https://www.eas.slu.edu/GGP/fullpapers/ducarme_etal_fcnperiod_ggp07.pdf) find gravimeter factors of 1.1546 (O1) and 1.1367 (K1), with 0.1% calibration error and about 0.05% internal precision. The gap traces an internal resonance of 429.7 sidereal days (95% range 427.3 to 432.1).
- **Moon and planets.** Lunar $k_2$ is quoted in [2301.02476](https://arxiv.org/abs/2301.02476), §2.2. Jupiter is from [Idini and Stevenson, 2102.09072v1](https://arxiv.org/abs/2102.09072), who read the 4% deficit as a dynamic tide. [Lainey et al., 2603.01796](https://arxiv.org/abs/2603.01796) warn that satellite-dependent fits remove the need for it. Do not count it as secure.
- **Saturn.** [1811.04796](https://arxiv.org/abs/1811.04796) gives the pattern speeds. [2502.19265](https://arxiv.org/abs/2502.19265), Table 6 and §4.1, gives amplitudes and the 40% figure. Free ring particles respond to a planet's internal vibration.
- **Others.** Shaken beams [2201.03420](https://arxiv.org/abs/2201.03420). Frame dragging [1910.09908v2](https://arxiv.org/abs/1910.09908) and [1105.3456v1](https://arxiv.org/abs/1105.3456). Pulsar triple [2005.01388](https://arxiv.org/abs/2005.01388), eq. 17, with an assumed sensitivity of 0.15 and the Cassini limit from Will, Table 4. Neutron-star tides are left out: [1805.11579](https://arxiv.org/abs/1805.11579) gives $\tilde\Lambda=300^{+420}_{-230}$ (90%), about $2\sigma$.

## 5. The largest effect, and has it been seen?

Among static changes to the outside field in ordinary gravity, the induced tide is the clearest one set by internal frequencies. Its clock-rate size at the surface is $2.6\times10^{-15}$ on Jupiter (raised by Io), $1.2\times10^{-17}$ on Earth and $6\times10^{-18}$ on the Moon. **It has been measured**, by spacecraft and satellite tracking, at 90 to 300 times its uncertainty. No clock paper we opened isolates it.

Pairing a clock with a gravimeter would do so without knowing how far the ground moved. The gravimeter factor is $\delta=1+h_2-\tfrac32k_2$ and the clock factor is $\gamma=1+k_2-h_2$, so $k_2=2(2-\delta-\gamma)$. These Love-number combinations are KNOWN and appear in 2612.26534, Methods.

## 6. Which experiment matters most?

**For the origin of gravity: the active-mass test.** Lunar ranging leads the only laboratory result by nine orders of magnitude.

- *Null, as now.* Internal energy of every tested kind sources gravity by its amount. Swapping oscillating matter for quiet matter of equal energy changes nothing. An oscillation theory must then reproduce this exactly, and so becomes a rewriting unless it predicts something else.
- *Non-zero.* Total energy would not be the source. The fixed-mass theorem would fail and so would action and reaction. This is the single result that would most change our answer.

A better crust, mantle and core model is the cheap next step, since the authors' factor of five is about modelling. [Fragkos and Pikovski, 2503.16198v1](https://arxiv.org/abs/2503.16198), propose laboratory successors.

**For the response: one planet at two forcing frequencies.** Idini and Stevenson's Table 2 predicts shifts in Jupiter's $k_2$ of $-4\%$ at Io's frequency and $-2\%$ at Europa's. The authors expect only a $1\sigma$ detection for Europa from Juno's extended mission (§4), so this probably needs a later orbiter. We found no such result. A frequency-dependent $k_2$ that matches independent mode frequencies would confirm ordinary dynamics. A mismatch would point first to the interior model, not to new gravity.

**Extra interaction or origin?** A signal in the pulsar triple, or any $\kappa\ne0$, would show an *extra* coupling. None would show where the $1/r$ field comes from. Every GR row above assumes that field.

## 7. A forecast the lead could freeze

For the Moon, with elastic $k_2\approx0.0235$ (our 3% allowance for slow creep) and $I/MR^2=0.3927$, section 2 gives a lowest quadrupole mode period of **at least 918 s**. If the bound is as nearly saturated as for Earth or better, the period lies between 918 and 1070 s. A shorter period would break the relation or its assumptions. Rotation and a liquid core with slow gravity modes are the weak points.

I did not look up the lunar value, but I recall models near 1 mHz. So this is not blind for me, and the lead should not call it so.

**Left open.** Does the inequality survive rotation, where the mode weights can change sign? Can the lunar limit be separated by energy form using the core as a third material?
