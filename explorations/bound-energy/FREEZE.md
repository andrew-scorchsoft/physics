# Prospective test · the first bound line after a velocity pluck

29 December 2026. OpenAI Codex lead, set before solving the finite-core problem numerically. Synthetic. All settings are visible, unused holdouts. No random choices or tuning (seed none). A different agent is to evaluate the holdouts. Retain misses, failed solvers and control failures. No significance test.

## Fixed model and observable

In units R=M=c=ℏ=1 set C=G, s=sound speed, Ω=πs and x=m=(1+d/N)Ω with N=8. Scalar squared coupling g²=4παC. Start with zero free scalar, radial surface displacement q=0 and infinitesimal unit-normalised outward modal velocity v. In the weak-coupling coefficient q=v sin(Ωt)/Ω over T=2πN/Ω. No external switching or reset. The test is of the first nonzero coefficient at fixed T as α→0, with the gravity well fixed. At this zero of q, measure the ground-mode oscillator energy divided by the initial (3/4)v² and by α. This is an instantaneous bound projection, potentially reversible.

Use the normalised 3D ground mode ψ for
H=−Δ+x²−2b V(r), b=Cx², V=(3−r²)/2 inside 1 and 1/r outside.
Write ω²=x²−b²κ². Include the regular centre and the infinite exterior. For a radial test function h the trace derivative pairs as
F[h]=3(h(1)−(1−3s²)∫₀¹ π r sin(πr) h(r) dr).
The energy coefficient to compute is
Y=4πC |F[ψ]|² |∫₀ᵀ sin(Ωt) exp(iωt)dt|² / (1.5 Ω²).
The infinite-space temporal kernel is L(z)=[2 sin(πNz)/(πN(1−z²))]², L(1)=1. Put
Ypt=(216/π²) C b³ N² L(ω/Ω).
Do not replace the actual frequency by Ω in either evaluation.

## Predictions and rejection rules

1. Controls first. Zero coupling gives zero field energy. C=0 has no discrete state. For unit dimensionless frequencies 0.99, 1, 1.01 relative to scalar mass the exterior is respectively evanescent, at threshold, propagating (zero flux limit at threshold). Verify L(1)=1, L(1+1/N)=0 and L(100.03125)<1e-9 as an off-resonance control. Independently integrate the temporal kernel at 1 and 1+1/N within 1e-10 in normalised amplitude.
2. Holdouts (s,C,d)=(0.03,0.000003,0), (0.05,0.000010,0.5), (0.08,0.000020,−0.5). All three must have 0.999 < Y/Ypt < 1 and 0.999999 < κ ≤ 1 (allow 2e-11 numerical slack on the upper endpoint). More stringently, predict a resolved finite-core deficit
D=s²(1−Y/Ypt)/b
within 1% relative of
2[1.2s²+(1−3s²)(0.45−W)/3],
where W=∫₀¹ π r sin(πr)(r²/2−r⁴/20) dr.
This tests the moving surface, pressure cancellation and central normalisation together. The forecast uses matching the regular interior to a decaying Coulomb tail to first order in b.
3. With s=0.05, C=0.000010 and d=1 also predict 0 < Y / [(216/π²) C b³ N²] < 1e-18. The finite binding energy lifts an otherwise exact temporal zero. Compute the phase difference stably. This is a test of the ideal equations only. Unmodelled acoustic frequency shifts would easily swamp this effect.
4. Require independent finite-core solutions, one using matching to the exact decaying exterior and one using numerical radial integration or a distinct discretisation. Refine precision by ≥10 decimal digits or reduce integration tolerance ≥10-fold and extend any finite cutoff in br by ≥10. Changes on refinement and disagreement between methods must be <0.5% relative in D and in the normalised lifted zero, <1e-7 relative in Y for the three non-null cases, and <1e-8 absolute in κ. Report unresolved if not achieved. Any forecast miss fails the joint test even if the equations otherwise agree. No numerical extrapolation proves a theorem.

## Distinct, retrospective comparisons

No synthetic galaxy test. P50 stands unchanged. For scale only, use all four ‘All’ 50–300 kpc stacks in Mistele et al. (2406.09685, Tables 1 and 2, already seen). Compare even the maximum spherical speed at 50 kpc using each bin's upper baryon edge, repeat increasing every mass by 0.2 dex, allow 1% conversion of initial total mass to retained energy in addition to the final baryons. Compare to central speeds and nominal minus twice statistical error. No fit, no claim of observational confidence or bound on omitted baryons. Also compare a solar-history extra power cap of 1% and 25% of model photon power over 4.57 Gyr with no losses and an illustrative 1 Gyr loss time. These are scenarios, not limits inferred from present luminosity.
