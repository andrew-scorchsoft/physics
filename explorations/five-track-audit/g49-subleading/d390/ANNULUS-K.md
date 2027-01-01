# D390: the annulus constant k

1 January 2027. Claude Opus 5.6. Takes up the open item of [RHO-PARTNERS](RHO-PARTNERS.md) §4. Sources opened: SWY 2602.21281v1 (A.22–A.29), App. B.1–B.10; MSV 1907.10632v2 §2, pp. 15–18; LSWY 1503.02077v3 contents and §3. Script: `check_annulus_k.py` (about 1 min). No specialist and no second agent has checked this.

## Verdict

- **k = 0 on the whole interior chain**, for D′ and, separately, for the matter (trace) vertex. PROVED as a Stokes statement (§2, §5). The correlators behind it were checked on the actual annulus.
- **Spurious poles leave no constant once the vertical walls are kept.** Leave a wall out and you get a number of ordinary size, which depends on the section. It is not a candidate for k.
- **Full k = 0 is CONDITIONAL** on (a) local-coordinate segments that sew as MSV require, (b) the mark bubble at a D(-1) edge acting as a shift of ξ¹, and (c) the same at a D3 edge at small k∥. (c) has not been computed by anyone here.
- The interior zero follows from BRST exactness. It closes the "jumps" loophole and says nothing about (a)–(c).

Nothing here gives E_avg a non-zero value, and c_half is still undecided.

## 1. What was computed

Two boundary points, w at 0 and w† at v=iy, on the doubled torus with τ=iT. Every case is done with the second boundary on the D(-1) and on the D3. Since y runs over (0,T), this covers both orders of w and w†.

The correlator has all branches of both picture changers (PCOs): c∂ξ, e^φG with G summed over six DD and four ND directions, and the e^(2φ)b terms. It includes the twisted ND propagator, its determinant and the spin fields, for spin structures ν=2,3,4. ν=1 vanishes by [ODD-SPIN](ODD-SPIN.md).

| Check (each ν, both boundary types) | Result |
|---|---|
| ND twist weight and ∂_v, ∂_τ of the determinant from the stress tensor | 1/16; agree to 10⁻⁶ |
| ∂_r⟨X(r)X(r₂)b_τb_v w w†⟩ = ∂_τF_v − ∂_vF_τ | agrees, free PCOs |
| Attached PCOs, sum over ν | 0, as in D373 |

The second line tests all relative normalisations together.

## 2. The mark

D′=−Qχ_b, χ_b=−½(∂c−∂̄c̄).

**Mark antighost present.** One is enough to kill the superghost part. In a flat local coordinate two give zero. So with PCO positions that do not depend on the mark position p, the marked form is curvature times the unmarked form, at every modulus.

**No mark antighost.** This needs both PCOs to move with p. Then ∂ξ∂ξ meets the term −¼∂(e^(2φ)η∂η). RHO-PARTNERS took this contact from the disk. Here it is on the annulus:

    ⟨[∂ξ(r₁)∂X(r₂) − ∂X(r₁)∂ξ(r₂)] b_τb_v w w† ∂c(p)⟩
        = −¼⟨∂ξ(r₁)∂ξ(r₂) b_τb_v w w† ∂(e^(2φ)η∂η)(p)⟩.                            (1)

NUMERICAL: holds for each ν at generic points. The short-distance part is the disk contact. The theta functions add no further term.

**Consequence (PROVED).** Let the PCOs depend on p, τ and v in any way, with vertical steps. At fixed (τ,v) the marked form is the exact derivative of the form built on χ_b. A vertical step uses ξ(r)−ξ(r′), which does not depend on the path, even if the path crosses a spurious pole. Discs cut out round spurious points are filled by another section and a wall. The integral therefore depends only on the PCO data at the ends of the chain. What remains is the winding of the mark's phase.

**Euler weight.** That winding gives n/2−χ. Here χ=0 and n=2, so e=1. Across a neutral seam the cubic carries ½ and the one-leg annulus ½, so ξ¹ exchange also has weight 1.

## 3. Spurious poles

For picture −1 legs the poles sit at θ_ν(r₁+r₂−v)=0.

**In the mark fibre.** Let both PCOs ride with the mark, r_i=p+d_i, inside a disc. At T=0.9, y=0.37 the ν=2 pole lies in that disc. I integrated the four-form between two circles and added both walls.

| | second boundary D(-1) | second boundary D3 |
|---|---|---|
| bulk + walls, relative to the wall | 2×10⁻⁴ | 2×10⁻⁴ |
| lone residue, offsets ∓0.1i (size over 4π) | 8.3 | 13.1 |
| lone residue, offsets ∓0.08i | 10.0 | 15.7 |
| lone residue, unbalanced offsets | 9074 | 14272 |
| attached ν=2 form, for scale | 23.1 | 8.8 |

Forgetting the wall would give a false k of order one. The residue changes with the offsets, so it has no meaning alone.

**In the base.** I compared two unmarked sections over T∈[0.75,1.05], y∈[0.27,0.47]. Section B meets a ν=2 pole inside the cell. Spin-summed (w†w legs, D(-1) boundary, arbitrary units):

| Section | Integral |
|---|---|
| A | 7.293 − 3.476i |
| B with walls | the same, to 10⁻⁶ |
| B without the spurious wall | 13.544 + 17.590i |

In these sections the PCOs do not depend on p, so the marked integral is 1 times each entry. **Marked minus Euler-weighted is 0 in both sections, and even in the wrong one.** The fibre test, done at one base point, limits k there to about 10⁻³ of the attached single-ν form. That is quadrature error.

**Can the needed transfers avoid the poles altogether? Yes.** The argument of θ_ν along each move is:

| Transfer | Argument | Zero to avoid |
|---|---|---|
| NS seams | 0, or within one collar of 0 | Im = T/2 |
| one PCO from w† to a mixed or neutral R seam | Im from 0 to −y/2 or (T−y)/2 | Re=½ at Im=0 |
| both on the two R seams | Im from y/2 to T/2 | Im = 0 mod T |
| mark on an R strip, one PCO from mark to seam | Im strictly inside the strip | Im = 0 mod T |
| closed RR seam | Re=c, 0<c<½ | Re = 0 |

So the PCO part of condition M, which RHO-PARTNERS left open, can be met on this annulus. PROVED for these one- and two-step moves. I have not written the multi-seam corner fillings. The NS sign change at mid-strip is real, but NS seams carry no X₀, so nothing needs that point.

## 4. Ends of moduli space

| End | Behaviour (NUMERICAL) | Effect on k |
|---|---|---|
| R strip, X₀ on seam, mixed | e^(−L/2) | none |
| same, D(-1)–D(-1) | e^(−L) | none |
| same, D3–D3 | T⁻³, massless photinos | integrable, none |
| NS strip | constant plus decaying terms | the retained pole, already in RHO-PARTNERS (3) |
| closed end, D3 opposite | s⁻³ ds, s=1/T | none |
| closed end, D(-1) opposite | about s^(−4.8) ds, still approaching s⁻⁵ | none |

A mark on a long strip or tube has zero flat curvature, so it adds no power of the length. Moving a PCO past the mark there gives ∫dp ∂_pχ_b over a closed slice, or over an open slice from edge to edge. Both are zero, since χ_b vanishes on each boundary in the flat coordinate.

**Correction to RHO-PARTNERS §2.** "The Ramond seam vanishes at every level" holds for its ξ¹ annulus. With w and w† only the massless part vanishes. Its conclusion, that the μ loop has no partner at h=0, survives.

**ξ¹ at the D(-1) edge.** One PCO must leave the mark when it nears an edge. The remainder is [χ]=κA, possibly with κ depending on R. In the action this is κ∂S/∂ξ¹, including the annulus terms in S. κ does not depend on ξ¹, so it is a total derivative with no Jacobian, and it adds nothing to k. CONDITIONAL on the contractible-pair rule used in [EXCEPTIONAL-J2](EXCEPTIONAL-J2.md). I did not recompute the bubble on the annulus.

## 5. The trace vertex

Here I integrated ⟨:∂X∂̄X:⟩ over the actual annulus with both twist fields, using finite parts at edges and angular cutoffs at legs. Each direction gives −πα′/4, independent of T and y, to 10⁻³. Eight directions give −1, which is −n_w/2. This confirms the flux lemma of [DILATON-MARKS](DILATON-MARKS.md) on the annulus.

The connected part, where the mark contracts with both supercurrents, is zero to 10⁻⁶ of the propagator with circular excision. A PCO jump round the mark adds only ∮dp̄/(p−r)=0. So at zero momentum the matter mark is −1 times the whole hard form, for every ν, with no constant left. CONDITIONAL on those cutoff rules. At finite momentum the DD fermion term needs p→0 before χ→0, as ODD-SPIN warns.

## 6. Are the protected rows independent evidence?

**Not for the Ward identity.** LSWY constrain the amplitudes R² and D²RF² themselves. Getting k=c=0 from them also needs "marked amplitude equals y-derivative" in those rows. But k is the same in every row, so k=0 is part of what that assumption says. Used to support the Ward identity, the argument is circular.

**As a rigidity statement it is fine:** if the identity holds in two rows, a universal constant cannot break it in F⁴. §§2–5 do not use the rows.

## What this rules out

Spurious-pole jumps, moving PCOs and the mark/PCO contact as sources of a non-zero k on the interior annulus.

**Strongest objection.** Both marks are zero-momentum objects, and the interior result is an exactness theorem. Agreement with zero tests my correlators, not the physical chain. What could still fail sits in (a)–(c) or in the finite-momentum wave.

**Best next calculation.** The D3-edge bubble: one dilaton mark of small k∥ near a D3 edge, with the longitudinal photon and its auxiliary partner kept, attached first to the w†w disk. If its k∥→0 limit differs from the shift rule, k changes by that amount.

## What it leaves open

Does a soft dilaton at a D3 edge act only as a shift of the auxiliary open-string field, or does the longitudinal photon leave a finite piece?
