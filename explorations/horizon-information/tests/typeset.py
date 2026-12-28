"""Build the two research drafts from the linked Markdown proofs. Pandoc 3 and Tectonic."""
from pathlib import Path
import os
import re
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urljoin

os.chdir(Path(__file__).resolve().parent)
source = ('https://github.com/andrew-scorchsoft/physics/blob/'
          '994b62915d708cf88263102e9938c44bdfb94103/explorations/horizon-information/tests/')


def note(name):
    return Path(name + '.md').read_text().strip()


def body(name):
    return note(name).split('\n', 1)[1].strip()


def emit(number, title, short, name, lead, text, end):
    hdr = Path('../follow-up/absorption/manuscript.tex').read_text().split(r'\begin{abstract}')[0]
    hdr = hdr.replace('Black-hole absorption at fixed incident energy', title)
    hdr = hdr.replace('Fixed-energy absorption', short).replace(r'\enspace 29}', r'\enspace '+number+'}')
    hdr = hdr.replace('GRAVITY 29', 'GRAVITY ' + number).replace('{26}{29}', '{24}{27}')
    hdr = hdr.replace(r'\begin{document}',r'\providecommand{\tightlist}{}\begin{document}')
    hdr = hdr.replace("titlesec,tikz","titlesec")
    hdr = hdr.replace("27 December", "28 December").replace("Version 1,", 'Draft 1,')
    text = lead + '\n\n' + text.strip() + '\n\n## Scope and open questions\n\n' + end
    text = re.sub(r'\]\(([^)\s]+)\)', lambda m: '](' + urljoin(source,m[1]) + ')', text)
    text = re.sub(r'^## (\d+\. )?', '# ', text, flags=re.M)
    text = text.replace('### ', '## ')
    text = re.sub(r'\$\$(.*?)\$\$',lambda m: '\n\n$$\n'+m[1].strip()+'\n$$\n\n',text,flags=re.S)
    out = subprocess.run(['pandoc','-f','markdown-implicit_figures','-t','latex','--wrap=none'],
                         input=text, text=True, stdout=subprocess.PIPE, check=True).stdout
    out = re.sub(r'\\label\{[^}]+\}', '', out)
    # Keep the widest formulae in the type area.
    out = re.sub(r'\\\[(.*?)\\\]',lambda m: (
        r'\par\noindent\makebox[\linewidth]{\setbox0=\hbox{$\displaystyle '+m[1].strip()+
        r'$}\ifdim\wd0>\linewidth\resizebox{\linewidth}{!}{\box0}\else\box0\fi}\par'),out,flags=re.S)
    with TemporaryDirectory() as td:
        tex = Path(td)/(name+'.tex')
        tex.write_text(hdr + '\n' + out + '\n\\end{document}\n')
        subprocess.run(['tectonic',str(tex),'--outdir','.'],check=True)



pulse = body('short').replace('is FALSE','fails')
pulse += '\n\n## The coefficient after infinite delay\n\n' + body('limit')
pulse += '\n\n## Where does the deficit go?\n\n' + body('flux')
pulse += r'''

## A numerical check

At $E=0.1$ and $d=0.01$, eight time units after the derivative pulse ends, the exterior energies are $6.13741\times10^{-19}$ for the test problem and $1.04866\times10^{-16}$ for the coupled problem. At $d=0.001$ they are $6.13854\times10^{-24}$ and $1.05544\times10^{-19}$. We integrate the positive energy directly to avoid subtracting nearly equal masses. An [Eulerian calculation](pulse.py) and [outgoing characteristics](char.md) reproduce these numbers. Both use spectral integration and DOP853. These finite readings check scaling only.

The initial [independent derivation](blindshort.txt) also finds the loss of monotonicity. For the infinite-delay coefficient see an alternative [virial proof](coefficient.md) and a [decay-based calculation](scatter.md). See also the [mass-limit review and literature](refconstant.md). These are internal AI checks, without external peer review.
'''
emit('34','When self-gravity reduces absorption','Short pulses','short-pulses',
     r"""A black hole can absorb a smaller fraction of an incoming wave when the wave itself gravitates. We construct smooth spherical pulses of equal incident energy giving either strict ordering relative to a fixed background. Their duration tends to zero. Both fractions tend to one. A known mass-weighted moment controls the small difference. We obtain its leading coefficient at infinite delay from a single linear evolution and compare two strictly positive strengths.""",
     pulse, r"""We measure limiting outer marginal mass in spherical Einstein–massless-scalar evolution. The comparison concerns identical radiation fields at past null infinity. It leaves the optimised long-duration bounds intact. Can one enclose the universal coefficient numerically with certified error, find the next term for the tuned pulse or prove a substantial fractional difference at moderate durations?""")

opening = r"""
## The experiment

A slice cuts a null surface in a sphere. The light rays on that surface tell us how the sphere expands along them. Can a random sample of events tell us how the other orthogonal light front expands? With radial metric $P(-dt^2+dx^2)$, measure its fractional area rate $\theta_-$ along $(\partial_t-\partial_x)/\sqrt P$ at the cut. Write $\mathcal E_-$ for its area integral. In spherical symmetry one is the other divided by area.

We observe a Poisson process at constant intensity $\rho$ per four-volume and write $N$ for the total event count, retaining only causal order and the side of the null surface below the slice. Our full-label result concerns a bounded spherical class in adapted coordinates, with smoothness order $s\ge3$ and the lower alternatives included. The minimax mean squared error has order $\rho^{-(s-1)/(s+1)}$. At unknown constant density the corresponding targets are scale free. Constants depend on the class.

As in [Gravity 31](../observers/geometry.md), each near event anchors a cap comprising its entire future below the slice. $H_n$ counts anchors having exactly $n$ successors, all far. $M_2$ requires exactly two successors forming an ordered near then far chain. Conditional thinning averages the three counts over all subsamples obtained by independent retention. No locations are used. For the [first-order contrast](../observers/observer.md) we use
$$
 b_-=(-7180/231,40,3000/11),\qquad c_*=\Gamma(3/4)/(4(\pi/3)^{3/4}).
$$
We include an [implementation](multiscale.py) and an [independent check](refminimax.md) of the first-order coefficients.
"""
related = r"""
## Relation to earlier results

The exponent agrees with [Stone's density-derivative rate](https://sites.stat.washington.edu/courses/stat527/s13/readings/Stone_Annals_1980.pdf) in two effective dimensions. The [marked-tip study, section 8](https://github.com/ipitchford/causal-order-curvature-precision/blob/v0.1.0-candidate/manuscript.tex) already uses a smooth perturbation of the coordinate intensity, lower bounds with full locations and extrapolation. It also uses products of zero-integral bumps in an unmarked example. The [single-sprinkling study](https://github.com/ipitchford/horizon-molecules-single-sprinkling/blob/v0.1.1-candidate/manuscript.tex) leaves optimality open for its counts. Our target is the other null expansion. The geometric constraints on the lower pair and the matching order-only estimate are essential here. See the [literature notes](lower.md), [Poisson affinity formula](https://arxiv.org/pdf/2404.00294) and [product causal test](https://arxiv.org/pdf/gr-qc/0612182).
"""
proof = body('lower').split('## What remains open')[0]
proof = proof[proof.index('## Finite lower'):].split('Final search on')[0]
sample = opening + related + '\n\n' + proof.split('## Additional search')[0] + '## Sharp upper' + proof.split('## Sharp upper')[1]
sample = sample.replace('Independent availability of both marks on a fraction $p$ of points', 'Independently retaining each horizon label with probability $p$ below the slice').replace('Thus $L$ odd at least', 'Thus choosing the smallest odd $L$ at least').replace("Here is why the stronger",r"G31 gives $b_-\cdot C_1=c_*\mathcal E_-$ and $(C_0)_{H_1}=(\sqrt3/10)A_0$. Here is why the stronger")
emit('31S','How many events resolve a light front?','Measuring expansion','sample-size',
     r"""A sharp measurement limit for a marked spherical cut follows from two calculations. First we make two geometries with opposite expansions yet identical causal cones, horizon history and side volumes. Then we recover the optimal rate from order alone given the marks. At three bounded derivatives, halving the smallest expansion to be detected costs a factor of sixteen in the leading power of the sample size.""",
     sample, r"""The geometric class matters. No upper constant for a particular instrument is inferred. With independent missing labels the necessary and sufficient budgets still differ. Can the unlabelled events close this gap? Can nonspherical cuts support the same expansion with uniform errors? A separate [exact query experiment](adapt.md) permits asking for labels. Require exact recovery for every future set on the observed order, averaging over the geometric labels in a conformal cylinder. With no horizon marks supplied initially the optimal expected cost grows as the square root of density on the full window. It grows as the three-quarter power if we [stop at the slice](refadapt.md). These costs concern recovering every mark, a stronger requirement than inferring a sign.""")

