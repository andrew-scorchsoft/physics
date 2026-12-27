"""Build the three research drafts from the linked Markdown proofs. Pandoc 3 and Tectonic."""
from pathlib import Path
import os
import re
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urljoin

os.chdir(Path(__file__).resolve().parent)
source = ('https://github.com/andrew-scorchsoft/physics/blob/'
          'a5c1f83db38e968f073c257ee4eb92061c7be094/explorations/horizon-information/observers/')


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
    hdr = hdr.replace("Version 1,", 'Draft 1,')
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


settled = body('settled').split('The [independent sublinear-delay')[0]
inverse = note('tailproof').split('## A growing lag')[0]
budget = '## Short delays at a fixed derivative budget\n\n' + note('budgetcheck').split('## Law\n')[1]
budget = budget.replace('I repeated the search', 'We repeated the search').replace('I found no earlier','We found no earlier').replace(" I have not reviewed other branches' proofs of the same claim.", "")
budget += r'''

## Reading the result

In the units of the theorem take $E/B=1$ and no delay. Under the fixed unscaled ceiling the two limiting coefficients are 11.54920 and 84.89493. Removing the ceiling gives 9.86960 and 80.76291. Waiting a fixed positive time gives 39.47842 and 157.91367 in either case. The first two changes measure the cost of a smooth stop with limited derivative energy. The last change measures absorption after the deadline. The optimal incident profiles can differ between experiments.

As a numerical check we compared the scalar root to direct constrained minimisation in integrals of shifted Legendre polynomials. We used 15 basis functions, fixed the norm and imposed the mean constraint where needed. Both methods agree to eight decimals in eight tests including both endpoint conditions. This checks the limiting optimisation only.
'''
emit('29S','Final absorption and switch-off costs','Final absorption',
     'final-absorption',
     '**Supplement to Gravity 29.** After a long, carefully shaped spherical pulse the outgoing wave can still scatter back. We bound that extra absorption for all future times at fixed incident energy. For an early reading we also find the exact cost of limiting how sharply the input can be switched off. The cost is quartic in the terminal amplitude. We use the equations, hypotheses and notation of the parent paper.',
     settled.split('## Derivative constraints')[0] + inverse + '\n\n## Derivative constraints' +
     settled.split('## Derivative constraints')[1] + '\n\n' + budget,
     'The low-frequency functional is due to [de Cesare and Oliveri, §IV](https://arxiv.org/abs/2305.04970). The trace constant is known, see [Boni and Carlone, (9)](https://arxiv.org/abs/2211.12062) and the [source comparison](lastprior.md). Our statements concern infima and the limiting marginal mass. Does nonlinear gravity increase the final fraction for a given incident profile? Can one quantify the next term in the small tail?')

detector = body('detproof').split('### Scope and questions')[0].replace('Written argument for independent checking. ', '')
emit('30S','Tidal focusing by two identical pulses','Tidal impulse',
     'tidal-impulse',
     '**Supplement to Gravity 30.** We follow a radial freely falling observer through the encounter. We give a uniform extension of the controlled domain, an equal-energy construction and a transfer law for infinitesimal relative motion. We keep the theory and family of backgrounds of the parent paper.',
     detector + '\n\n## Relative velocity\n\n' + body('kick'),
     'We use the standard Jacobi interpretation of impulsive focusing. Related work on [late infall](https://arxiv.org/abs/1612.06931) and [prescribed impulses](https://arxiv.org/abs/1905.12905) is compared in the [search record](lastprior.md). Can one compute the limiting coefficient directly from the early profile? Does a common response survive a different interior extension or nonspherical perturbations?')

order = body('geometry').split('[Comparable pairs')[0]
order += '\n\n## Counting comparable pairs\n\n' + body('orderproof')
order += '\n\n## A two-scale estimator\n\n' + body('observer').split('[Exact moments]')[0]
order += '\n\n## Matching the ordinary means\n\n' + note('reforder').split('## Can the ordinary means really coincide on the matched pair?')[1].replace('Yes, at','Consider a comparison at')
order = order.replace('and a known sprinkling density', 'and initially a known sprinkling density').replace('We give a consistent estimator on one sample and an example where it separates two matched spherical records.', 'One sample suffices asymptotically. Even without a density calibration we recover spherical compactness if the unknown density is constant. We give an exact obstruction if it varies freely.')
order += '\n\n## Unknown constant density\n\n' + note('nodensity').split('## A dimensionless measurement')[1].split('**Search after')[0]
order += '\n\n## Spherical compactness\n\n' + body('compactness') + ' See the [mass normalisation and prior work](massprior.md).'
emit('31','Measuring the second null expansion from causal order','The second expansion',
     'second-expansion', '', order,
     'The [ladder experiment in two dimensions](https://arxiv.org/abs/2605.06813) addresses a related question. Our four-dimensional experiment requires a marked cut, complete caps and homogeneous sampling. The estimates are asymptotic. Can we bound the density needed to resolve a given sign, optimise the weights using the full covariance, or do without one of the labels? [Exact moments](rank.py) and [mixed-chain calculation](mixed.py) are supplied for checking.')
