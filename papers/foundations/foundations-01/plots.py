"""Figure 1. Reads nothing: recomputes the bound from the Clifford script."""
import sys, math, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../explorations/price-of-conspiracy/scripts'))
import numpy as np, matplotlib as mpl; mpl.use('Agg'); import matplotlib.pyplot as plt
from clifford import eps_bound
ink = '#173348'
mpl.rcParams.update({'font.size': 8, 'text.color': ink, 'axes.labelcolor': ink, 'axes.spines.right': False, 'axes.spines.top': False, 'axes.edgecolor': '#8da2ac', 'xtick.color': ink, 'ytick.color': ink, 'pdf.fonttype': 42})
n = np.arange(4, 121)
c = [max(0, -math.log2(min(2.**-m+(1-2.**-m)*eps_bound(k-m+1) for m in range(1, k)))) for k in n.tolist()]
fig, a = plt.subplots(figsize=(6.3, 2.9)); fig.subplots_adjust(left=.075, right=.80, bottom=.155, top=.97)
a.grid(axis='y', color='#d9e5e9', lw=.5); a.set_axisbelow(True)
for y, col, ls, t in ((c, '#008F6F', '-', 'One Clifford game\n(proved floor)'), (n/2*math.log2(9/8), '#C4551F', '--', 'n/2 magic squares\n(ceiling)'), (n*.0462738, '#4A6FB5', '-.', 'n CHSH tests\n(exact)')):
    a.plot(n, y, color=col, lw=2, ls=ls); a.annotate(t, (n[-1], y[-1]), (6, 0), textcoords='offset points', va='center', fontsize=7.6)
a.set_xlim(0, 120); a.set_ylim(0, 40); a.set_xlabel('Entangled pairs used, n'); a.set_ylabel('Evidence against local models (bits)')
fig.savefig('evidence.pdf', metadata={'CreationDate': None, 'Creator': 'Andrew Ward'}); fig.savefig('/tmp/claude-0/s/943554169899/scratchpad/evidence.png', dpi=130) if os.path.isdir('/tmp/claude-0/s/943554169899/scratchpad') else None
