"""Static illustrations and synthetic data for Gravity 03."""
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


HERE = Path(__file__).resolve().parent
INK, TEAL, RUST, PALE = '#183449', '#007577', '#ae471b', '#e5f2ef'
mpl.rcParams.update({
    'font.size': 8.3, 'text.color': INK, 'axes.labelcolor': INK,
    'axes.titlelocation': 'left', 'axes.titleweight': 'bold',
    'axes.titlesize': 9.3, 'axes.titlepad': 10, 'axes.labelpad': 4,
    'axes.spines.right': False, 'axes.spines.top': False, 'axes.spines.left': False,
    'axes.edgecolor': '#9bacb4', 'xtick.color': '#364f5e', 'ytick.color': '#364f5e',
    'xtick.labelsize': 7.6, 'ytick.labelsize': 7.6, 'xtick.major.size': 2.5,
    'ytick.major.size': 0., 'axes.axisbelow': True, 'pdf.fonttype': 42,
    'legend.frameon': True, 'legend.facecolor': 'white', 'legend.framealpha': 1.,
    'legend.edgecolor': 'none', 'legend.fontsize': 7.6, 'legend.handlelength': 1.8,
    'legend.borderaxespad': .36, 'lines.solid_capstyle': 'round',
})


def table(name):
    return np.genfromtxt(HERE / (name+'.csv'), delimiter=',', names=True,
                         dtype=None, encoding='utf-8')


def panels(left, right):
    fig, (a, b) = plt.subplots(1, 2, figsize=(164/25.4, 64/25.4))
    fig.subplots_adjust(left=.106, right=.98, top=.838, bottom=.214, wspace=.35)
    for ax, label in ((a, 'A   '+left), (b, 'B   '+right)):
        ax.set_title(label)
        ax.grid(axis='y', lw=.65, color='#dbe4e8')
    return fig, a, b


def save(fig, name):
    for ax in fig.axes:
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax in fig.axes:
        box = ax.get_tightbbox(renderer)
        if not (0 <= box.x0 < box.x1 <= fig.bbox.width
                and 0 <= box.y0 < box.y1 <= fig.bbox.height):
            raise ValueError(f'Label outside canvas in {name}')
    fig.savefig(HERE / (name+'.pdf'), metadata={
        'CreationDate': None, 'Creator': 'Andrew Ward / Gravity 03',
        'Title': 'Gravity 03 / '+name.title()})
    plt.close(fig)


def brane():
    data = table("area")
    k = data['k']
    fig, a, b = panels("Nearly identical costs", "The trade-off in wavelength")
    for tag, lab, col, sym in [('S1','Half-length 0.6',TEAL,'o'),('S2','Half-length 1.2',RUST,'s')]:
        a.semilogx(k, data[tag], color=col, marker=sym, markersize=3., label=lab)
    a.set(xlabel='Wave number k', ylabel='Minimum divided by βA')
    a.legend(loc='upper left')
    b.loglog(k,data['clean_rel_error'],color=TEAL,marker='o',ms=3.,label='Clean relative error')
    b.loglog(k,data['rel_width'],color=RUST,marker='s',ms=3.,label='Relative bound width')
    b.legend(loc='lower right')
    b.set(xlabel='Wave number k',ylabel='Fraction of true integral')
    save(fig,'durations')


def metric():
    v = table('uniform')
    t = table('axial')
    fig, a, b = panels("A single uniform stress", "Two nonzero wave numbers")
    for key, label, col, sym in [('b','b',TEAL,'o'), ('f','f',RUST,'s')]:
        a.plot(v['z'],v['true_'+key],color=col,label=label+'   exact')
        a.plot(v['z'][::6],v[key][::6],sym,markerfacecolor='white',ms=3.8,color=col)
        b.loglog(t['cells_per_unit'], t[key+'_abs'],color=col,marker=sym,ms=3.5,label=label+'   error')
    a.set(xlabel='Optical depth z',ylabel='Metric function',ylim=(-.04,1.05))
    b.set(xlabel='Samples per unit depth',ylabel='Maximum absolute error')
    b.set_xticks([8,32,128,512],['8','32','128','512'])
    a.legend(loc="center right")
    b.legend(loc="upper right")
    save(fig,'recovery')


def waves():
    fig, a, b = panels('Optimal continuation', 'The cost of a static record')
    z = np.linspace(0., 2.6, 521)
    k = 2.
    a.axvspan(0,1,color=PALE)
    for fun, label, col in [(np.cosh,'Neumann',TEAL),(np.sinh,'Dirichlet',RUST)]:
        a.plot(z,fun(k*np.minimum(z,1))*np.exp(-k*np.maximum(0,z-1)),
               color=col,label=label)
    a.axvline(1,color=INK,ls=':',lw=.9)
    a.set(xlabel='Radial depth z',ylabel='Master amplitude',xlim=(0,2.6),ylim=(-.05,4.4))
    a.legend(loc='upper right')
    x = np.linspace(.02,4.,300)
    b.semilogy(x, np.exp(2*x)+1,color=TEAL,label='Energy density X')
    b.semilogy(x, np.expm1(2*x),color=RUST,ls='--',label='Momentum Y')
    b.set(xlabel='Wave number × half-length',ylabel='Cost in units of A / (4k³)')
    b.legend(loc='lower right')
    save(fig,'continuation')


if __name__ == '__main__':
    brane()
    metric()
    waves()
