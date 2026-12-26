"""Gravity 02 figures. Run after energy, backreaction, regulator and wave.

All plotted calculations come from the CSVs, except the last two true-wave
points in imitation.pdf. These are evaluated at the withheld step sizes.
"""
from pathlib import Path

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from invert import recover
from wave import ORIGIN, oracle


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
        'CreationDate': None, 'Creator': 'Andrew Ward / Gravity 02',
        'Title': 'Gravity 02 / '+name.title()})
    plt.close(fig)


def note(ax, text, point, label, colour, align='left'):
    ax.annotate(text, xy=point, xytext=label, color=colour, ha=align, va='center',
                fontsize=7.9, arrowprops=dict(arrowstyle='-', color=colour,
                                              linewidth=.8, shrinkB=4))


def costs():
    data, disks = table('energy'), table('disks')
    fig, a, b = panels('Two ways to calculate energy', 'Nested discs on [−1, 1]')
    for time, colour, marker in [(0, TEAL, 'o'), (1.25, RUST, 's')]:
        d = data[data['t'] == time]
        np.testing.assert_allclose(d['minimum'], d['radial'], atol=2e-14, rtol=0)
        a.plot(d['Z'], d['minimum'], color=colour, linewidth=1.7)
        a.plot(d['Z'], d['radial'], marker, markersize=4.5, markeredgewidth=1.1,
               markerfacecolor='white', color=colour)
        if time == 0:
            note(a, r'$t=0$', (d['Z'][2], d['radial'][2]), (.04, .069), TEAL)
        else:
            note(a, r'$t=1.25$', (d['Z'][4], d['radial'][4]), (2.8, .034), RUST)
    a.set(xlabel='Interval half-width and depth  $Z$', ylabel='Energy per unit area',
          xlim=(-.08, 5.18), ylim=(-.0035, .086), xticks=range(6),
          yticks=[0, .02, .04, .06, .08])
    a.legend(handles=[Line2D([], [], color=INK, lw=1.5, label='Interval minimum'),
                      Line2D([], [], color=INK, marker='o', markerfacecolor='white',
                             linestyle='none', label='Radial integral')], loc='lower right')

    x = np.arange(len(disks))
    percent = 100*disks['fraction']
    b.axhline(100, linestyle='--', color=INK, lw=1.)
    b.text(-.12, 100.09, 'Continuous record', fontsize=7.8)
    b.plot(x, percent, 'o-', color=TEAL, lw=1.7, ms=5.5, markeredgecolor='white')
    b.text(x[0], percent[0]+.27, f'{percent[0]:.2f}%', color=TEAL)
    note(b, f'{percent[-1]:.2f}%', (x[-1], percent[-1]), (4.1, 98.73), TEAL, 'right')
    b.set(xlim=(-.32, 4.32), ylim=(97.45, 100.38), xticks=x,
          xticklabels=disks['n'], yticks=[98, 99, 100],
          xlabel='Number of disc averages', ylabel='Share of minimum (%)')
    save(fig, 'costs')


def dynamics():
    data, reg = table('backreaction'), table('regulator')
    fig, a, b = panels('Mass with and without gravity', 'Distance to a scalar operator')
    a.loglog(data['a'], data['m_free'], '--', color=INK, lw=1.45, label='Free')
    a.loglog(data['a'], data['m_boundary'], 'o-', color=TEAL, lw=1.65, ms=4.7,
             markeredgecolor='white', label='With gravity')
    ticks = [.001, .01, .1, 1, 10]
    a.set(xlim=(.00065, 48), ylim=(.00056, 47),
          xlabel='Amplitude parameter  $a$', ylabel='Mass parameter')
    a.set_xticks(ticks+[30], [f'{t:g}' for t in ticks+[30]])
    a.set_yticks(ticks, [f'{t:g}' for t in ticks])
    a.legend(loc='upper left')
    note(a, f"{data['m_boundary'][-1]:.2f} at $a=30$",
         (data['a'][-1], data['m_boundary'][-1]), (22., .16), TEAL, 'right')

    bound = reg['shifted_relative_bound']
    b.loglog(reg['cells'], bound, 's-', color=RUST, ms=4.6, markeredgecolor='white', lw=1.6)
    cells = reg['cells'][::3]
    b.set_xticks(cells, [f'{n:,}' for n in cells])
    b.set_yticks([1., .1, .01, .001], ['1', '0.1', '0.01', '0.001'])
    b.set(xlim=(5, 75000), ylim=(.00063, 1.5),
          xlabel='Mesh cells on [1, 2]', ylabel='Relative upper bound')
    b.text(.98, .82, '$g=1$', transform=b.transAxes, ha='right')
    note(b, f'{bound[-1]:.5f}', (reg['cells'][-1], bound[-1]), (720, .002), RUST)
    save(fig, 'dynamics')


def imitation():
    data, mimic = table('wave'), table('wave_mimic')
    plus = data[(data['profile'] == 'plus') & (data['kappa'] == 1)
                & (data['point'] == 'origin')]
    base = plus[plus['state'] == 'base']
    fitted = mimic['matched'].astype(bool)
    j = np.arange(len(mimic))
    np.testing.assert_allclose(mimic['h'], .2*2.**(-j))
    np.testing.assert_array_equal(mimic['h'][fitted], base['h'])
    fig, a, b = panels('Plane-wave reconstruction', 'Where the imitation fails')
    for s, colour, marker, label in [('base', TEAL, 'o', 'Base state'),
                                     ('constant', RUST, 's', 'Constant shift')]:
        d = plus[plus['state'] == s]
        a.semilogy(j[fitted], d['R_max'], marker+'-', color=colour, ms=5,
                   markeredgecolor='white', lw=1.6, label=label)
    a.set(xlim=(-.3, 6.3), ylim=(1e-7, .11), xticks=j[fitted],
          yticks=10.**np.arange(-7, 0), ylabel='Largest curvature error')
    a.legend(loc='lower left')

    wave = np.empty(len(mimic))
    wave[fitted] = base['R_txtx']
    for i in j[~fitted]:
        wave[i] = recover(oracle(1), ORIGIN, mimic['h'][i])[1][0, 1, 0, 1]
    np.testing.assert_allclose(wave[fitted], mimic['R_txtx'][fitted], atol=1e-9, rtol=0)
    b.axvspan(6.5, 8.55, color=PALE, zorder=-1)
    b.text(7.52, -.245, 'Unused\nscales', ha='center', va='center', fontsize=7.6,
           bbox=dict(facecolor=PALE, edgecolor='none', pad=.75))
    b.plot(j, wave, 'o', ms=7.8, mfc='white', mec=TEAL, mew=1.25, label='Plane wave')
    b.plot(j, mimic['R_txtx'], 's', ms=3.95, color=RUST, label='Flat imitation')
    b.set(xlim=(-.55, 8.55), ylim=(-.59, .095), xticks=j,
          yticks=[-.5, -.25, 0], ylabel=r'Recovered $R_{txtx}$')
    b.legend(loc='upper left')
    for ax in (a, b):
        ax.set_xlabel(r'Halvings  $j$    ($h=0.2\times 2^{-j}$)')
    save(fig, 'imitation')


if __name__ == '__main__':
    costs()
    dynamics()
    imitation()
