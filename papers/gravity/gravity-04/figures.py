"""Static illustrations and synthetic data for Gravity 04."""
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
    fig.subplots_adjust(left=.108, right=.962, top=.838, bottom=.214, wspace=.385)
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
            raise ValueError(f'Label outside canvas in {name} {box} {fig.bbox.width}')
    fig.savefig(HERE / (name+'.pdf'), metadata={
        'CreationDate': None, 'Creator': 'Andrew Ward / Gravity 04',
        'Title': 'Gravity 04 / '+name.title()})
    plt.close(fig)


def waves():
    r = table('response')
    x = r[(r['density']==640)&(r['epsilon']==0)]
    y = r[(r['density']==640)&(r['epsilon']>0)]
    np.testing.assert_array_equal(x['r'],y['r'])
    z = x['z']
    fig,a,b = panels('The two redshift profiles', 'Can we resolve the difference?')
    a.plot(z, x['f_true'],color=TEAL,label='Branch 1')
    a.plot(z[::3], y['f_est'][::3],'o',color=RUST,mfc='white',ms=3.3,label='Branch 2')
    a.plot(z, np.exp(-x['r']),color=INK,ls='--',lw=1.3,label='Neutral formula')
    a.set(xlabel='Half-duration Z',ylabel='Redshift factor f',ylim=(-.015,1.04))
    a.legend(loc='upper right')
    b.plot(z,1000*(x['f_true']-y['f_true']),lw=1.8,color=TEAL,label='Backgrounds')
    b.plot(z[::3],1000*(x['f_est']-y['f_est'])[::3],'s',ms=3.3,mfc='white',color=RUST,label='Reconstructed')
    b.set(xlabel='Half-duration Z',ylabel='1,000 × (f₁ − f₂)',ylim=(-.05,2.9))
    b.legend(loc='upper right',ncol=1)
    save(fig,'branches')


def caps():
    data=table('cap')
    fig,a,b=panels('Which windows rule out 1?', 'Absolute error matters')
    for ax in (a,b):
        ax.axhline(data['truth'][0], color=INK,ls='--',lw=1)
        ax.axhline(data['truth'][-1], color=INK,ls=':',lw=1.1)
        ax.text(5.6,.6236,'1',fontsize=7,color=INK)
        ax.text(5.6,.6133,'2',fontsize=7,color=INK)
        ax.set(xlabel='Start of half-unit interval',ylabel='Upper bound on squared speed',
               xlim=(1.,5.95), ylim=(.605,.677))
    for n,col,m in [(100,RUST,'s'),(400,TEAL,'o'),(1600,'#566fb4','^')]:
        x=data[(data['density']==n)&(data['epsilon']>0)]
        a.plot(x['start'],x['err6'],lw=1.4,color=col,marker=m,ms=3.4,label=str(n)+' per unit')
    for var,col,m,lab in [('err4',RUST,'s','0.0001'),('err6',TEAL,'o','0.000001'),('clean','#566fb4','^','Exact centres')]:
        b.plot(x['start'],x[var],lw=1.4,color=col,marker=m,ms=3.4,label=lab)
    for ax in (a,b):
        ax.set_ylim(.605,.675)
        ax.legend(loc='upper center',bbox_to_anchor=(.5,-.30),ncol=2,fontsize=6.45,columnspacing=1.)
    fig.set_size_inches(164/25.4,77/25.4)
    fig.subplots_adjust(top=.88,bottom=.37)
    save(fig,'speed-limit')


def empirical():
    data=table('slab')
    fig,a,b=panels('One necessary condition', 'The neutral speed bound')
    for tag,lab,col,dx,m in [('slab_MC','Slab Monte Carlo',TEAL,-.09,'o'),
                             ('thermal_bootstrap','Thermal bootstrap',RUST,.09,'s')]:
        row=data[data['amplitude_source']==tag]
        a.errorbar(row['N']+dx,row['xi'],yerr=[row['xi']-row['xi_lo'],row['xi_hi']-row['xi']],
                   fmt=m,color=col,ms=4,capsize=2.6,label=lab)
    a.axhline(1.,color=INK,ls='--',lw=1.)
    a.set(ylim=(.90,1.145),xticks=[1,2,3],xticklabels=['Ising','O(2)','O(3)'],
          xlim=(.61,3.4),ylabel='Thermodynamic ratio ξ')
    a.legend(loc='upper center',bbox_to_anchor=(.49,-.30),ncol=1,fontsize=7.)
    s=table('speed')
    b.axhline(s['v2'][0],color=INK,ls=':',label='True value')
    for key,col,lab in [('eps4',RUST,'Error 0.0001'),('eps6',TEAL,'Error 0.000001'),('clean','#566fb4','Exact centres')]:
        b.plot(s['u'],s[key],lw=1.4,color=col,label=lab)
    b.set(xlabel='Start of unit interval in u',ylabel='Upper bound on squared speed',ylim=(.637,.76))
    b.legend(loc='upper center',bbox_to_anchor=(.5,-.30),ncol=2,fontsize=6.45,columnspacing=1.)
    fig.set_size_inches(164/25.4,77/25.4)
    fig.subplots_adjust(top=.88,bottom=.37)
    save(fig,'neutral')


def graphene():
    from graphene import markers,profile
    data=table('graphene')
    fig,a,b=panels('Lorenz peaks at 60 K', 'Joint transport at 75 K')
    for (sample,n,r),col,mark in zip(markers(),[TEAL,RUST],['o','s']):
        v=data[(data['sample']==sample)&(data['scenario']=='fixed')][0]
        nn=np.linspace(-2,2,401)
        a.plot(nn,profile(nn,v['amplitude'],v['n0']),lw=1.25,color=col)
        a.scatter(n,r,facecolors='white',edgecolors=col,s=12,marker=mark,label=sample,zorder=3)
    a.set(xlabel='Density (100 per μm²)',ylabel='Lorenz ratio divided by L₀',ylim=(-.5,21))
    a.legend(loc='upper right')
    d=np.sort(table('product'),order='n_per_um2')
    y=d['relative_product']
    b.axhline(1.,color=INK,ls='--',label='Constant product',lw=1.2)
    b.errorbar(d['n_per_um2'],y,yerr=[y-d['low'],d['high']-y],fmt='o',color=TEAL,
               ms=4,capsize=3.,label='Plot readings')
    b.set(xlabel='Density (per μm²)',ylabel='Product relative to neutrality',
          ylim=(0,1.32),xlim=(-176,176))
    b.legend(ncol=2,loc='upper center',fontsize=6.65)
    save(fig,'graphene-check')


if __name__=='__main__':
    waves()
    caps()
    empirical()
    graphene()
