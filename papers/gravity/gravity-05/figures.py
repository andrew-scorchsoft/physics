"""Static illustrations and synthetic data for Gravity 05."""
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
        'CreationDate': None, 'Creator': 'Andrew Ward / Gravity 05',
        'Title': 'Gravity 05 / '+name.title()})
    plt.close(fig)


def eigenmodes():
    fig,a,b=panels('Alternate boundary condition','Standard boundary condition')
    for m,ax in [(1,a),(3,b)]:
        data=table('wave-'+str(m))
        for col,label,colour,style in [('ground','Numerical mode',TEAL,'-'),('dilation','Trial function',RUST,'--')]:
            ax.plot(data['z'],data[col],color=colour,ls=style,lw=1.6,label=label)
        ax.set(xlabel='Optical distance  $z$',ylabel='Normalised amplitude',xlim=(0,4.5),ylim=(0,1.05))
        ax.legend(loc='upper right',fontsize=7.)
    save(fig,'eigenmodes')


def checks():
    from charged import bounds
    fig,a,b=panels('Gubser–Rocha brane','The high-charge regime')
    t=np.linspace(0,6,301)
    a.plot(t,3/(4+t),color=INK,label='Exact speed squared',lw=1.9)
    a.plot(t,.75-3*t/16,color=TEAL,ls='--',label='Integral bound',lw=1.5)
    simple=(5*(1+t)**.25-2*(1+t))/4
    a.plot(t,simple,color=RUST,ls=':',label='Thermal bound',lw=1.8)
    a.set(xlim=(0,6),ylim=(0,.8),ylabel='Squared speed',xlabel='Charge parameter  $a$')
    a.legend(loc='upper right',fontsize=6.45,bbox_to_anchor=(1.04,1.055))
    floors=np.array([bounds(2,1+x,(1+x)**.25) for x in t])
    b.semilogy(t,3/(4+t),color=INK,label='Exact',lw=1.9)
    b.semilogy(t,floors[:,1]/4,color=TEAL,ls='--',label='Trial family',lw=1.5)
    b.semilogy(t,floors[:,0]/4,color=RUST,ls=':',label='Explicit floor',lw=1.8)
    b.set(xlim=(0,6),ylim=(.0001,1),xlabel='Charge parameter  $a$',ylabel='Squared speed (log scale)')
    b.legend(loc='lower left',fontsize=6.7)
    save(fig,'charged-limits')



def thermal():
    import csv
    data=[]
    with (HERE/'buchel.csv').open() as fh:
        for row in csv.DictReader(fh):
            if row['cells']=='24000' and row['b_B']!='-4.0':
                data.append((int(row['branch']),row['b_B'],float(row['sigma_shooting'])))
    fig,a,b=panels('Large-coupling limit','Finite coupling  −100')
    for ax,group in ((a,'-infinity'),(b,'-100.0')):
        ax.axvline(.5,color=INK,lw=1.,ls='--')
        ax.text(.57,-.30,'Threshold',color=INK,ha='left',fontsize=7.)
        points=[(i,r) for i,t,r in data if t==group]
        assert len(points)==6
        for i,r in points:
            col=RUST if r>.5 else TEAL
            ax.scatter(r,i,color=col,s=24,zorder=3)
            ax.text(r,i+.14,f'{r:.3f}',color=col,ha='center',va='bottom',fontsize=7.,bbox=dict(facecolor='white',edgecolor='none',pad=.45))
        ax.set(ylim=(-.4,2.6),yticks=[0,1,2],xlim=(0,3.45),xticks=[0,.5,1,1.5,2,2.5,3],xlabel='Growth rate  Ω / (4πT)',ylabel='Background index')
    save(fig,'instability')


def comparison():
    row=table("area")[-1]
    fig,a,b=panels('Difference between the fits','Ceilings on horizon area')
    l,c,t,N=[row[x] for x in ('slope_increment','bend','charge_floor','N')]
    x=np.linspace(0,1,2001)
    a.axhline(0,color=INK,lw=.7)
    for X in (.30,.93):
        a.axvline(X,color=INK,ls=':',lw=1.)
    y=np.maximum(x,N*(1-2*t/3-(1-x)**(1/(1+t))))-x-l*np.maximum(x-c,0)
    a.plot(x,y,lw=1.7,color=TEAL)
    a.set(xlim=(0,1),ylim=(-.022,.075),xticks=[0,.3,.6,.93],ylabel='Comparison minus two-line fit',xlabel='Reading coordinate  $X$')
    vals=100*np.array([row[x] for x in ('geometric_ceiling','stable_ceiling','refined_ceiling','comparison_ceiling')])
    b.plot(range(4),vals,color='#829ba6',lw=1.1)
    for i,value in enumerate(vals):
        col=TEAL if i==3 else INK
        b.scatter(i,value,color=col,s=22,zorder=3)
        b.text(i,value+.12,f'{value:.2f}',ha='center',va='bottom',color=col,fontsize=7.4)
    b.set(xticks=range(4),xticklabels=['Original','Eq. 16','Eq. 17','Eq. 18'],xlim=(-.45,3.45),ylim=(75,78.3),ylabel='Relative area (%)')
    b.tick_params(axis='x',labelsize=7)
    save(fig,'comparison')


if __name__=='__main__':
    comparison()
    eigenmodes()
    checks()
    thermal()
