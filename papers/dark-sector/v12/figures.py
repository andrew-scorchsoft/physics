"""All plotted marks come from the accompanying tables or the stated analytic limits."""
import csv
from fractions import Fraction
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from cosmology import HERE

mpl.rcParams.update({"font.size":10.5, "text.color":"#183449","axes.labelcolor":"#183449",
    "axes.titlelocation":"left","axes.titleweight":"bold","axes.titlepad":11,
    "axes.spines.right":False,"axes.spines.top":False,"axes.spines.left":False,
    "axes.edgecolor":"#9bacb4","xtick.color":"#364f5e","ytick.color":"#364f5e",
    "pdf.fonttype":42, "ytick.major.size":0, "axes.axisbelow":True})
ink="#183449"; teal="#007577"; burnt="#ae471b"; pale="#e5f2ef"
def pair():
    fig,axes=plt.subplots(1,2,figsize=(8,3.26),layout='constrained')
    for ax in axes:
        ax.grid(axis='y',color='#dee5e8')
    return fig,*axes
def save(fig, name):
    fig.savefig(HERE/name,metadata={'CreationDate':None,'Creator':'Andrew Ward / v12'})
    plt.close(fig)

fig,a,b=pair()
with (HERE/'quantum.csv').open() as f:
    raw=list(csv.DictReader(f))
group=[r for r in raw if float(r["eta_over_Delta"])==0 and float(r["t"])==.6]
x=[float(Fraction(r['theta_over_pi'])) for r in group]
y=[float(r['e_lower'])*100 for r in group]
a.plot(x,y,'o-',lw=2,c=teal)
a.plot([0,.5],[0,0],'--',c=ink,lw=1.6)
a.text(.012,1.19,'Entangled pair family',color=teal)
a.text(.272,.1,'Product control',color=ink)
a.set(xlim=(-.02,.52),ylim=(-.06,1.63),xticks=[0,1/6,1/4,1/3,.5],
      xticklabels=['0','π/6','π/4','π/3','π/2'],xlabel='Twist angle',ylabel='Energy change / ε')
a.set_title('A   Hold the probe fixed')
a.set_yticks([0,.5,1,1.5])
g=sorted((float(r['t']),float(r['e_lower'])*100) for r in raw if float(r["eta_over_Delta"])==0 and r['theta_over_pi']=='1/2')
b.axhspan(0,1,color=pale)
b.axhline(1,ls='--',color=ink,lw=1.3)
b.text(.04,.74,'Separable ceiling',color=ink)
u=np.linspace(0,.84,200)
b.plot(u,4*u*u,color='#748990',lw=1.5)
b.scatter(*zip(*g),s=44,edgecolors='white',zorder=4,c=[teal if e<=1 else burnt for t,e in g])
b.annotate('1.422',xy=(.6,y[-1]),xytext=(.27,1.76),color=burnt,
           arrowprops={'arrowstyle':'-','color':burnt})
b.set(xlim=(0,.865),ylim=(0,2.92),xlabel='Pair parameter  t')
b.set_ylabel('Energy change at π/2  / ε')
b.set_title('B   Which states pass the test?')
save(fig,'witness.pdf')

fits=np.genfromtxt(HERE/'fits.csv',delimiter=',',names=True)
h=np.genfromtxt(HERE/'histories.csv',delimiter=',',names=True)
fig,a,b=pair()
for ell,col in [(20,burnt),(40,teal),(80,ink)]:
    v=h[(h['ti']==.6)&(h['ell']==ell)]
    z=np.exp(-v['N'])-1
    a.plot(z,100*(v['ratio']-1),color=col,label=str(ell),lw=2.3)
a.set(xlabel='Redshift',ylabel='Mass change from z = 3 (%)',xlim=(3,0),xticks=[3,2,1,0])
a.set_title('A   The mass falls as time passes')
a.legend(title='L / M',frameon=False,loc='lower left',ncols=3,handlelength=1.1,columnspacing=1)
f=fits[(fits['ti']==.6)&(fits['ell']>=20)&np.isfinite(fits['ell'])]
x=np.arange(len(f))
b.bar(x-.18,f['fid11'],.34,color=teal,label='Fiducial')
b.bar(x+.18,f['alt11'],.34,color=ink,label='Other disc radius')
b.set(xticks=x,xticklabels=f['ell'].astype(int),xlabel='L / M',ylabel='Warp penalty against zero',ylim=(0,15))
b.set_title('B   The stronger force costs more')
b.legend(frameon=False,loc='upper left',handlelength=1.1)
save(fig,'history.pdf')

fig,a,b=pair()
osc=np.genfromtxt(HERE/'oscillations.csv',delimiter=',',names=True)
for key,col,mark,label in [(0,ink,'o','0'),(.25,burnt,'s','π/4'),(.5,teal,'^','π/2')]:
    data=osc[(osc['phase_over_pi']==key)&(osc['tol']==2e-11)]
    for ax,tag in [(a,'max_action_error'),(b,'max_H_error')]:
        ax.loglog(data['mstar'],100*data[tag],marker=mark,c=col,lw=1.7,label=label)
        ax.set(xlabel='Frequency scale  m* / H*', xticks=[100,400,1600],xlim=(80,2000))
        ax.set_xticklabels(['100','400','1,600'])
        ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.yaxis.set_minor_locator(mpl.ticker.NullLocator())
        ax.set_ylabel('Peak sampled error (%)')
for ax,ys in [(a,[.5,1,2,5,10,20]),(b,[.2,.5,1,2,5,10])]:
    ax.set_yticks(ys,labels=[str(i) for i in ys])
a.set_title('A   Oscillation action')
b.set_title('B   Hubble rate')
b.legend(frameon=False,ncols=3,handlelength=1,columnspacing=1,loc='upper right')
b.set_ylim(.19,30)
save(fig,'oscillations.pdf')
