import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
from math import exp,log
ink,red,green='#173348','#ad471a','#007575'
mpl.rcParams.update({'font.size':8,'text.color':ink,'axes.labelcolor':ink,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':8,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8da2ac','pdf.fonttype':42})
def figure(a,b):
    fig,axs=plt.subplots(1,2,figsize=(6.45,2.33))
    fig.subplots_adjust(left=.09,right=.97,bottom=.21,top=.84,wspace=.42)
    for ax,title in zip(axs,(a,b)):
        ax.set_title(title,fontsize=9)
        ax.grid(axis='y',color='#d9e5e9',lw=.5)
        ax.set_axisbelow(True)
    return fig,*axs
def save(fig,path):
    fig.savefig(path+'.pdf',metadata={'CreationDate':None,'Creator':'Andrew Ward'})
    plt.close(fig)
with open('spectrum.csv') as f: rows=list(csv.DictReader(f))
fig,a,b=figure('A    All resolved modes','B    The slower mode')
a.axhline(.5,ls='--',color=ink,lw=.8)
slow=[]
with open('rates-table.tex','w') as out:
    for i in range(11):
        vals=[float(r['sigma']) for r in rows if int(r['branch'])==i]
        slow.append(.5-vals[-1])
        a.scatter([i]*len(vals),vals,c=[green]*i+[red],s=9)
        ends=f'{vals[0]:.6f} & {vals[-2]:.6f}' if i else '-- & --'
        print(f'{i} & {i} & {ends} & {vals[-1]:.6f}',r'\\',file=out)
    print(r'\bottomrule',file=out)
b.semilogy(range(11),slow,'o-',color=red,ms=3,lw=1.2)
a.set(ylabel='Growth rate  σ',ylim=(-.1,11.7))
b.set(ylabel='Distance below 0.5',ylim=(.0005,.06))
for ax in (a,b):ax.set(xlabel='Interior zeros',xticks=range(0,11,2))
save(fig,'rates')
with open('area.csv') as f: row=list(csv.DictReader(f))[-1]
l,c,t,N=[float(row[k]) for k in ('slope_increment','bend','charge_floor','N')]
fig,a,b=figure('A    The two fits','B    Relative horizon area')
xs=[i/1000 for i in range(1001)]
a.axhline(0,color=ink,lw=.7)
for x in [.30,.93]: a.axvline(x,color=ink,ls=':',lw=1)
a.plot(xs,[max(x,N*(1-2*t/3-(1-x)**(1/(1+t))))-x-l*max(0,x-c) for x in xs],color=green,lw=1.5)
a.set(xlabel='Reading coordinate X',ylabel='Comparison − two-line fit',xticks=[0,.30,.60,.93],xlim=(0,1))
with open('stable.csv') as f: found=100*float(dict(csv.reader(f))['area_ratio'])
vals=[100*float(row['geometric_ceiling']),100*float(row['comparison_ceiling']),found,100*float(row['true_area'])]
b.bar(range(4),vals,color=[ink,green,red,'#99aab1'],width=.64)
b.set(xticks=range(4),xticklabels=['Geometric\nceiling','Stability\nceiling','Stable\nexample','Mock\ncurve'],ylim=(0,90),ylabel='Area (%)')
for i,v in enumerate(vals): b.text(i,v+2,f'{v:.2f}',ha='center')
save(fig,'fit')
import numpy as np
import stable
S=stable.State(*stable.load())
x=np.linspace(.001,1,1000)
fig,a,b=figure('A    The scalar and the charge','B    The stability certificate')
a.plot(x,S.u(x),color=red,lw=1.5,label='u')
a.plot(x,10*S.D(x),color=green,lw=1.5,label='10 D')
a.legend(frameon=False,loc='upper left',handlelength=1.4)
a.set(xlabel='b / b at the horizon',xlim=(0,1),ylim=(0,2.4))
b.axhline(0,color=ink,lw=.7)
b.plot(*stable.certificate(S),color=green,lw=1.5)
b.set(xlabel='b / b at the horizon',ylabel='g',xlim=(0,1))
save(fig,'stable')
