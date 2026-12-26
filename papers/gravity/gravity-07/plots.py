"""Figures from flows.csv and extremal.csv."""
import csv,math
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
ink,rust,teal='#173348','#ad471a','#007575'
mpl.rcParams.update({'font.size':8,'text.color':ink,'axes.labelcolor':ink,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':8,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8da2ac','pdf.fonttype':42})
R=[{k:(v if k=='model' else float(v)) for k,v in r.items()} for r in csv.DictReader(open('flows.csv'))]
X=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(open('extremal.csv'))]
B=lambda n,S:(n+1)/(2*n)*math.exp(2-2*(n+1)/(n*(2-S))) if S<2 else 0.
def save(fig,p): fig.savefig(p+'.pdf',metadata={'CreationDate':None,'Creator':'Andrew Ward'}); plt.close(fig)
def panels(ta,tb,h=2.75):
    fig,ax=plt.subplots(1,2,figsize=(6.45,h)); fig.subplots_adjust(left=.085,right=.985,bottom=.18,top=.88,wspace=.27)
    for a,t in zip(ax,(ta,tb)): a.set_title(t,fontsize=9); a.set_axisbelow(True); a.grid(axis='y',color='#d9e5e9',lw=.5)
    return fig,ax
fig,ax=panels('A    Three boundary dimensions (n = 2)','B    Four boundary dimensions (n = 3)')
for a,n in zip(ax,(2,3)):
    c=[i/400/n for i in range(401)]; lo=[B(n,1-x) for x in c]; hi=(n+1)/(2*n)
    a.fill_between(c,lo,hi,color='#dcecec',lw=0); a.plot(c,lo,color=teal,lw=2); a.plot([0,1/n],[hi,hi],color=ink,lw=1); a.plot([0,1/n],[0,1/n],color=ink,lw=1,ls='--')
    P=[r for r in R if r['n']==n and r['charge_parameter']==0 and r['stable']==1 and r['cs2']>=0]
    a.scatter([r['cs2'] for r in P],[r['vB2'] for r in P],s=9,color=ink,lw=.3,edgecolor='white',label='Stable flows',zorder=3)
    E=[r for r in X if r['n']==n]
    a.scatter([r['cs2'] for r in E],[r['vB2'] for r in E],s=26,marker='D',color=rust,edgecolor='white',lw=.6,label='Flows built to approach the limit',zorder=4)
    a.set(xlim=(0,1/n*1.02),ylim=(0,.82),xlabel='Sound speed squared',ylabel='Butterfly velocity squared')
    a.text(.04/n,hi+.015,'Upper limit',fontsize=7); a.text(.30/n,B(n,1-.30/n)-.075,'New lower limit',fontsize=7); a.text(.40/n,.40/n+.03,'Speeds equal',fontsize=7,ha='right')
ax[1].legend(frameon=False,fontsize=6.8,loc='lower right',bbox_to_anchor=(1.,.0),handletextpad=.3,borderpad=0)
save(fig,'window')
fig,ax=panels('A    Three boundary dimensions (n = 2)','B    Four boundary dimensions (n = 3)')
for a,n in zip(ax,(2,3)):
    lo=(n-1)/n; s=[lo+(2-lo)*i/600 for i in range(601)]; a.plot(s+[3],[B(n,x) for x in s]+[0],color=teal,lw=2,label='Lower limit')
    a.axvline(lo,color=ink,lw=.8,ls=':')
    for st,kw in ((0,dict(marker='x',color=rust,s=13,lw=.9,label='Unstable')),(1,dict(color=ink,s=9,lw=.3,edgecolor='white',label='Stable'))):
        P=[r for r in R if r['n']==n and r['stable']==st and -.2<(1-r['cs2'])*r['H']<3]
        a.scatter([(1-r['cs2'])*r['H'] for r in P],[r['vB2'] for r in P],zorder=3+st,**kw)
    a.set(xlim=(-.2,3),ylim=(0,.82),xlabel='S',ylabel='Butterfly velocity squared')
ax[1].legend(frameon=False,fontsize=7,loc='upper right',handletextpad=.4,borderpad=0)
save(fig,'charged')

# single panel for the website article
n=3; fig,a=plt.subplots(figsize=(6.4,3.5)); fig.subplots_adjust(left=.1,right=.98,bottom=.15,top=.96)
c=[i/400/n for i in range(401)]; hi=(n+1)/(2*n)
a.fill_between(c,[B(n,1-x) for x in c],hi,color='#dcecec',lw=0); a.plot(c,[B(n,1-x) for x in c],color=teal,lw=2); a.plot([0,1/n],[hi,hi],color=ink,lw=1); a.plot([0,1/n],[0,1/n],color=ink,lw=1,ls='--')
Q=[r for r in R if r['n']==n and r['charge_parameter']==0 and r['stable']==1 and r['cs2']>=0]; E=[r for r in X if r['n']==n]
a.scatter([r['cs2'] for r in Q],[r['vB2'] for r in Q],s=14,color=ink,lw=.3,edgecolor='white',label='Stable models',zorder=3)
a.scatter([r['cs2'] for r in E],[r['vB2'] for r in E],s=36,marker='D',color=rust,edgecolor='white',lw=.6,label='Models built to get close to the limit',zorder=4)
a.text(.01,hi+.015,'Known upper limit'); a.text(.1,B(n,.9)-.07,'New lower limit'); a.text(.11,.15,'If the two speeds were equal',ha='right')
a.set(xlim=(0,.34),ylim=(0,.75),xlabel='Speed of sound, squared (speed of light = 1)',ylabel='Butterfly velocity, squared'); a.grid(axis='y',color='#d9e5e9',lw=.5); a.set_axisbelow(True)
a.legend(frameon=False,loc='lower right',handletextpad=.3)
fig.savefig('blog.png',dpi=220,metadata={'Software':None}); plt.close(fig)
