"""Figures and summary numbers from curve.csv, linear_third.csv, sample_*.csv and table.csv."""
import csv,glob
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ink,rust,teal='#173348','#ad471a','#007575'
mpl.rcParams.update({'font.size':8,'text.color':ink,'axes.labelcolor':ink,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#8da2ac','pdf.fonttype':42})
rd=lambda f:list(csv.DictReader(open(f)))
def save(fig,p): fig.savefig(p+'.pdf',metadata={'CreationDate':None,'Creator':'Andrew Ward'}); fig.savefig(p+'.png',dpi=110); plt.close(fig)
T=[tuple(float(r[k]) for k in('s','lower','upper')) for r in rd('table.csv')]; c=[(float(r['s']),float(r['C_star'])) for r in rd('curve.csv')]
fig,a=plt.subplots(figsize=(6.3,3.1)); fig.subplots_adjust(left=.095,right=.985,bottom=.15,top=.97)
a.grid(axis='y',color='#d9e5e9',lw=.5); a.set_axisbelow(True)
x=[];lo=[];hi=[]
for p,q in zip(T[:-1],T[1:]): x+=[p[0],q[0]];lo+=[p[1],p[1]];hi+=[q[2],q[2]]
a.fill_between(x,lo,hi,color='#cfe5e5',lw=0,label='Proved range for the limit')
a.plot([p[0] for p in c],[p[1] for p in c],color=teal,lw=2,label='Stiffest star at its stability limit (numerical)')
a.plot([T[0][0],T[-1][0]],[T[0][1],T[-1][1]],ls='',marker='D',ms=5.5,color=rust,mec='white',mew=.7,label='Exact limits')
C0=2.073*1.476625/12.49; a.axhline(C0,color=ink,lw=1,ls='--'); a.text(.995,C0+.0025,'PSR J0740+6620, central values',ha='right',fontsize=7.2)
a.set(xlim=(.32,1.01),ylim=(.235,.365),xlabel='Largest squared sound speed allowed, as a fraction of light speed squared',ylabel='$GM/Rc^2$'); a.legend(frameon=False,loc='upper left',fontsize=7.4)
save(fig,'limits')
R=[r for f in sorted(glob.glob('sample_*.csv')) for r in rd(f)]; st=[r for r in R if r['stable']=='1']; J0=.6; M=lambda J:J/(J+J0)
Cs=.2707336513; pc=[.2269,-.0336,.0274,-.0342,-.0066]
g=[float(v) for v in open('barrier.txt').read().split()]
def bar(J):
    m=M(J); JV=J0*1.6/(1-1.6)
    if 0<=m<=.5: return Cs+(g[0]-Cs)*m/.5
    if .5<m<=1.6: return g[0]+(g[1]-g[0])*(m-.5)/1.1
    return sum(p*(J-JV)**i for i,p in enumerate(g[1:]))
gap=[bar(float(r['J']))-float(r['C']) for r in st]
print('stars',len(R),'stable',len(st),'largest stable C %.6f'%max(float(r['C']) for r in st),'smallest gap below barrier %.5f'%min(gap))
L=[(M(float(r['J'])),float(r['C'])) for r in rd('linear_third.csv')]
fig,a=plt.subplots(figsize=(6.3,3.0)); fig.subplots_adjust(left=.095,right=.985,bottom=.155,top=.97); a.grid(axis='y',color='#d9e5e9',lw=.5); a.set_axisbelow(True)
P=[(M(float(r['J'])),float(r['C'])) for r in st]; a.scatter([p[0] for p in P],[p[1] for p in P],s=5,color='#7fa9b0',lw=0,label='Random stable stars',rasterized=False)
L=sorted(L); a.plot([p[0] for p in L if 0<=p[0]<=2.2],[p[1] for p in L if 0<=p[0]<=2.2],color=ink,lw=1.4,label='Stiffest stars')
m=np.linspace(0,1.6,200); a.plot(m,[bar(J0*q/(1-q)) if abs(q-1)>1e-9 else np.nan for q in m],color=rust,lw=2,label='Barrier')
a.plot([0],[Cs],marker='D',ms=6,color=rust,mec='white',mew=.7); a.annotate('Limit, 0.2707',(0,Cs),(.05,.2735),fontsize=7.4)
a.set(xlim=(-.02,1.6),ylim=(.06,.29),xlabel='Stability margin $M$ at the surface (zero at the edge of stability)',ylabel='$GM/Rc^2$'); a.legend(facecolor='white',edgecolor='white',framealpha=1,loc='lower left',ncol=3,fontsize=7.4,markerscale=2)
save(fig,'barrier')
R=sorted((float(r['s']),float(r['C_star_over_s']),float(r['centre_to_surface_density'])) for r in rd('small_s.csv'))
fig,ax=plt.subplots(1,2,figsize=(6.3,2.25)); fig.subplots_adjust(left=.075,right=.985,bottom=.2,top=.88,wspace=.22)
for a,i,lim,lab,t in ((ax[0],1,2.4345,'2.43','A    Compactness divided by the cap'),(ax[1],2,14.042,'14.04','B    Density at the centre / at the surface')):
    a.set_axisbelow(True); a.grid(axis='y',color='#d9e5e9',lw=.5); a.axhline(lim,color=ink,lw=1,ls='--'); a.plot([r[0] for r in R],[r[i] for r in R],color=teal,lw=2)
    q=[r for r in R if abs(r[0]-1/3)<1e-6][0]; a.plot([q[0]],[q[i]],marker='D',ms=5.5,color=rust,mec='white',mew=.7); a.annotate('Cap 1/3',(q[0],q[i]),(-8,-12) if i==1 else (-8,-13),textcoords='offset points',ha='right',fontsize=7.2)
    a.text(1,lim*1.03,f'Critical gas cloud, {lab}',ha='right',fontsize=7.2); a.set_xscale('log'); a.set(ylim=(0,lim*1.18),xlabel='Cap $s$'); a.set_title(t,fontsize=8.5,loc='left',fontweight='bold')
save(fig,'cloud')
