import numpy as np, ast, re
from anal import load
lines=open('../out/figdata.txt').read().split('\n')
def pts(l): return np.array(ast.literal_eval(l[l.index('[('):]))
def dist(P,X,Y):
    # nearest normalised distance to my polyline and mass error at closest point
    sx=np.ptp(P[:,0]) or 1; sy=np.ptp(P[:,1]) or 1; o=[]
    t=np.linspace(0,1,41)[:,None]
    A=np.column_stack([X/sx,Y/sy]); D=(A[:-1,None,:]*(1-t[None])+A[1:,None,:]*t[None]).reshape(-1,2)
    for x,y in P: 
        d=D-[x/sx,y/sy]; i=np.argmin((d**2).sum(1)); o.append(np.hypot(*d[i]))
    return np.array(o)
E=lambda f:load('../out/'+f+'.txt')
red=np.vstack([E('redup_0.58')[::-1],E('reddn_0.58')]); red=red[red[:,5]>0]
g58=E('green_0.58'); m6=E('main_0.60'); det=E('detdn_0.60')[::-1]
c={'green58':g58,'red58':red,'green6':m6}
def show(name,l,X,Y): 
    d=dist(pts(l),X,Y); print('%-48s max dist %.4f median %.4f (fraction of axis range of the curve)'%(name,d.max(),np.median(d)), np.round(d,3))
L=[l for l in lines if l.startswith('small') and 'left' in l]; R=[l for l in lines if l.startswith('small') and 'right' in l]
show('fig2L green vs mine 0-node scalar',L[0],g58[:,0],g58[:,2]); show('fig2L BLUE vs mine 0-node gauge',L[1],red[:,0],red[:,2]); show('fig2L RED vs mine 0-node gauge',L[2],red[:,0],red[:,2])
show('fig2R green',R[0],g58[:,3],g58[:,2]); show('fig2R red',R[3],red[:,3],red[:,2]);show('fig2R blue',R[6],red[:,3],red[:,2])
L=[l for l in lines if l.startswith('large') and 'left' in l]; R=[l for l in lines if l.startswith('large') and 'right' in l]
show('fig3L green',L[0],m6[:,0],m6[:,2]); show('fig3R green',R[0],m6[:,3],m6[:,2])
F=[l for l in lines if l.startswith('fig5')]
show('fig5L green',F[0],g58[:,4]/5.8,g58[:,2]);show('fig5L red',F[1],red[:,4]/5.8,red[:,2]);show('fig5R green',F[2],m6[:,4]/6,m6[:,2])
# first law
for n,a in (('main0.60',m6),('red0.58',red),('main0.75',E('main_0.75')),('green0.58',g58)):
    dM=np.diff(a[:,2]);dN=np.diff(a[:,3]); k=(np.abs(dN)>1e-3)&(np.abs(dN)<.05*a[1:,3]); om=(a[1:,4]+a[:-1,4])/20
    print('first law',n,'max rel err',np.max(np.abs(dM[k]/dN[k]/om[k]-1)),'median',np.median(np.abs(dM[k]/dN[k]/om[k]-1)))
# energy against the extremal RN hole of the same charge
from scipy.optimize import brentq
for n,q in (('main_0.60',.6),('main_0.70',.7),('reddn_0.58',.58)):
    a=E(n); out=[]
    for row in a[::max(1,len(a)//10)]:
        Es=row[3]*q/2.5; rs=brentq(lambda r:2*r*np.sqrt(1+3*r*r)-Es,1e-9,50); out.append((round(row[3],3),round(row[2]/(10*(rs+2*rs**3)),6)))
    print('M_star/M_extRN at equal charge',n,out)
print('largest mass on cut-off figures: q=.58 fig2',5.189,'fig5',5.445,'fig4',5.446,'; mine',5.6133)
