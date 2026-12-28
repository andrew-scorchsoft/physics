from thr import *
import glob
from scipy.optimize import least_squares
fs=sys.argv[1:]; G=[flat(f) for f in fs]; L=-np.log([g['lmin'] for g in G]); r=np.array([g['r'] for g in G]); a=np.array([g['a'] for g in G]); print('L',L.round(2),'r',r.round(5),'a',a.round(4)); nu=[g['nu2'] for g in G]; print('pi/|nu| - L',[round(np.pi/np.sqrt(-n)-l,2) if n<0 else '%.4f'%n for n,l in zip(nu,L)],'r*',G[-1]['rs'])
for nm,mod,p0 in (('r0-C/(L+b)^2',lambda p,L:p[0]-p[1]/(L+p[2])**2,(r[-1]*1.02,10.,3.)),('r0-C/(L+b)^2-D/(L+b)^3',lambda p,L:p[0]-p[1]/(L+p[2])**2-p[3]/(L+p[2])**3,(r[-1]*1.02,10.,3.,0.)),('power (L+b)^-p',lambda p,L:p[0]-p[1]/(L+p[2])**p[3],(r[-1]*1.03,10.,3.,2.)),('exp',lambda p,L:p[0]-p[1]*np.exp(-p[2]*L),(r[-1]*1.01,.3,.1))):
    for y,ny in ((r,'r'),(a,'a')):
        for n in (4,6,len(r)):
            if n>len(r) or n<len(p0): continue
            q=list(p0); 
            if ny=='a': q[0]=y[-1]*1.02; q[1]*=5
            s=least_squares(lambda p:(mod(p,L[-n:])-y[-n:])/1e-4,q,x_scale=np.abs(q)+.1,max_nfev=4000); print('  %s %s last %d: limit %.4f  other %s rms %.1e'%(nm,ny,n,s.x[0],s.x[1:].round(3),np.sqrt(np.mean(s.fun**2))*1e-4))
