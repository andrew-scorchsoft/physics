import pickle,numpy as np,glob
from interior import nh
for g,al in(('g0.25_1500',.1),('g0.4_1500',.1),('e045',.1),('f.5',.1)):
    r=pickle.load(open(f'../out/{g}.pkl','rb'))['rows'];a=np.array([[z[k] for k in('Om','QN','M')] for z in r])
    d=np.diff(a,axis=0);k=np.abs(d[:,1])>1e-3
    # integrate Omega dQ with cubic param
    from scipy.interpolate import CubicSpline as C
    u=np.arange(len(a));O,Q,M=[C(u,a[:,i]) for i in range(3)];uu=(u[2:-3]+.5);res=M(uu,1)-al*O(uu)*Q(uu,1);print(g,'first law max |dM-al Om dQ|/|dM|max',np.abs(res[:80]).max()/np.abs(M(uu,1)[:80]).max())
print('deep/large families: e, end, max Q, x, Nmin, lnh0, kappa(inf), depth')
for t in('f.463','f0464','f.465','f.466','f.467','f.47','f.48','f.5','f.55','f1.0'):
    d=pickle.load(open(f'../out/{t}.pkl','rb'));r=d['rows'];e=d['last'][1][-1];b=e*e/.1;nu2=3.25-1.5*b
    for z in r[::max(1,len(r)//6)]+[r[-1]]:
        x=z['rmin'];print(t,'b=%.4f nu2inf=%.5f x=%.4f Nmin=%.3e lnh0=%.2f Q=%.6g Q/Om^2=%.5f M/Om^3=%.5f psi0=%.5f b0=%.5f nu2(x)=%.6f nod=%d'%(b,nu2,x,z['Nmin'],z['lnh0'],z['QN'],z['QN']/z['Om']**2,z['M']/z['Om']**3,z['psi0'],z['b0'],nh(x,e)[2],z['nod']))
