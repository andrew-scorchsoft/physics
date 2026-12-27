from seed import *
np.set_printoptions(linewidth=200,precision=3)
d=pickle.load(open('../cl-heavy/bare_A_n8_a6.7500.pkl','rb'))
for rp in (.1,.03):
    g,U=seed(d,8.,8.,rp,20,48,zc=1.519,bl=1.,dl=.3 if rp==.1 else .1); g.setref(U); R=g.F(U)[0]; 
    print(rp,'x rp^2'); 
    for i in (0,1,2,4,7,10,13,16,20,25,30,35,40): print(i,'%.3f'%(g.R[i]/g.p['rh']),np.abs(R[i]).max(0)[:6]*rp**2, 'U',U[i,::19,:6].ravel())
