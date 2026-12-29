"""How parallel can two labs' field differences be? 2D open lattice, unit point charges, lab B facing lab A across a gap of one link,
each superposed over a distance L parallel to the gap. If the TOTAL field is measured and fed forward the least noise is gamma=g2,
so such a 'classical' constrained field entangles iff cos(theta)>1/sqrt2. Also direct negativity at gamma=g2 from the exact kernel."""
import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from common import neg
n=41;T=sp.diags([1.]*(n-1),1,shape=(n,n));T=T+T.T;deg=sp.diags(np.array(T.sum(0)).ravel())-T
Lap=(sp.kron(deg,sp.identity(n))+sp.kron(sp.identity(n),deg)).tolil();Lap[0,0]+=1e-9;Lap=Lap.tocsc()   # energy inner product = rho^T Lap^-1 rho
s=np.array([1.,-1.]);a,b=[x.ravel() for x in np.meshgrid(s,s,indexing='ij')];da=a[:,None]-a;db=b[:,None]-b
for gap in (1,2,4):
    for L in (1,2,4,8,16,32):
        y=n//2-L//2;r=np.zeros((n*n,2))
        for k,x in ((0,n//2),(1,n//2+gap)): r[x*n+y,k]=.5;r[x*n+y+L,k]=-.5
        G=r.T@spsolve(Lap,r);co=G[0,1]/np.sqrt(G[0,0]*G[1,1]);g=1.
        N=max(neg(np.exp(t*(-.5*g*(G[0,0]*da**2+G[1,1]*db**2)-g*G[0,1]*da*db-1j*G[0,1]*(np.multiply.outer(a*b,np.ones(4))-a*b)))/4,2,2) for t in np.geomspace(.01,20,60))
        print("gap %d L %2d  cos %.4f  cot %.3f  max negativity at gamma=g2: %.5f"%(gap,L,co,co/np.sqrt(1-co*co),N))
