"""D276 design calculations. No holdout data. Units and resources in BUDGET."""
import numpy as np
from scipy.optimize import brentq
from scipy.sparse import diags, kronsum
from scipy.sparse.linalg import spsolve

I=np.eye(2)
X=np.fliplr(I)
Z=np.diag([1.,-1.])
lo,hi=(1+np.sqrt(2))*np.array([.5,1.])
r=brentq(lambda t:3*t**4-2*t**3-4*t*t-2*t+1,.3022,.3023)
dlin=hi*(1-r*r)/(2*r)

def ratio(b,d,g,a):
    R=np.hypot(d,a*b)
    return g*a*b/(R*(b+R-d))

kstar=brentq(lambda k: ratio(lo,3,8,3*k)+ratio(hi,3,8,3*k)-2,.1352,.1353)
cases=[('linear',dlin,2*np.sqrt(dlin),1.),('rotation',3.,8.,3*kstar)]


def matrix_test(kind,d,g,a):
    # Uneliminated spin and channel, independently compared with the scalar pole.
    for w,h in [(1,.5),(2,1),(1.5,.8)]:
        v=np.array([[-w,h],[h,0.]])
        b=(w+np.sqrt(w*w+4*h*h))/2
        H=10*np.eye(4)+np.kron(v,I-a*X)+np.kron(I,d*(I-Z))
        E,c=np.linalg.eigh(H)
        B=10-E[0]
        q=10+g*c[:,0]@np.kron(I,X)@c[:,0]
        assert abs(B-(b+np.hypot(d,a*b)-d))<1e-12
        assert abs((10-q)/B-ratio(b,d,g,a))<1e-12
        print(kind,'D,g,a,w,h',d,g,a,w,h,'B,sep,bound,abs,rel',
              *(round(t,10) for t in (B,10,q,abs(10-q-B),abs(10-q-B)/B)))


def field_test(side):
    # Whole finite Dirichlet lattice at the two optima, one occupied cell.
    L=diags([-1,2,-1],[-1,0,1],shape=(side,side), dtype=float, format="csr")
    A=64*kronsum(kronsum(L,L),L,format='csr')
    mid=side**3//2
    e=np.eye(1,side**3,mid)[0]
    for kind,d,g,a in cases:
        b=hi
        def force(u):
            if kind=='linear':
                f=4*u-g*g*u/np.hypot(d,g*u)
                x=a*b-g*u[mid]
                f[mid]=4*u[mid]-10+g*x/np.hypot(d,x)
            else:
                f=np.zeros_like(u)
                v=g*u[mid]/d
                f[mid]=-10+g*a*b*np.cos(v)/np.hypot(d*np.cos(v),a*b-d*np.sin(v))
            return f
        u=np.zeros_like(e)
        for _ in range(80):
            new=spsolve(A,-force(u))
            u=new
            if np.max(np.abs(A@u+force(u)))<1e-11: break
        residual=max(abs(A@u+force(u)))
        assert residual<1e-10
        print('box, mode, u_mid, net source, raw source, residual',
              side,kind,u[mid],-sum(force(u)), -sum(force(u))+(4*sum(u) if kind=="linear" else 0),residual)

if __name__=='__main__':
    for case in cases:
        matrix_test(*case)
    field_test(7)
    field_test(11)
