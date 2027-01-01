# Local algebra and generic physical column summation.
# Can a non-degenerate on-shell set reproduce the finite shift without replacing the entire hard block by a soft theorem?
# Falsifier: a nonzero representation difference or mismatch in the full replacement sum.
import numpy as np
from sympy import symbols,I,Rational as R,simplify
x=symbols("x",real=True)
a=1/x**2; b=1/(1+x*x)
gm=I/(2*x**2)
gg=sum([(-3*I*x+s)/(2*x*x*(x-s*I)) for s in (-1,1)])
tg=sum([I*(x+s*I)/(2*x*(x-s*I)) for s in (-1,1)])
for u in [0,1]:
    tr=10-2*u
    tf=I/4*((10*tr*I/(2*x)-2*I*x*tr*b)/x-(1-u)*10*tg/x)
    gauge=-I/4*(tr*gm+(1-u)*gg)
    m=2*I*a*b
    ga=-(1+2*x*x)*m
    aux=(tr*m-2*(1-u)*ga)/(16*I)
    Rwall=(12-4*u)*(a-b)+4*(1-u)*b
    print('u=',u,'components', list(map(simplify,[tf,gauge,aux,Rwall])), 'total',simplify((tf+gauge+aux+Rwall)/b))
    assert simplify((tf+gauge+aux+Rwall)/b)==-5*u

s=np.diag([1.,-1.]); h=np.fliplr(np.eye(2)); q=np.eye(2)
gam=np.array([np.kron(np.kron(a,b),np.eye(4)) for a,b in [(s,q),(h,s),(h,h)]])
eye=np.eye(16)
def slash(k,sgn=1):
    return sgn*k[0]*eye + np.einsum("i,ijk->jk",k[1:],gam)
def dot(k,l):return -k[0]*l[0]+k[1:]@l[1:]
def ratio(U,columns):
   d=np.linalg.det(U)
   ans=[]
   for i in range(16):
       V=U.copy()
       V[:,i]=columns[:,i]
       ans.append(np.linalg.det(V)/d)
   return np.sum(ans)
for t in (0.03,0.005,.0003):
   p=np.array([t,t,0,0]); l=np.array([-1,1.,0,0])/(2*t)
   k=np.array([[(-1)**j,0,np.cos(j*np.pi/8),np.sin(j*np.pi/8)] for j in range(16)])
   k[[0,8]]=[[1-t/2,-t/2,np.sqrt(1-t),0],[1-t/2,-t/2,-np.sqrt(1-t),0]]
   assert np.linalg.norm(k.sum(0)+p)<1e-14
   assert all(abs(dot(j,j))<1e-14 and abs(dot(j,p))>.5*t for j in k)
   assert min(abs(dot(j,k[r])) for i,j in enumerate(k) for r in range(i))>.03
   rng=np.random.default_rng(1)
   U=np.array([(eye-slash(j)/j[0]/2)@rng.normal(size=16) for j in k]).T
   assert all(np.linalg.norm(slash(j)@c)<1e-13 for j,c in zip(k,U.T))
   assert np.linalg.cond(U)<500
   hardm=k.copy(); hardm[:,0]*=-1; hardm/=2*k[:,:1]**2
   aa=[dot(l,j) for j in k]
   b=[dot(p,j) for j in hardm]
   assert abs(sum(aa)+1)<1e-10
   lp=slash(l,-1)@slash(p)
   pl=slash(p,-1)@slash(l)
   for u in (0,1):
       # leading operators O(t^0) per leg in i pi g_c.
       NS=np.array([((-1-a)*c-pl@c/4 if u else -1.5*c) for a,c in zip(aa,U.T)]).T
       RR=-1.5*U
       # scalar excess, mixed subtraction
       plusDsc=U*np.array([-2-u*y for y in aa])
       plusAsc=-2*U
       results=[ratio(U,D) for D in [NS,RR,plusDsc,plusAsc,NS-plusDsc,RR-plusAsc]]
       expected=[-24+5*u,-24,-32+u,-32,8+4*u,8]
       assert np.allclose(results,expected,atol=2e-8,rtol=0)
       print('t', t, 'u',u,'cond',np.linalg.cond(U),'sum of column ratios',np.round(results,8))
