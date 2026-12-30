"""Compare the paper's degree-31 rational functions (read as text from referee-1-flag8.py, nothing executed) with the 12 C-odd masses from coords11d,
and redo the step-4 sign test with whole numbers.  usage: rho_test.py signs | rho u | unfixed point"""
import sys,re,ast,flag; from flag import *; from math import comb
src=open('../../../checks/referee-1-flag8.py').read(); i=src.index('NUM={')+4; d=0
for j in range(i,len(src)):
    d+=(src[j]=='{')-(src[j]=='}')
    if d==0: break
NUM=ast.literal_eval(src[i:j+1])
def shift(c,p,q,r,s):          # sum c_k u^k, u=(p+q y)/(r+s y), times (r+s y)^n
    n=len(c)-1; out=[0]*(n+1)
    def mul(a,b): 
        o=[0]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): o[i+j]+=x*y
        return o
    pw=lambda a,b,m:[comb(m,k)*a**(m-k)*b**k for k in range(m+1)]
    for k,x in enumerate(reversed(c)):
        for m,y in enumerate(mul(pw(p,q,k),pw(r,s,n-k))): out[m]+=x*y
    return out
def parity(sp_,md):
    s=np.array([1. if abs(np.real(t[0,1]) )<1e-12 and abs(np.imag(t[0,1]))>0 else -1. for t in su3()]); s[6]=s[7]=-1   # T->T* : real part of -i lambda/2 flips
    out={1:{},-1:{}}
    s=np.array([1. if np.allclose(t.imag,0) else -1. for t in su3()])
    f=sp_.f; assert np.allclose(np.einsum('abc,a,b,c->abc',f,s,s,s),f)
    for k,L_ in md.items():
        X=[]
        for t in L_:
            y=t.copy()
            for ax in range(t.ndim): y=y*np.reshape(s[:t.shape[ax]],[-1 if i==ax else 1 for i in range(t.ndim)])
            X.append((np.ravel(t),np.ravel(y)))
        A=np.array([x[0] for x in X]).T; B=np.array([x[1] for x in X]).T; P=np.linalg.lstsq(A,B,rcond=None)[0]; w,V=np.linalg.eigh((P+P.T)/2)
        for sg in (1,-1): out[sg][k]=[sum(c*t for c,t in zip(V[:,i],L_)) for i in range(len(w)) if abs(w[i]-sg)<1e-6]
    return out
if sys.argv[1]=='signs':
    for s,(c,den) in NUM.items():
        a=shift(c,58,1,1,0); b=shift(c,8,14,1,1); print('s=',s,len(c),'coefficients; den',den,'| u=58+y all negative:',all(x<0 for x in a),'| u=(8+14y)/(1+y) all positive:',all(x>0 for x in b),'| limit at infinity',c[0]/den)
elif sys.argv[1]=='rho':
    u=float(sys.argv[2]); e2=(u*u-8*u+720)/4/(u*u+512); e3=(u-26)*(u*u-88*u+2800)/54/(u-48)/(u*u+512); A=np.sort(np.roots([1,-1,e2,-e3]).real)
    flag.GUESS=A[2]/A[1]; p,cost,(met,L,G)=solve(A[2]/A[0]); bg=background(sp,met,L,G); pm=parity(sp,md)
    for sg in (1,-1):
        w,lin=spectrum(sp,bg,pm[sg],L); print('u',u,'parity',sg,len(w),'modes',np.array2string(w.real,precision=7,max_line_width=200))
        if len(w)==12:
            for s,(c,den) in NUM.items():
                S=float(s)/4; r=np.prod(S+w.real/4); q=np.polyval([float(x) for x in c],u)/den/((u-48)**7*(u*u-16*u+928)**12); print('   rho_s, s=',S,': from 11D',r,' paper',q,' ratio-1',r/q-1)
else:
    P={'p1':(2.8773649848,6.6533141223,-5.9551536081),'worst':(3.2017,1.3986,-4.45275812)}; s1,flag.GUESS,x=P[sys.argv[2]]
    p,cost,(met,L,G)=solve(s1); bg=background(sp,met,L,G)
    for X in (x,x+.3): 
        s=svd(matrix(sp,bg,md,L,2+(4+X+0j)**.5,fixed=False),compute_uv=0); print(sys.argv[2],'no gauge fixed, 50 unknowns, x=',X,'zero singular values',(s<1e-5*s[0]).sum(),'around the gap',s[27:32])
