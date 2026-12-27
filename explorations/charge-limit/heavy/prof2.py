import numpy as np, time, scipy.linalg as sl
m=560; rng=np.random.default_rng(0); A=rng.random((m,m))+m*0.05*np.eye(m); B=rng.random((m,m+2))
def rinv(A):
    n=len(A)
    if n<=70: return np.linalg.inv(A)
    k=n//2; a=rinv(A[:k,:k]); b=A[:k,k:]; c=A[k:,:k]; ab=a@b; S=rinv(A[k:,k:]-c@ab); ca=c@a; o=np.empty_like(A)
    x=S@ca; o[k:,k:]=S;o[k:,:k]=-x;o[:k,:k]=a+ab@x;o[:k,k:]=-ab@S; return o
def rsolve(A,B):
    n=len(A)
    if n<=64: return np.linalg.solve(A,B)
    return None
for nm,f in dict(np=lambda:np.linalg.solve(A,B),sci=lambda:sl.lu_solve(sl.lu_factor(np.asfortranarray(A),check_finite=False),np.asfortranarray(B),check_finite=False),inv=lambda:np.linalg.inv(A)@B,rinv=lambda:rinv(A)@B,gemm=lambda:A@B).items():
    ts=[]
    for _ in range(6): t=time.time(); X=f(); ts.append(time.time()-t)
    print(nm,min(ts),np.median(ts),np.abs(A@X-B).max())
