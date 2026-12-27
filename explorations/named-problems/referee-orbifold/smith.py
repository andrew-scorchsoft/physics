import numpy as np
def smith(A):
    A=A.copy(); m,n=A.shape; U=np.eye(m,dtype=int).astype(object); V=np.eye(n,dtype=int).astype(object); t=0
    while t<min(m,n):
        nz=[(abs(A[r,c]),r,c) for r in range(t,m) for c in range(t,n) if A[r,c]!=0]
        if not nz: break
        _,r,c=min(nz); A[[t,r]]=A[[r,t]]; U[[t,r]]=U[[r,t]]; A[:,[t,c]]=A[:,[c,t]]; V[:,[t,c]]=V[:,[c,t]]
        ok=True
        for r in range(t+1,m):
            q=A[r,t]//A[t,t]; A[r]-=q*A[t]; U[r]-=q*U[t]; ok&=A[r,t]==0
        for c in range(t+1,n):
            q=A[t,c]//A[t,t]; A[:,c]-=q*A[:,t]; V[:,c]-=q*V[:,t]; ok&=A[t,c]==0
        if ok:
            bad=[(r,c) for r in range(t+1,m) for c in range(t+1,n) if A[r,c]%A[t,t]]
            if bad: A[t]+=A[bad[0][0]]; U[t]+=U[bad[0][0]]
            else: t+=1
    return U,A,V
