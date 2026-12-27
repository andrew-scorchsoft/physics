from ad import *
P,u,a,q2=start('sol_C102_004.npz'); P.setref(u); print(P.nw,P.ns)
r,J,Ra,Rq=resj(P,u,a,q2)
import types
def factor32(o,rows):
    ns=o.ns; nb=rows[0][1].shape[1]; g=(o.p+2)//2; ng=max(1,ns//g); ed=[k*g for k in range(ng)]+[ns]; gi=np.zeros(ns,int); h=o.p//2
    for k in range(ng): gi[ed[k]:ed[k+1]]=k
    F=[]; X=None; f4=np.float32
    for k in range(ng):
        m=(ed[k+1]-ed[k])*nb; A=np.zeros((m,m),order='F'); C=np.zeros((m,(ed[k+2]-ed[k+1])*nb),order='F') if k<ng-1 else None; Lm=np.zeros((m,(ed[k]-ed[k-1])*nb),order='F') if k else None
        for i in range(ed[k],ed[k+1]):
            js,B=rows[i]; ri=(i-ed[k])*nb
            for t,j in enumerate(js):
                if not (abs(o.D1[i,j])>0 or i==j or abs(o.D2[i,j])>0): continue
                kk=gi[j]; T={k:A,k-1:Lm,k+1:C}[kk]; cj=(j-ed[kk])*nb; T[ri:ri+nb,cj:cj+nb]=B[t]
        sc=1/np.maximum(np.maximum(np.abs(A).max(1),np.abs(Lm).max(1) if k else 0),1e-300); A=(A*sc[:,None]).astype(f4,order='F')
        if k:
            Lm=(Lm*sc[:,None]).astype(f4,order='F'); nz=np.nonzero(np.abs(Lm).max(0)>0)[0]; A-=Lm[:,nz]@X[nz]
        lu=sl.lu_factor(A,overwrite_a=True,check_finite=False)
        X=None
        if k<ng-1:
            C=(C*sc[:,None]).astype(f4,order='F'); nz=np.nonzero(np.abs(C).max(0)>0)[0]; X=np.zeros(C.shape,f4,order='F'); X[:,nz]=sl.lu_solve(lu,C[:,nz],overwrite_b=True,check_finite=False)
        F.append((lu,sc,Lm,X))
    o.detsign=0; return ed,nb,F
def solve32(o,fac,b):
    ed,nb,F=fac; b=b.reshape(o.ns*nb,-1); Y=[]; f4=np.float32
    for k,(lu,sc,Lm,X) in enumerate(F):
        y=(b[ed[k]*nb:ed[k+1]*nb]*sc[:,None]).astype(f4)
        if k: y-=Lm@Y[-1]
        Y.append(sl.lu_solve(lu,y,check_finite=False))
    for k in range(len(F)-2,-1,-1): Y[k]=Y[k]-F[k][3]@Y[k+1]
    return np.concatenate(Y).astype(float)
if __name__=='__main__':
    t=time.time(); rows,_,_,_=P.system(u,a,q2); t1=time.time(); print('sys',t1-t)
    L=LU(); L.fac=P.factor(rows); t2=time.time(); print('fac64',t2-t1); x,k,ok=ksolve(P,J,-Ra,L,1e-5); print(k,ok,time.time()-t2)
    t2=time.time(); L2=LU(); L2.fac=factor32(P,rows); t3=time.time(); print('fac32',t3-t2)
    P.solve=types.MethodType(solve32,P); y,k,ok=ksolve(P,J,-Ra,L2,1e-5); print(k,ok,time.time()-t3,np.abs(x-y).max(),np.abs(x).max())
