from hv import *
def modes(R,M=24,lmax=3.5):
    p=np.sqrt(1+6*R*R); y=cgl(M); psi=(y+1)*np.pi/2; D,_=bary(y); D=D*2/np.pi; D2=D@D; m=M+1
    ref=Ref('L',np.full(m,-400.),psi,R); e=ref.args()
    u=np.zeros((m,6)); u[:,2]=u[:,4]=1; u[:,5]=np.sqrt((1+3*R*R)/(1+6*R*R))*np.sqrt(2)
    j=[]
    for f in range(6): j+= [u[:,f]]+[0*u[:,f]]*5
    ii=np.arange(1,M)
    J=eom.jac(*[a[ii] for a in j+e]); 
    A=[np.zeros((m,6,m,6)) for _ in range(3)]
    for r in range(6):
        for f in range(6):
            c=[np.broadcast_to(J[r*36+6*f+d],(m-2,))[:,None] for d in range(6)]
            A[0][ii,r,:,f]=c[0]*np.eye(m)[ii]+c[2]*D[ii]+c[5]*D2[ii]
            A[1][ii,r,:,f]=c[1]*np.eye(m)[ii]+c[4]*D[ii]; A[2][ii,r,:,f]=c[3]*np.eye(m)[ii]
    for i in (0,M):
        for k,f in enumerate((0,1,5,2)): A[0][i,k,:,f]=D[i]
        A[0][i,4,i,3]=1; A[0][i,5,i,4]=1; A[0][i,5,i,1]=-2
    A=[a.reshape(6*m,6*m) for a in A]; n=6*m
    P=np.block([[np.zeros((n,n)),np.eye(n)],[-A[0],-A[1]]]); Q=np.block([[np.eye(n),np.zeros((n,n))],[np.zeros((n,n)),A[2]]])
    w,v=sl.eig(P,Q); lam=w/p; ok=np.isfinite(w)&(np.abs(lam)<lmax); return lam[ok],v[:n,ok].reshape(m,6,-1),psi
if __name__=='__main__':
    for R in (1e-6,.3,1.,3.):
        l,v,psi=modes(R); k=np.argsort(l.real); print(R,'gamma2',gammaL(R)); print(np.round(l[k],4))
