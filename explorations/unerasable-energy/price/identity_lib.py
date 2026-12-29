import numpy as np
def best(Hpsi,psi,da,db):
    Psi=psi.reshape(da,db);Phi=Hpsi.reshape(da,db);s=Psi.T@Psi.conj();R=Phi.T@Psi.conj()
    w,V=np.linalg.eigh(s);C=V.conj().T@(R+R.conj().T)@V;den=w[:,None]+w[None,:]
    M=np.where(den>1e-11,C/np.where(den>1e-11,den,1),0);M=V@M@V.conj().T
    k=Phi-Psi@M.T; m=np.vdot(Psi,k).real
    return np.sqrt(max(0,np.vdot(k,k).real-m*m)),M
def qfi(rho,drho):
    w,V=np.linalg.eigh(rho);D=V.conj().T@drho@V;den=w[:,None]+w[None,:]
    return float(np.sum(np.where(den>1e-11,2*abs(D)**2/np.where(den>1e-11,den,1),0)))
