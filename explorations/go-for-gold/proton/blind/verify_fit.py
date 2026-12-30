
import sys,numpy as np
from hide import channels,W
q=np.load(sys.argv[1]);x=q[:33];c=lambda i:x[i]+1j*x[i+1]
h=np.diag(x[:3]);f=np.array([[c(3),c(5),c(7)],[c(5),c(9),c(11)],[c(7),c(11),c(13)]]);g=np.array([[0,c(15),c(17)],[-c(15),0,c(19)],[-c(17),-c(19),0]])
r,s,tu,tl,tD,k=74*c(21),c(23),c(25),c(27),c(29),c(31)
Md,Mu,Me=h+f+g,r*(h+s*f+tu*g),h-3*f+tl*g;MD=r*(h-3*s*f+tD*g)/74;Mn=-MD.T@np.linalg.inv(f)@MD+k*f
def eig(M): # via M^+M and MM^+
    w,R=np.linalg.eigh(M.conj().T@M);w2,L=np.linalg.eigh(M@M.conj().T);L=L.conj();ph=np.diag(L.T@M@R);return L*np.exp(-1j*np.angle(ph)),np.sqrt(np.abs(w)),R
UC,mu,U=eig(Mu);DC,md,D=eig(Md);EC,me,E=eig(Me);_,mn,N=eig(Mn)
print('mu',mu,'md',md,'me',me);K=np.abs(U.conj().T@D);P=np.abs(E.conj().T@N)**2;print('Vus,Vcb,Vub',K[0,1],K[1,2],K[0,2],'s12^2,s23^2,s13^2',P[0,1]/(1-P[0,2]),P[1,2]/(1-P[0,2]),P[0,2],'dm ratio',(mn[1]**2-mn[0]**2)/(mn[2]**2-mn[0]**2))
lr=q[33];a=1/(1+np.exp(-lr));print({k:'%.2e'%v for k,v in channels((UC,DC,EC,U,D,E,N),a,1-a).items()})
