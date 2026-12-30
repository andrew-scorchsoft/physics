"""A control for functional.py. Put in one heavy spin-2 state by hand, exchanged in the s, t and u channels with conserved vertices, and work out its share of a_2
by contour integrals. It must equal what the kernels, Wigner functions and crossing rule say, for every elastic helicity."""
import numpy as np,functional as F,regge
def heavy_control(M2=90.,t=-17.):
    """put in one heavy spin-2 state by hand (s-, t- and u-channel exchange) and check that its share of a_2 is what functional.py's kernels, Wigner functions and crossing say"""
    m=F.m;prs=[(a,b) for a in m for b in m]
    def num(P,E,i,j,k,l):
        A=regge.vert(P[i],P[j],E[i],E[j]);B=regge.vert(P[k],P[l],E[k],E[l]);A,B=(A+np.swapaxes(A,-1,-2))/2,(B+np.swapaxes(B,-1,-2))/2;e=regge.eta
        return np.einsum('ma,nb,...mn,...ab->...',e,e,A,B)-np.einsum('...ab,ab->...',A,e)*np.einsum('...ab,ab->...',B,e)/3
    def res(th_t):   # numerator of 1/(M2-s) at s=M2, 25x25 in helicity pairs
        P,e=regge.kin(M2,th_t);return np.array([[num(P,[e[0][h[0]],e[1][h[1]],e[2][g[0]],e[3][g[1]]],0,1,2,3) for g in prs] for h in prs]).real
    z=lambda t_:np.array([1+2*t_/(M2-4)]);D=lambda t_:F.wig(np.array([2]),z(t_))[0][F.IDX][:,:,0]
    t1=-31.;d1=D(t1);R=np.where(abs(d1)>1e-9,res(t1)/np.where(abs(d1)>1e-9,d1,1),0);R=R*(abs(F.LAM)<=2)[:,None]*(abs(F.LAM)<=2)[None]
    s=np.sign(R[12,12]);R=R*s
    ev=np.linalg.eigvalsh((R+R.T)/2);fac=abs(res(t)*s-R*D(t)).max()/abs(R).max()
    chi=np.arcsin(2*np.sqrt(-t)/np.sqrt((M2+t)*(M2-4)));Dp,Dm=F.d2(np.array([chi]))[0],F.d2(np.array([-chi]))[0];c=2-t/2;w=np.exp(2j*np.pi*(np.arange(48)+.5)/48);err=0
    for a,b in((0,0),(1,0),(1,1),(1,-1),(2,0),(2,1),(2,2)):
        def arc(Rad):
            S=c+Rad*w;P,e=regge.kin(S,t);E=[e[0][a],e[1][b],e[2][a],e[3][b]];o=0
            for i,j,k,l in((0,1,2,3),(0,2,1,3),(0,3,1,2)): q=P[i]+P[j];o=o+num(P,E,i,j,k,l)/(M2+np.einsum('...a,...a',q,q@regge.eta))
            return s*(o*w**-2).mean()/Rad**2
        V,W=[np.outer(X[:,2-a],X[:,2+b]).ravel() for X in(Dp,Dm)];i=F.ip(a,b);want=(R[i,i]*D(t)[i,i]+V@(R*D(t))@W)/(M2-c)**3
        got=arc(45.)-arc(400.);err=max(err,abs(got-want)/abs(want))
    return dict(least_eigenvalue=ev[0]/ev[-1],factorises=fac,error=err)
if __name__=="__main__": print(heavy_control(),heavy_control(120.,-40.))
