"""Evaluate at the requested points; singlet check against the 5d potential of dark.tex; flux quantisation."""
import numpy as np, mpmath as mp
from flag import *
np.set_printoptions(linewidth=140,precision=9,suppress=True)
mp.mp.dps=40
def Sig(s1,s2):
    a,b,c=1/mp.mpf(s1),1/mp.mpf(s2),mp.mpf(1); e1=a+b+c;e2=a*b+a*c+b*c;e3=a*b*c
    return -(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-mp.mpf(4)/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
def fluxf(s1,s2):
    q1,q2,q3=qvals([1/s1,1/s2,mp.mpf(1)]); f1=mp.sqrt(q1); return f1,q3/f1
def n12(s1,s2):
    a,b,c=1/s1,1/s2,mp.mpf(1); f1,f2=fluxf(s1,s2)
    N1=b*c/a*f1+a*b/c*(f1+f2); N2=a*c/b*f2+a*b/c*(f1+f2); return N1/N2
def rho1(s1,s2):
    a,b,c=1/s1,1/s2,mp.mpf(1); f1,f2=fluxf(s1,s2); G2=f1**2/a**2+f2**2/b**2+(f1+f2)**2; L=mp.sqrt(24/G2); return L*f1/(4*min(a,b+c))
def report(name,s1,s2,full=True):
    F=Flag(float(s1),float(s2),f1f2=tuple(map(float,fluxf(mp.mpf(s1),mp.mpf(s2)))) if s1!=s2 else None); Q=Quad(F); ev=Q.physical()*F.L2; ev2,k2=Q.algebraic(1)
    print(f'\n== {name}: s=({mp.nstr(mp.mpf(s1),15)},{mp.nstr(mp.mpf(s2),15)}) Sigma={mp.nstr(Sig(s1,s2),3)} f=({F.f1:.8f},{F.f2:.8f}) L^2/R^2={F.L2:.10f}')
    print('   residuals: Einstein %.1e  W sym %.1e  W on gauge %.1e  E2 %.1e/%.1e  alt-gauge spectrum diff %.1e'%(F.einst,Q.asym,np.abs(Q.W@Q.Gauge).max(),Q.resW,Q.resK,np.abs(ev-ev2*F.L2).max()))
    print('   n_phys',len(ev),' gauge rank',Q.rg,'of',Q.nV+len(Q.B2),' K eigenvalues min/max %.6f %.6f'%(Q.kphys.min(),Q.kphys.max()),' alt K min %.4f'%k2.min())
    print('   m2L2:',ev); print('   lowest %.12f'%ev[0], 'BELOW BF' if ev[0]<-4 else 'ok', '; #below BF',(ev<-4-1e-9).sum())
    return ev,F,Q
def singlet_check(s1,s2):
    s1,s2=mp.mpf(s1),mp.mpf(s2); f1,f2=fluxf(s1,s2)
    a,b,c=1/s1,1/s2,mp.mpf(1); N1=b*c/a*f1+a*b/c*(f1+f2); N2=a*c/b*f2+a*b/c*(f1+f2)
    def V(x,y,r):
        c=mp.exp(2*r); a=c*mp.exp(-x)/s1; b=c*mp.exp(-y)/s2
        # G comps: w=R^2 f.. with n fixed: g1=c f1/a,g2=c f2/b,g3=c(f1+f2)/c ; N1=c(bc/a f1+ab/c(f1+f2))
        A=mp.matrix([[c*(b*c/a+a*b/c),c*a*b/c],[c*a*b/c,c*(a*c/b+a*b/c)]]); F=mp.lu_solve(A,mp.matrix([N1,N2]))
        G2=c**2*(F[0]**2/a**2+F[1]**2/b**2+(F[0]+F[1])**2/c**2)
        R6=2*(6*(a*b+a*c+b*c)-(a*a+b*b+c*c))/(a*b*c)
        return (-R6+G2/2)*mp.exp(-4*r)*(mp.exp(x+y)*s1*s2)**(mp.mpf(2)/3)
    v0=(0,0,0)
    ders=[(1,0,0),(0,1,0),(0,0,1)]
    grad=max(abs(mp.diff(V,v0,d)) for d in ders)
    H=mp.matrix(3,3)
    for i in range(3):
        for j in range(3):
            H[i,j]=mp.diff(V,v0,tuple(ders[i][k]+ders[j][k] for k in range(3)))
    g=mp.matrix([[5,2,-18],[2,5,-18],[-18,-18,108]])/3
    # L = R5 - 1/2 g dphi dphi - V ; R_mn=(V/3) g_mn = -4/L5^2 g
    L5=-12/V(0,0,0); ev=mp.eig(mp.inverse(g)*H,left=False,right=False)
    pot=sorted(float(mp.re(e*L5)) for e in ev)
    F=Flag(float(s1),float(s2),rep='triv',f1f2=(float(f1),float(f2))); Q=Quad(F); e2=Q.physical()*F.L2
    print('singlets: dark.tex potential m2L2',np.array(pot),' (grad V %s)'%mp.nstr(grad,2),'\n          this code (adds the axion c~psi~)',e2)
    # Schur complement: solve the axion statically (= harmonic representative of G for the varied metric)
    P=Q.P; nH=3; g=orth(Q.Gauge[Q.n[0]:],rcond=1e-9)
    nP=Q.n[0]; N=sum(Q.n); E=np.zeros((N,N-nP)); E[nP:]=np.eye(N-nP); E[:nP]=-Q.tr[:,nP:]/6
    K=-(E.T@Q.Kin@E); M=-(E.T@Q.W@E); C=null_space(np.hstack([np.zeros((1,3)),(g.T@K)[:,3:]]).reshape(1,-1)) if False else P
    ax=null_space(np.vstack([np.hstack([np.eye(3),np.zeros((3,K.shape[0]-3))]),g.T@K]))[:,0]
    h=np.eye(K.shape[0])[:,:3]; m=h.T@M@h-np.outer(h.T@M@ax,h.T@M@ax)/(ax@M@ax)
    print('          this code, axion eliminated statically:',eigh(m,h.T@K@h)[0]*F.L2,'  metric block alone:',eigh(h.T@M@h,h.T@K@h)[0]*F.L2)
if __name__=='__main__':
    report('KE',2,2); singlet_check(2,2)
    report('CP3-like squashed',4,4); singlet_check(4,4)
    fsys=lambda x,y:[Sig(x,y)*1e3,rho1(x,y)-1]
    for nm,g in (('p1',(2.87736,6.65331)),('p2',(3.55091,6.34568))):
        s1,s2=mp.findroot(fsys,g); print('\n#### ',nm,mp.nstr(s1,25),mp.nstr(s2,25),'Sigma',mp.nstr(Sig(s1,s2),3),' rho_S1',mp.nstr(rho1(s1,s2),20),' n12',mp.nstr(n12(s1,s2),25))
        print('   other convention s_a=alpha_a^2/alpha_3^2: Sigma=',mp.nstr(Sig(1/s1,1/s2),6))
        report(nm,s1,s2); singlet_check(s1,s2)
        if nm=='p1': S1,S2=s1,s2
    r=mp.mpf(16841)/21160
    sol=mp.findroot(lambda x,y:[Sig(x,y)*1e3,n12(x,y)-r],(S1,S2)); a,b=sol
    print('\n#### quantised n1=16841 n2=21160: ds=',mp.nstr(a-S1,6),mp.nstr(b-S2,6),' n12-n12(p1)=',mp.nstr(r-n12(S1,S2),6),'rho-1=',mp.nstr(rho1(a,b)-1,6),'n12 check',mp.nstr(n12(a,b)-r,3))
    ev,F,Q=report('quantised',a,b); singlet_check(a,b)
