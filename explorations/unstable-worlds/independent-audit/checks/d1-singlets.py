# 5D reduction on the flag: singlets b1,b2,b3 (alpha_a=e^{b_a}) and axion xi (c3=xi psi~). l_P=1.
# action (1/2k^2) int R - G_ij X'X' - V ; wall (1/2k^2) int 16 pi e^{2b1-(8/3)S}; k1->k1-16pi inside
import mpmath as mp
mp.mp.dps=60
pi=mp.pi
def V(X,k,ax=True):
    b1,b2,b3,xi=X; S=b1+b2+b3
    A=[mp.e**(2*b) for b in (b1,b2,b3)]
    P=A[0]*A[1]*A[2]
    # Ricci scalar: 2*(R11+R33+R55) in orthonormal frame, from (eoms) = R_ab in units below
    a1,a2,a3=A
    R=2*((a1**2-a2**2-a3**2+6*a2*a3)+(a2**2-a1**2-a3**2+6*a1*a3)+(a3**2-a1**2-a2**2+6*a1*a2))/P
    K=[q+4*xi for q in k]
    G2=K[0]**2/(a2*a3)**2+K[1]**2/(a1*a3)**2+K[2]**2/(a1*a2)**2
    return mp.e**(-mp.mpf(4)/3*S)*(-R+G2/2)
def Gm(X):
    S=X[0]+X[1]+X[2]; G=mp.matrix(4,4)
    for i in range(3):
        for j in range(3): G[i,j]=mp.mpf(4)/3+(2 if i==j else 0)
    G[3,3]=2*mp.e**(-2*S)
    return G
h=mp.mpf(10)**-15
def grad(f,X):
    g=[]
    for i in range(4):
        s=h*(1 if i<3 else sc); Y=list(X);Z=list(X);Y[i]+=s;Z[i]-=s; g.append((f(Y)-f(Z))/(2*s))
    return mp.matrix(g)
def hess(f,X):
    H=mp.matrix(4,4)
    st=[mp.mpf(10)**-12*(1 if i<3 else sc) for i in range(4)]
    for i in range(4):
        for j in range(i,4):
            v=0
            for si in(1,-1):
                for sj in(1,-1):
                    Y=list(X);Y[i]+=si*st[i];Y[j]+=sj*st[j]; v+=si*sj*f(Y)
            H[i,j]=H[j,i]=v/(4*st[i]*st[j])
    return H
def vac(k,X0):
    X=mp.matrix(X0)
    for it in range(60):
        g=grad(lambda Y:V(Y,k),X); H=hess(lambda Y:V(Y,k),X)
        d=mp.lu_solve(H,-g); X=X+d
        if max(abs(d[i]) for i in range(3))<mp.mpf(10)**-26: break
    return X
def sig(X): S=X[0]+X[1]+X[2]; return 16*pi*mp.e**(2*X[0]-mp.mpf(8)/3*S)
def info(X,k):
    k0=mp.sqrt(-V(X,k)/12); L=1/k0
    M=mp.inverse(Gm(X))*hess(lambda Y:V(Y,k),X)/2   # X''+4kX' = M X
    E,EV=mp.eig(M)
    K1=k[0]+4*X[3]; S=X[0]+X[1]+X[2]
    dV=16*pi*K1*mp.e**(-mp.mpf(4)/3*S-4*X[1]-4*X[2])
    return k0,[mp.re(e)*L**2 for e in E],M,E,EV,dV/(4*k0*sig(X))
def start(s1,s2,R):
    a1,a2,a3=R**2/s1,R**2/s2,R**2
    q1=2*a1/(3*a2*a3)*(a2**2-5*a1**2+a3**2-6*a2*a3+12*a1*(a2+a3))
    q2=2*a2/(3*a1*a3)*(a1**2-5*a2**2+a3**2-6*a1*a3+12*a2*(a1+a3))
    # g_a = R^2 f_a
    q3=(5*(a1**4+a2**4)-(12*a1**2+12*a2**2+2*a1*a2)*a1*a2-6*(2*a1**3+2*a2**3-(a1+a2)*a1*a2)*a3-6*a1*a2*a3**2+12*(a1+a2)*a3**3-5*a3**4)/(3*a1*a2*a3)
    g1=mp.sqrt(q1); g2=mp.sqrt(q2)*mp.sign(q3); g3=-g1-g2
    k=[g1*a2*a3/a1,g2*a1*a3/a2,g3*a1*a2/a3]
    return [mp.log(a1)/2,mp.log(a2)/2,mp.log(a3)/2],k
def ext(guess):
    def F(s1,s2):
        a=[1/s1,1/s2,mp.mpf(1)]; e1=sum(a); e2=a[0]*a[1]+a[0]*a[2]+a[1]*a[2]; e3=a[0]*a[1]*a[2]
        Sg=-mp.mpf(1)/9*(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2-mp.mpf(4)/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
        return [Sg, s1-s2/mp.sqrt(1-6*s2+s2**2)]
    r=mp.findroot(F,guess); return r[0],r[1]
for name,g in (("p1",(2.87736,6.65331)),("p2",(3.55091,6.34568))):
    s1,s2=ext(g); print("==",name,mp.nstr(s1,10),mp.nstr(s2,10))
    b,k=start(s1,s2,mp.mpf(1)); print(" n1/n2",mp.nstr((k[0]-k[2])/(k[1]-k[2]),10))
    for N in (10**3,10**4,10**5):
        lam=mp.mpf(N)*16*pi/abs(k[1]-k[2])   # flux scales as R^3
        sg=mp.sign(1)
        kk=[lam*x for x in k]; X0=[bb+mp.log(lam)/3 for bb in b]+[mp.mpf(0)]
        sc=lam
        Xp=vac(kk,X0); km=[kk[0]-16*pi,kk[1],kk[2]]
        Xm=vac(km,list(Xp))
        kp,mp2,Mp,Ep,EVp,rp=info(Xp,kk); kmn,mm2,Mm,Em,EVm,rm=info(Xm,km)
        def N_(E,EV,k0,sgn):
            D=mp.diag([-k0*(2+sgn*mp.sqrt(4+e/k0**2)) for e in E]); return EV*D*mp.inverse(EV)
        Np=N_(Ep,EVp,kp,+1); Nm=N_(Em,EVm,kmn,-1)
        dphi=Xm-Xp
        # solve 2G[Np(X0-Xp)-Nm(X0-Xm)]=sigma'(X0)
        X=Xp+dphi/2
        for it in range(8):
            G=Gm(X); sgr=grad(sig,X)
            x=mp.lu_solve(2*G*(Np-Nm), sgr-2*G*Nm*dphi); X=Xp+x
        G=Gm(X); dp=Np*(X-Xp); dm=Nm*(X-Xm)
        Tp=(dp.T*G*dp)[0]; Tm=(dm.T*G*dm)[0]
        Kp=mp.sqrt((Tp-V(X,kk))/12); Km=mp.sqrt((Tm-V(X,km))/12)
        eps_a=6*(Km-Kp)/sig(X)-1
        eps_b=((V(X,kk)-V(X,km))-(Tp-Tm))/(2*(Kp+Km)*sig(X))-1
        if N==10**3: print(" m2L2 singlets(+)",[mp.nstr(z,8) for z in mp2]," L/R",mp.nstr(1/kp*mp.e**(-mp.mpf(2)/3*(Xp[0]+Xp[1]+Xp[2]))/mp.e**Xp[2],8))
        # authors' 3x3: Schur complement
        if N==10**3:
            H=hess(lambda Y:V(Y,kk),Xp); H3=mp.matrix(3,3)
            for i in range(3):
                for j in range(3): H3[i,j]=H[i,j]-H[i,3]*H[3,j]/H[3,3]
            G3=Gm(Xp)[0:3,0:3]; print("   3x3 with xi integrated out:",[mp.nstr(z/kp**2/2,8) for z in mp.eig(mp.inverse(G3)*H3)[0]])
        print(" N",N,"rho+-1",mp.nstr(rp-1,6),"N(rho- -1)",mp.nstr(N*(rm-1),8),"N dk/k",mp.nstr(N*(kmn-kp)/kp,8),"N*eps_smeared: jump",mp.nstr(N*eps_a,8),"force",mp.nstr(N*eps_b,8),"N(5d crit/sig+ -1)",mp.nstr(N*(6*(kmn-kp)/sig(Xp)-1),6),"N ds1,ds2",mp.nstr(N*2*((Xm[2]-Xm[0])-(Xp[2]-Xp[0])),6),mp.nstr(N*2*((Xm[2]-Xm[1])-(Xp[2]-Xp[1])),6))
