"""Q-REFEREE script 1. Exchange kernel F(n), n=w/k, of Einstein-aether and khronometric gravity, from the quadratic action.
Units 16 pi G=1 (bare G), L_eff = F/(4k^2). Compare the power with the published formulas, then scan parameters.
Conventions: -+++, L=R - c1 (D_a u_b)^2 - c2 (D.u)^2 - c3 D_a u_b D^b u^a + c4 a^2, c14=c1+c4 (gr-qc/0602004 prints c1-c4, but its own alpha1 needs c1+c4)."""
import numpy as np, sympy as sp
c1,c2,c3,c14,n,r,t,g,s=sp.symbols('c1 c2 c3 c14 n rho tau g sigma',real=True)
cp,cm=c1+c3,c1-c3; k=1; w=n   # k=1. Real quadratic form: X(t)*Y(t) for in-phase fields; time derivs -> w, all paired consistently
def solve(L,fs):               # extremise the quadratic form
    S=sp.solve([sp.diff(L,f) for f in fs],fs,dict=True)[0]; return sp.together(4*L.subs(S))
# tensor: h_ij=gam. GR (gam_t^2-(d gam)^2)/4 ; aether M_ij=gam_t/2 -> -(c1+c3) gam_t^2/4 ; source gam*sigma/2
G=sp.symbols('G'); F2=solve((n**2*(1-cp)-1)*G**2/4+G*s/2,[G])/s**2
# vector, gauge h_ij=0: h_0i=b, u_i=v (index down, u_i - includes h_0i). u_t=-1. D_i u_j = d_i v_j - Gam^0_ij u_0 ...
# Gam_{0,ij}=(d_i b_j+d_j b_i)/2, D_i u_j = d_i v_j + Gam^0_{ij} = d_i v_j - (d_i b_j+d_j b_i)/2 ; D_0 u_j = v_t + Gam^0_{0j}=v_t (h00=0)
b,v=sp.symbols('b v')
# M_ij = i k_i (v-b/2)_j - (i k_j b_i)/2 : |M|^2=(v-b/2)^2+b^2/4 ; M_ij M_ji* = -b(v-b/2)
Lv=b**2/2-c1*((v-b/2)**2+b**2/4)-c3*(-b*(v-b/2))+c14*n**2*v**2+b*g   # h_0i T^0i with T^0i = +g_i
F1=solve(Lv,[b,v])/g**2
# scalar, gauge h_0i=0,h_ij=-2 psi d_ij,h00=-2phi, u_i=d_i chi, chi=i-phase: use x with chi_t = x (x=w chi), so D_iu_j = d_id_j chi - psi_t d_ij
# Gam^0_ij = h_ij,t/2=-psi_t d_ij, u_0=-(1+..): D_iu_j = d_i u_j - Gam^0_ij u_0 = d_i d_j chi + (-psi_t) d_ij ; a_j=chi_t,j + phi,j
ph,ps,x=sp.symbols('phi psi x')
# take psi=cos wt: psi_t=-w psi sin ; chi = x sin/w -> chi_t = x cos ; kk chi -> -(x/w) sin. M_ij= sin*( -k_ik_j x/w + w psi d_ij)
Mij2=(-x/w+w*ps)**2+2*(w*ps)**2; trM=-x/w+3*w*ps
Ls=-6*w**2*ps**2+2*ps**2-4*ph*ps-(c1+c3)*Mij2-c2*trM**2+c14*(x+ph)**2-ph*r-ps*(n**2*r+t)
Fs=sp.expand(sp.simplify(solve(Ls,[ph,ps,x])))
F00=sp.factor(sp.simplify(Fs.coeff(r,2))); F0t=sp.factor(sp.simplify(Fs.coeff(r,1).coeff(t,1)/2)); Ftt=sp.factor(sp.simplify(Fs.coeff(t,2)))
F1=sp.factor(F1); F2=sp.factor(F2)
if __name__=='__main__':
    print('F2',F2,'\nF1',F1); 
    z0=dict.fromkeys([c2,c3],0)
    print('GR limit',[sp.simplify(sp.limit(q.subs({c14:c1,c2:c1/3,c3:0}),c1,0)) for q in (F00,F0t,Ftt,F1,F2)])
NU=n**2
lam=sp.lambdify((c1,c2,c3,c14,n),[F00,F0t,Ftt,F1,F2],'numpy')
def speeds(C1,C2,C3,C14):
    P=C1+C3;M=C1-C3;C123=C1+C2+C3
    return 1/(1-P),(2*C1-P*M)/(2*(1-P)*C14),(2-C14)*C123/((2+3*C2+P)*(1-P)*C14)
def mine(C1,C2,C3,C14):
    """tensor, vector, scalar residue data in units of G_N; returns dict"""
    q=1-C14/2; T,V,S=speeds(C1,C2,C3,C14); out={}
    def res(i,x2):   # residue of F_i at n^2=x2 in F ~ R/(x2-n^2)
        h=1e-5*x2; f=lambda y:(lam(C1,C2,C3,C14,np.sqrt(y))[i])*(x2-y)
        return q*(f(x2+h)+f(x2-h))/2
    z=res(4,T); W=res(3,V); R=np.array([[res(0,S),res(1,S)],[res(1,S),res(2,S)]])
    e,U=np.linalg.eigh(R); 
    # rank one: r=(r_rho,r_tau)
    i=np.argmax(abs(e)); sg=np.sign(e[i]); rr=U[:,i]*np.sqrt(abs(e[i])); p=rr[0]/S-rr[1]; mono=p/3+rr[1]
    Q=z*T**-1.5+.5*W*V**-2.5+sg*S**-1.5*p*p/3 ; Mn=sg*S**-1.5*2.5*mono**2   # P/P_GR = Q + xi*Mn
    F10=q*lam(C1,C2,C3,C14,1e-6)[3]
    return dict(Q=Q,Mn=Mn,z=z,W=W,sg=sg,T=T,V=V,S=S,F10=F10,F00=q*lam(C1,C2,C3,C14,1e-6)[0],ten=z*T**-1.5)
def ppn(C1,C2,C3,C14):
    C4=C14-C1;P=C1+C3;M=C1-C3;C123=C1+C2+C3
    a1=-8*(C1*C4+C3**2)/(2*C1-P*M); return a1,a1/2-(C1+2*C3-C4)*(2*C1+3*C2+C3+C4)/((2-C14)*C123)
def published(C1,C2,C3,C14):
    P=C1+C3;M=C1-C3;a1,a2=ppn(C1,C2,C3,C14);s2,s1,s0=np.sqrt(speeds(C1,C2,C3,C14))
    Z=(a1-2*a2)*(1-P)/(3*(2*P-C14))  # 1311.7144; Foster has an extra 2, called a typo in 1105.5149
    A=(1-C14/2)*(1/s2+2*C14*P**2/(2*C1-P*M)**2/s1+3*(Z-1)**2*C14/(2*(2-C14))/s0); return A,Z**2*C14/8/s0*5
if __name__=='__main__':
    rng=np.random.default_rng(1); worst=0; N=0
    while N<300:
        a=rng.uniform(-.8,.8,4)
        if min(speeds(*a))<=.02: continue
        m=mine(*a);A,B5=published(*a); worst=max(worst,abs(m['Q']-A)/(abs(A)+1),abs(m['Mn']-B5)/(abs(B5)+1)); N+=1
        F10=-2*(1+ppn(*a)[0]/8)
        worst=max(worst,abs(m['F10']-F10)/(1+abs(F10)))
        # locality sum rule F1(0)=-2z+W/V
        worst=max(worst,abs(m['F10']+2*m['z']-m['W']/m['V'])/(1+abs(F10)))
    print('300 random theories: worst relative mismatch (A, 5B, F1(0)=-2(1+alpha1/8), sum rule):',worst)
    # scan alpha1=alpha2=0
    u=np.r_[-np.logspace(1,-4,250),np.logspace(-4,1,250)]; CP,CM=np.meshgrid(u,u); C1=(CP+CM)/2;C3=(CP-CM)/2
    C4=-C3**2/C1; C2=-(2*C1**2+C1*C3-C3**2)/(3*C1); C14=C1+C4
    with np.errstate(all='ignore'):
        T,V,S=speeds(C1,C2,C3,C14); A,B5=published(C1,C2,C3,C14)
        ok=(T>0)&(V>0)&(S>0)&(C14>0)&(C14<2)&(1-CP>0)&((2*C1-CP*CM)/(1-CP)>0)
        sub=ok&(T<=1)&(V<=1)&(S<=1); subT=ok&(T<=1); low=ok&(A<1)
    print('aether a1=a2=0: positive-energy points',ok.sum(),' all speeds<=c:',sub.sum(),' tensor<=c:',subT.sum(),' P<P_GR:',low.sum())
    print(' of the P<P_GR points, with tensor speed<=c:',(low&(T<=1)).sum(),'; min P there',A[ok].min(),'; max monopole coeff',abs(B5[ok]).max())
    if subT.any(): print(' min P with tensor<=c',A[subT].min())
    # general scan: floor P_circ >= 1+alpha1/8 whenever tensor speed <= c
    c=rng.uniform(-1,1,(4,4000000))*10**rng.uniform(-3,.3,(4,4000000))
    with np.errstate(all='ignore'):
        T,V,S=speeds(*c);P_=c[0]+c[2];M_=c[0]-c[2]; A,B5=published(*c); a1,_=ppn(*c)
        ok=(T>0)&(V>0)&(S>0)&(c[3]>0)&(c[3]<2)&((2*c[0]-P_*M_)/(1-P_)>0); sT=ok&(T<=1)
        print('free alphas: positive',ok.sum(),' tensor<=c',sT.sum(),' of these with V or S>c',(sT&((V>1)|(S>1))).sum(),' min of A-(1+a1/8):',(A-1-a1/8)[sT].min(),
              ' violations when tensor>c:',((A<1+a1/8)&ok&(T>1)).sum(),'; all speeds<=c:',(sT&(V<=1)&(S<=1)).sum())
        q=sT&(a1>=0); print(' tensor<=c and alpha1>=0:',q.sum(),'min A',A[q].min() if q.any() else None,' tensor<=c, a1<0: min A',A[sT&(a1<0)].min())
    # khronometric: alpha,beta,lam ; no vector mode. alpha1=-4(alpha-2beta)/(1-beta)?? -> take from F1 with cm->infinity
    be,al,la=[rng.uniform(-1,1,2000000)*k for k in (1,2,2)]
    f10=-2*(1-al/2)/(1-be)
    with np.errstate(all='ignore'):
        T=1/(1-be); S=(2-al)*(la+be)/((2+3*la+be)*(1-be)*al); a1=8*(-f10/2-1)
        a2=(al-2*be)*(-be**2+be*(al-3)+al+la*(-1-3*be+2*al))/((be-1)*(la+be)*(al-2))  # 1311.7144; Z=(a1-2*a2)*(1-be)/(3*(2*be-al))
        ok=(T>0)&(S>0)&(al>0)&(al<2)
        A=(1-al/2)*(1/np.sqrt(T)+3*al*(Z-1)**2/(2*(2-al))/np.sqrt(S)); sT=ok&(T<=1)
        print('khronometric free alphas: tensor<=c',sT.sum(),'min A-(1+a1/8)',(A-1-a1/8)[sT].min())
    b=np.linspace(1e-4,.9999,4000)[:,None]; l=np.r_[-np.logspace(3,-4,300),np.logspace(-4,3,300)][None,:]; a=2*b
    with np.errstate(all='ignore'):
        T=1/(1-b);S=(2-a)*(l+b)/((2+3*l+b)*(1-b)*a); ok=(S>0)&(a<2); A=(1-a/2)*(np.sqrt(1-b)+3*a/(2*(2-a))/np.sqrt(S)); fast=S<=1
    print('khronometric alpha=2beta (alpha1=alpha2=0): stable needs beta>0, tensor speed^2=1/(1-beta)>1 always; min A',np.nanmin(A[ok*np.ones_like(A,bool)]),' points A<1:',(ok&(A<1)).sum(),' of these scalar<=c:',(ok&(A<1)&fast).sum(),'of',ok.sum())
