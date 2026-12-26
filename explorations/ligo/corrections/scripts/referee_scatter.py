"""Referee check of the 2410.10973 bound. Independent of coupled.py and sgb_delay.py.
Method: two-channel renormalised Numerov in the tortoise coordinate (C, compiled to a temp file),
matched to WKB phase functions at x=40. Delays come from the full S-matrix: Q = -i S^dagger dS/domega.
Units r_g=1, J=l(l+1). Potentials typed from 2410.10973v4 App. A, with the missing log restored in V11,2 and V22,2.
Models: 0 GR, 1 eikonal mixing 3 A0 alpha J/x^5, 2 printed O(alpha) mixing, 3 adds printed O(alpha^2) diagonal terms.
Run: python3 referee_scatter.py   (needs numpy, gcc; about 20 s)
"""
import numpy as np, subprocess, tempfile, os
C_SOURCE = r'''
// two-channel renormalised (Johnson) Numerov in r*, rg=1. potential matrix supplied as rational/log functions
// usage: scat model l gamma alpha  h xmax dom  -> prints relative K etc
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef long double R;
static int model; static R J,al;
static R V0(R x){return (1-1/x)*(J/(x*x)+1/(x*x*x));}
static R VP(R x){R l=(J-2)*x+3;return (1-1/x)/(x*x*x*l*l)*((J-2)*(J-2)*J*x*x*x+3*(J-2)*(J-2)*x*x+9*(J-2)*x+9);}
static void mat(R x,R w,R m[4]){ // w=omega^2
 R A=1-1/x,l=(J-2)*x+3; m[0]=VP(x);m[3]=V0(x);m[1]=m[2]=0;
 if(model==0) return;
 if(model==1){m[1]=m[2]=3*al*J*A/(x*x*x*x*x);return;}      // eikonal symmetric
 if(model==4){m[0]=m[3];m[1]=m[2]=3*al*J*A/(x*x*x*x*x);return;} // degenerate
 R S=2*(J-2)*x*x*x*x+3*(J-2)*(J-2)*x*x+13*(J-2)*x+3*x*x*x+15;
 R Lg=log1pl(3/((J-2)*x)), x2=x*x,x3=x2*x,x4=x2*x2,x5=x4*x,x6=x3*x3,x7=x6*x,x8=x4*x4,x10=x5*x5,J2=J*J,J3=J2*J,J4=J2*J2,J5=J4*J;
 R p=J-2;
 R V12=A/(x5*l*l)*S;
 R V21=2*A*(x+2)/x3*w+A/(162*x7*l*l)*(-6*p*p*(8*J3-12*J2-21*J+53)*x5+162*p*p*(3*J2-7*J+1)*x4+9*(356*J3-1971*J2+3684*J-2332)*x3+54*(227*J2-1211*J+1532)*x2+729*(52*J-147)*x+46656)+2*(2*J-7)*A/(81*x2*l*l)*(-J2+J+2)*(-J2+J+2)*(2*p*x+3)*Lg;
 m[1]=al*V12*J; m[2]=al*V21/J;   // constant rescale of psi
 if(model==3){ // printed O(alpha^2) diagonal terms, missing log restored
  R c=2*J2-5*J-7,J6=J3*J3,J7=J6*J,x9=x8*x;
  R V22=-(1/(2160*x10*l*l))*(-20*(4*J2-13*J+10)*(4*J2-13*J+10)*x8+10*(32*J4-217*J3+345*J2+308*J-772)*x7-30*(16*J5-136*J4+415*J3-504*J2+222*J-138)*x6+(480*J5-5440*J4+19823*J3-18447*J2-29938*J+44870)*x5+2*(680*J4-14608*J3+94539*J2-218932*J+172712)*x4+3*(6870*J3-138430*J2+581797*J-671341)*x3+12*(18925*J2-175009*J+316771)*x2+18*(45385*J-173657)*x+952560)-A/(81*x5*l*l)*p*p*c*S*Lg;
  R V11=A/(60*x5*l*l)*(30*p*x5+40*(3*J2-10*J+8)*x4+15*(12*J2-3*J-34)*x3+6*(40*J2+4*J-3)*x2+6*(215*J-196)*x+1800)*w
  +1/(2160*x10*l*l*l*l)*(-20*p*p*p*(16*J3-72*J2+51*J+193)*x10+10*p*p*p*(32*J3-975*J2-813*J+6134)*x9-30*p*p*(16*J5-136*J4+93*J3+1008*J2+7119*J-17278)*x8+(480*J7-10240*J6+74337*J5-203091*J4+290038*J3-1361064*J2+4237632*J-3886720)*x7+(4240*J6-44544*J5+270042*J4-908485*J3+2320044*J2-5038140*J+4868200)*x6+3*(290*J5-32826*J4+540715*J3-2403814*J2+4455660*J-3213578)*x5-3*(1700*J4+422486*J3-3503670*J2+8790359*J-7083286)*x4+9*(39430*J3-738504*J2+2893344*J-3122597)*x3+54*(28330*J2-225865*J+370936)*x2+162*(13180*J-43223)*x+874800)
  +A/(81*x5*l*l)*p*p*c*S*Lg;
  m[0]+=al*al*V11; m[3]+=al*al*V22; }
}
static R rs(R x){return x+logl(x-1);}
static R inv(R s,R x){ for(int i=0;i<50;i++){R d=(rs(x)-s)*(1-1/x); if(x-d<=1)d=(x-1)*0.5L; x-=d; if(fabsl(d)<1e-17L*x)break;} return x;}
// WKB (Milne) phase derivative Q to 2nd order for channel c
static R V(int c,R x){return c?V0(x):VP(x);}
static R Qf(int c,R x,R w){ // Q^2 = k^2 - (1/2)k2''/... use Q = k(1+eps), eps from Schwarzian of k^2
 R d=1e-3L*x; R f0=w-V(c,x); R s=rs(x); (void)s;
 R A=1-1/x; R fp=-(V(c,x+d)-V(c,x-d))/(2*d), fpp=-(V(c,x+d)-2*V(c,x)+V(c,x-d))/(d*d);
 R q1=A*fp,q2=A*(A*fpp+fp/(x*x)); // d/dr*
 // Q^2 = f + sqrt(Q) (1/sqrt Q)''  -> f + 5/16 (f'/f)^2 - 1/4 f''/f
 return sqrtl(f0+5.0L/16*q1*q1/(f0*f0)-q2/(4*f0));}
static R theta(int c,R x,R w){ // omega r* - int_x^inf (Q-omega) dr*, u=1/x gauss
 static const R gx[8]={0.0950125098376374401853L,0.2816035507792589132305L,0.4580167776572273863424L,0.6178762444026437484467L,0.7554044083550030338951L,0.8656312023878317438805L,0.9445750230732325760779L,0.9894009349916499325962L};
 static const R gw[8]={0.1894506104550684962854L,0.1826034150449235888668L,0.1691565193950025381893L,0.1495959888165767320815L,0.1246289712555338720525L,0.0951585116824927848099L,0.0622535239386478928628L,0.0271524594117540948518L};
 R om=sqrtl(w),U=1/x,sum=0; int n=8;
 for(int k=0;k<n;k++){R a=U*k/n,b=U*(k+1)/n; for(int i=0;i<16;i++){R t=(i<8?gx[i]:-gx[i-8]),W=gw[i%8];R u=(a+b)/2+(b-a)/2*t;R X=1/u;
   sum+=W*(b-a)/2*(Qf(c,X,w)-om)/(1-u)*X*X;}}
 return om*rs(x)-sum;}
static void minv(R a[4],R b[4]){R d=a[0]*a[3]-a[1]*a[2];b[0]=a[3]/d;b[1]=-a[1]/d;b[2]=-a[2]/d;b[3]=a[0]/d;}
static void mmul(R a[4],R b[4],R c[4]){c[0]=a[0]*b[0]+a[1]*b[2];c[1]=a[0]*b[1]+a[1]*b[3];c[2]=a[2]*b[0]+a[3]*b[2];c[3]=a[2]*b[1]+a[3]*b[3];}
int main(int n,char**v){
 model=atoi(v[1]);int l=atoi(v[2]);R gam=strtold(v[3],0);al=strtold(v[4],0);R hh=strtold(v[5],0),xmax=strtold(v[6],0);R fac=strtold(v[7],0);
 J=(R)l*(l+1);R vm=0;for(R x=1.2;x<2;x+=1e-6L){R q=V0(x);if(q>vm)vm=q;}
 R w=gam*vm*fac*fac,om=sqrtl(w); R h=hh/om;
 R x0=1.15L; R s=rs(x0); long N=(long)((rs(xmax)-s)/h);
 R x=x0,Rm[4]={1e30,0,0,1e30},m[4],T[4],U[4],W[4],I[4],xp=0,Tp[4]={0};
 for(long i=0;i<=N;i++){ x=inv(s+i*h,x); mat(x,w,m); // y''=(m-w)y ; T=-h^2/12 * (m-w)*(-1)...
  for(int k=0;k<4;k++)T[k]=h*h/12*(m[k]-((k==0||k==3)?w:0));
  R B[4]={1-T[0],-T[1],-T[2],1-T[3]};minv(B,I); // U=(2+10T)(1-T)^-1
  R C[4]={2+10*T[0],10*T[1],10*T[2],2+10*T[3]};mmul(C,I,U);
  if(i==N){ // Rm = F_N F_{N-1}^{-1}
    // F=(1-T)psi ; match: F_N = Rm F_{N-1}
    R BN[4]={B[0],B[1],B[2],B[3]},BP[4]={1-Tp[0],-Tp[1],-Tp[2],1-Tp[3]};
    R SN[4]={0},CN[4]={0},SP[4]={0},CP[4]={0},th[2];
    for(int c=0;c<2;c++){R t1=theta(c,x,w),q1=Qf(c,x,w),t0=theta(c,xp,w),q0=Qf(c,xp,w);th[c]=t1;
      SN[3*c]=sinl(t1)/sqrtl(q1);CN[3*c]=cosl(t1)/sqrtl(q1);SP[3*c]=sinl(t0)/sqrtl(q0);CP[3*c]=cosl(t0)/sqrtl(q0);}
    R a[4],b[4],c1[4],d[4],e[4],f[4];
    mmul(BN,SN,a);mmul(BP,SP,b);mmul(Rm,b,c1); mmul(BN,CN,d);mmul(BP,CP,e);mmul(Rm,e,f);
    R L[4],Rr[4],Li[4],K[4];for(int k=0;k<4;k++){L[k]=d[k]-f[k];Rr[k]=c1[k]-a[k];}
    minv(L,Li);mmul(Li,Rr,K);
    printf("%.15Lg %.15Lg %.15Lg %.15Lg %.15Lg %.15Lg\n",om,K[0],K[1],K[2],K[3],x);return 0;}
  R Ri[4];if(i==0){Ri[0]=Ri[3]=1e-30;Ri[1]=Ri[2]=0;}else minv(Rm,Ri);
  for(int k=0;k<4;k++){Rm[k]=U[k]-Ri[k];Tp[k]=T[k];} xp=x;
 }}
'''
_d=tempfile.mkdtemp(); _s=os.path.join(_d,'scat.c'); EXE=os.path.join(_d,'scat')
open(_s,'w').write(C_SOURCE); subprocess.run(['gcc','-O2','-o',EXE,_s,'-lm'],check=True)

def S(model,l,gam,al,fac,h=0.02,xm=40.):
    """fac multiplies omega; returns omega and the total S-matrix (channels: even graviton, scalar)."""
    o=[float(q) for q in subprocess.run([EXE,str(model),str(l),str(gam),repr(float(al)),str(h),str(xm),repr(float(fac))],capture_output=True,text=True,check=True).stdout.split()]
    K=np.array(o[1:5]).reshape(2,2); I=np.eye(2)
    return o[0],(I+1j*K)@np.linalg.inv(I-1j*K)
def der(model,l,gam,al,d,**k):
    g=lambda f:S(model,l,gam,al,f,**k)
    w0,S0=g(1.); return w0,S0,(8*(g(1+d)[1]-g(1-d)[1])-(g(1+2*d)[1]-g(1-2*d)[1]))/(12*d*w0)
def delays(model,l,gam,al,d=1e-4,**k):
    """omega*delay: (eigenchannel minus GR scalar, minus mean GR, smallest eigenvalue of Q-Q_GR, pure scalar in)."""
    w,S0,dS=der(model,l,gam,al,d,**k); _,G0,dG=der(0,l,gam,0.,d,**k)
    Q=-1j*S0.conj().T@dS; QG=-1j*G0.conj().T@dG; gr=np.diag(QG).real; e=np.linalg.eigvals(Q).real.min()
    return w*(e-gr[1]), w*(e-gr.mean()), w*np.linalg.eigvals(Q-QG).real.min(), w*(Q[1,1].real-gr[1])
def validity(l,gam):   # alpha = 1/(GM omega)^2
    x=np.linspace(1.4,1.6,20001); return 4/(gam*((1-1/x)*(l*(l+1)/x**2+1/x**3)).max())
if __name__=='__main__':
    print('l gamma alpha model | eigen-GRscalar  eigen-GRmean  min(Q-Q_GR)  pure-scalar')
    def p(l,g,a,m=2,**k): print(l,g,'%.4g'%a,m,'|',*('%9.4f'%q for q in delays(m,l,g,a,**k)))
    for aJ in (.1,1,3,10,30): p(100,.9,aJ/10100)
    p(100,.9,30/10100,1); p(100,.9,30/10100,3); p(100,.9,30/10100,2,h=.01,xm=80.)
    for l in (199,200,212,213): p(l,.9,validity(l,.9))
    p(212,.9,validity(212,.9),3); p(1628,.9,validity(1628,.9))
    p(449,.95,validity(449,.95),d=5e-5); p(2365,.99,validity(2365,.99),d=1e-5,h=.03)
