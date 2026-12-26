// Forward validated integration from near the centre to the surface; Taylor models NV params, degree DEG.
// modes:  star s uLo uHi z0 J0           -> C,z,X at surface and d/du (linear regular star; u=y/z at z=z0)
//         W    s zlo zhi ulo uhi qlo qhi Xlo Xhi J0 klo khi n -> sign checks on W, W cut in n^2 pieces in (z,u)
#include "ia.h"
#include "third.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
static bool BADF=false; static inline double mg(I a){return max(fabs(a.n),fabs(a.h));}
static inline bool bad(I a){return !(isfinite(a.n)&&isfinite(a.h));}
static I hull(I a,I b){I r;r.n=max(a.n,b.n);r.h=max(a.h,b.h);return r;}
static I vinv(I a){ if(!(a.lo()>0||a.h<0)){BADF=true;} return inv(a);}
const int NV=8,DEG=2,NC=45; int EX[NC][NV],ID[NC][NC],SZ[NC];
static void tables(){int q=1; SZ[0]=0; for(int a=0;a<NV;a++){EX[q][a]=1;SZ[q]=1;q++;} for(int a=0;a<NV;a++)for(int b=a;b<NV;b++){EX[q][a]++;EX[q][b]++;SZ[q]=2;q++;} if(q!=NC)abort();
 for(int i=0;i<NC;i++)for(int j=0;j<NC;j++){ID[i][j]=-1;for(int l=0;l<NC;l++){bool e=true;for(int v=0;v<NV;v++)if(EX[l][v]!=EX[i][v]+EX[j][v])e=false;if(e)ID[i][j]=l;}}}
struct T{I c[NC];T(double x=0){c[0]=I(x);}T(I x){c[0]=x;}};
static T operator+(const T&a,const T&b){T r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]+b.c[i];return r;}
static T operator-(const T&a,const T&b){T r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]-b.c[i];return r;}
static T operator*(const T&a,const T&b){T r;double e=0;double mb[NC];for(int j=0;j<NC;j++)mb[j]=mg(b.c[j]);
 for(int i=0;i<NC;i++){double ma=mg(a.c[i]);if(ma==0)continue;for(int j=0;j<NC;j++){int q=ID[i][j];if(q>=0)r.c[q]=r.c[q]+a.c[i]*b.c[j];else e+=ma*mb[j];}} r.c[0]=r.c[0]+I(-e,e,0);return r;}
static I rng(const T&a){I s=a.c[0];for(int i=1;i<NC;i++){bool ev=true;for(int v=0;v<NV;v++)if(EX[i][v]%2)ev=false;s=s+a.c[i]*(ev?I(0,1,0):I(-1,1,0));}return s;}
static I rng(I a){return a;}
static T vinv(const T&a){double c=.5*(a.c[0].h-a.c[0].n);if(!(c!=0)||!isfinite(c)){BADF=true;return T(1.0);}I ic=I(1.0)/I(c);T r=a*T(ic);r.c[0]=r.c[0]-I(1.0);double m=mg(rng(r));if(!(m<.9)){BADF=true;return T(1.0);}
 T s(1.0);for(int i=0;i<DEG+3;i++)s=T(1.0)-r*s;double e=1;for(int i=0;i<DEG+4;i++)e*=m;e=e/(-(m-1));s.c[0]=s.c[0]+I(-e,e,0);return s*T(ic);}
const int N=12; template<class S>struct Ser{S c[N+1];};
template<class S>static S conv(const Ser<S>&a,const Ser<S>&b,int n){S r=a.c[0]*b.c[n];for(int i=1;i<=n;i++)r=r+a.c[i]*b.c[n-i];return r;}
I K; int NCOL=0; const int MC=3;
// forward Taylor coefficients of u=[v,y,z,X, columns...] up to order n
template<class S>static void tay(const S*u0,int n,Ser<S>*u){ static thread_local Ser<S> E,A,B,g,w,wg,wE,gX,gam,EE,wEE,BEE,Fx,dg[MC],dw[MC],dE[MC]; S one(1.0),two(2.0),four(4.0),k(K); int D=4+4*NCOL;
 for(int i=0;i<D;i++)u[i].c[0]=u0[i];
 for(int m=0;m<n;m++){
  if(m==0)E.c[0]=vinv(one-two*u0[0]);else{S r=u[0].c[1]*E.c[m-1];for(int j=2;j<=m;j++)r=r+u[0].c[j]*E.c[m-j];E.c[m]=two*E.c[0]*r;}
  A.c[m]=u[0].c[m]+u[1].c[m];B.c[m]=four*u[0].c[m]+two*u[1].c[m];w.c[m]=u[1].c[m]+u[2].c[m];
  g.c[m]=conv(A,E,m);wg.c[m]=conv(w,g,m);wE.c[m]=conv(w,E,m);gX.c[m]=g.c[m]-u[3].c[m];EE.c[m]=conv(E,E,m);gam.c[m]=E.c[m]+two*conv(g,E,m);wEE.c[m]=conv(w,EE,m);BEE.c[m]=conv(B,EE,m);
  S th=(m==0?S(3.0):S(0.0)); Fx.c[m]=th-g.c[m]-wE.c[m]+k*gX.c[m];
  S r(I(1.0)/I((double)(m+1)));
  u[0].c[m+1]=r*(u[2].c[m]-u[0].c[m]);u[1].c[m+1]=r*(two*u[1].c[m]-wg.c[m]);u[2].c[m+1]=r*(two*u[2].c[m]-k*wg.c[m]);
  u[3].c[m+1]=r*(conv(u[3],Fx,m)-conv(g,g,m)-conv(B,E,m));
  for(int c=0;c<NCOL;c++){Ser<S>*d=u+4+4*c; dg[c].c[m]=conv(gam,d[0],m)+conv(E,d[1],m);dw[c].c[m]=d[1].c[m]+d[2].c[m];
   S dwg=conv(dw[c],g,m)+conv(w,dg[c],m),dwE=conv(dw[c],E,m)+two*conv(wEE,d[0],m); dE[c].c[m]=(k-one)*dg[c].c[m]-dwE-k*d[3].c[m]; // d(Fx)
   S dB=four*conv(E,d[0],m)+two*conv(E,d[1],m)+two*conv(BEE,d[0],m);
   d[0].c[m+1]=r*(d[2].c[m]-d[0].c[m]);d[1].c[m+1]=r*(two*d[1].c[m]-dwg);d[2].c[m+1]=r*(two*d[2].c[m]-k*dwg);
   d[3].c[m+1]=r*(conv(d[3],Fx,m)+conv(u[3],dE[c],m)-two*conv(g,dg[c],m)-dB);}
 }}
// move the remainder of component i into variable w (other components first drop their w-dependence into remainders)
static void refresh(T*u,int D,int i,int w){ I e[NV]; for(int j=0;j<D;j++){I r=u[j].c[0];double q=0;for(int l=1;l<NC;l++)if(EX[l][w]){bool ev=true;for(int v=0;v<NV;v++)if(EX[l][v]%2)ev=false;(void)ev;q+=mg(u[j].c[l]);u[j].c[l]=I(0.0);}
  if(j!=i){u[j].c[0]=r+I(-q,q,0);} else {double m=.5*(r.h-r.n);I d=r-I(m);u[j].c[0]=I(m);u[j].c[1+w]=I(mg(d)+q);}}}
struct Out{T dCt[3],dMt[3];I C,z,X,J,M,dC[MC],dX[MC],dJ[MC],dM[MC];T Ct,Xt;double tm;bool ok;int why;I minXpath;};
static Out run(T*u,double J0){Out o;o.ok=false;o.why=0;int D=4+4*NCOL;double t=0;Ser<T>us[16];Ser<I>ub[16];o.minXpath=I(1e9);
 for(int st=0;st<3000;st++){BADF=false;I r[16];for(int i=0;i<D;i++){r[i]=rng(u[i]);if(bad(r[i])){o.why=1;return o;}} o.minXpath=hull(o.minXpath,r[3]);
  if(r[0].h>.49){o.why=2;return o;}
  tay(u,N-1,us);if(BADF){o.why=3;return o;}
  double h=0.05; if(st>5) h=min(h,.25/(1+.6*mg(r[3])*K.h)); 
  double y0=.5*(u[1].c[0].h-u[1].c[0].n),yp=.5*(us[1].c[1].c[0].h-us[1].c[1].c[0].n); bool last=false;
  if(yp<0){ // solve truncated series for y=0
   double x=-y0/yp;bool conv_=true;for(int it=0;it<50;it++){double f=0,df=0;for(int j=N-1;j>=0;j--){double cj=.5*(us[1].c[j].c[0].h-us[1].c[j].c[0].n);df=df*x+f;f=f*x+cj;}double nx=x-f/df;if(!(fabs(nx)<1)){conv_=false;break;}if(fabs(nx-x)<1e-15*fabs(x)+1e-18){x=nx;break;}x=nx;} if(conv_&&x<h){h=max(x,0.0);last=true;} }
  if(!last)h=ldexp(floor(ldexp(h,20)),-20); I B[16];bool got=false;
  if(last&&h<1e-15){got=true;for(int i=0;i<D;i++)B[i]=r[i];h=0;}
  for(int tr=0;tr<10&&!got;tr++){I H(0,h,0),x[16];tay(r,1,ub);for(int i=0;i<D;i++){x[i]=hull(r[i],r[i]+H*ub[i].c[1]);double w=.05*(x[i].h+x[i].n)+1e-14*mg(x[i])+1e-30;x[i]=x[i]+I(-w,w,0);}
   for(int it=0;it<14;it++){if(x[0].h>=.4999)break;BADF=false;tay(x,1,ub);if(BADF)break;bool in=true;I y[16];for(int i=0;i<D;i++){y[i]=r[i]+H*ub[i].c[1];if(bad(y[i])){in=false;break;}if(!(y[i].h<=x[i].h&&y[i].n<=x[i].n))in=false;}
    if(in){for(int i=0;i<D;i++)B[i]=y[i];got=true;break;} bool bd=false;for(int i=0;i<D;i++){if(bad(y[i])){bd=true;break;}x[i]=hull(r[i],y[i]);double w=.3*(x[i].h+x[i].n)+1e-14*mg(x[i])+1e-30;x[i]=x[i]+I(-w,w,0);}if(bd)break;}
   if(!got){h*=.5;last=false;}}
  if(!got){o.why=4;return o;}
  if(h>0){BADF=false;tay(B,N,ub);if(BADF){o.why=5;return o;}
   I hI(h),hn(1.0);for(int j=0;j<N;j++)hn=hn*hI;
   for(int i=0;i<D;i++){T s=us[i].c[N-1];for(int j=N-2;j>=0;j--)s=s*T(hI)+us[i].c[j];s.c[0]=s.c[0]+ub[i].c[N]*hn;u[i]=s;} for(int i=3;i<4;i++)o.minXpath=hull(o.minXpath,B[i]);}
  refresh(u,D,3,7);for(int c=0;c<NCOL;c++)refresh(u,D,7+4*c,4+c); t+=h; if(last)break; if(st==2999){o.why=6;return o;}
 }
 // y-stage: independent variable y from y1 (small, any sign) to 0. du/dy=F/F_y ; projected columns
 BADF=false; tay(u,1,us); T iy=vinv(us[1].c[1]); if(BADF){o.why=7;return o;} int D2=4+4*NCOL; vector<T>w(D2); for(int i=0;i<4;i++)w[i]=u[i]; for(int c=0;c<NCOL;c++){T a=u[4+4*c+1]*iy;for(int i=0;i<4;i++)w[4+4*c+i]= i==1? T(0.0): u[4+4*c+i]-a*us[i].c[1];}
 I y1=rng(u[1]); I Y=hull(y1,I(0.0)); I r[16],x[16],G[16]; for(int i=0;i<D2;i++)r[i]=rng(w[i]); for(int i=0;i<D2;i++){double q=1e-3*mg(r[i])+1e-20;x[i]=r[i]+I(-q,q,0);} x[1]=Y; bool got=false;
 auto rhs=[&](I*x){ Ser<I> s[16]; tay(x,1,s); I q=vinv(s[1].c[1]); for(int i=0;i<4;i++)G[i]= s[i].c[1]*q; for(int c=0;c<NCOL;c++)for(int i=0;i<4;i++)G[4+4*c+i]=(s[4+4*c+i].c[1]-G[i]*s[4+4*c+1].c[1])*q; };
 for(int it=0;it<20&&!got;it++){BADF=false;rhs(x);if(BADF){o.why=8;return o;}bool in=true;I y[16];I mY=I(0.0)-y1;mY=hull(mY,I(0.0));for(int i=0;i<D2;i++){if(i==1||(i>=4&&i%4==1)){y[i]=(i==1?Y:I(0.0));continue;}y[i]=r[i]+mY*G[i];if(!(y[i].h<=x[i].h&&y[i].n<=x[i].n))in=false;}
  if(in)got=true;else for(int i=0;i<D2;i++){if(i==1)continue;double q=.5*(x[i].h+x[i].n)+1e-20;x[i]=hull(x[i],y[i])+I(-q,q,0);}}
 if(!got){o.why=9;return o;} rhs(x); if(BADF){o.why=11;return o;}
 T C=w[0]-u[1]*T(G[0]),Zt=w[2]-u[1]*T(G[2]),X=w[3]-u[1]*T(G[3]); o.Ct=C;o.Xt=X;o.C=rng(C);o.z=rng(Zt);o.X=rng(X);
 I E=vinv(I(1.0)-I(2.0)*o.C),g=o.C*E,gam=(I(1.0)+I(2.0)*g)*E,q=vinv(g-o.X); o.J=o.X*o.z*q; I den=vinv(o.J+I(J0)); o.M=o.J*den;
 for(int c=0;c<NCOL;c++){I d[4];for(int i=0;i<4;i++)d[i]=r[4+4*c+i]-y1*G[4+4*c+i]; o.dC[c]=d[0];o.dX[c]=d[3];o.dJ[c]=(d[3]*o.z+o.X*d[2])*q-o.J*(gam*d[0]-d[3])*q;o.dM[c]=I(J0)*o.dJ[c]*den*den;}
 {T Et=vinv(T(1.0)-T(2.0)*C),gt=C*Et,gm=(T(1.0)+T(2.0)*gt)*Et,qt=vinv(gt-X),Jt=X*Zt*qt,dn=vinv(Jt+T(J0)); for(int c=0;c<NCOL;c++){T d[4];for(int i=0;i<4;i++)d[i]=w[4+4*c+i]-u[1]*T(G[4+4*c+i]); o.dCt[c]=d[0];T dJ=(d[3]*Zt+X*d[2])*qt-Jt*(gm*d[0]-d[3])*qt;o.dMt[c]=T(J0)*dJ*dn*dn;}}
 o.minXpath=hull(o.minXpath,o.X); o.tm=t;o.ok=!BADF;o.why=BADF?10:0;return o;}
static T var(int w,I r){T x;double m=.5*(r.h-r.n);I d=r-I(m);double q=mg(d);x.c[0]=I(m);for(int i=1;i<NC;i++)if(SZ[i]==1&&EX[i][w]==1)x.c[i]=I(q);return x;}
static void pr(const char*n,I a){printf("%s [%.15g, %.15g] ",n,a.lo(),a.h);}
int main(int c,char**v){
 if(c<3)return 2;
 fesetround(FE_UPWARD);tables();double sc=!strcmp(v[1],"W3")?1.0/3.0:atof(v[2]);K=I(sc>.9?1.0:3.0);I s3=I(3.0)/K;double b0=-.02,b1=sc>.9?.12:.20,q0=sc>.9?.4:0,q1=sc>.9?2.0:.8,ch=sc>.9?2.3:.62;
 I cc=K*(I(1.0)+I(1.0)/K)*(I(1.0)/I(3.0)+I(1.0)/K);
 if(!strcmp(v[1],"low")){ // low s u : rigorous compactness of the (strictly stable) linear star with cap s and y/z=u at z=1e-9
   I sI=I(sc)*I(-(4e-16-1),1+4e-16,0);K=I(1.0)/sI;s3=I(3.0)*sI;cc=K*(I(1.0)+sI)*(I(1.0)/I(3.0)+sI);NCOL=0;I z(1e-9);T u[16];u[0]=T(z/I(3.0))*(T(1.0)+var(2,I(0,1,0)*cc*z));u[1]=T(I(atof(v[3]))*z);u[2]=T(z);u[3]=T(s3)-var(3,I(0,1,0)*I(20.0)*z);
   Out o=run(u,1.0);bool g=(o.ok||o.why==10)&&o.X.lo()>0; // X can only cross 0 downward, so X_T>0 suffices
   printf("s %.6g u %.12g C [%.12f,%.12f] X_T>=%.3g %s\n",sc,atof(v[3]),o.C.lo(),o.C.h,o.X.lo(),g?"STABLE":"undecided");return 0;}
 if(!strcmp(v[1],"star")||!strcmp(v[1],"scan")){ bool scan=!strcmp(v[1],"scan");double ulo=atof(v[3]),uhi=atof(v[4]),z0=atof(v[5]),J0=atof(v[6]);int n=scan?atoi(v[7]):1;NCOL=1;bool all=true;double mn=1e9;
  for(int i=0;i<n;i++){I U= n==1? I(ulo,uhi,0): iv(ulo+(uhi-ulo)*i/n,ulo+(uhi-ulo)*(i+1)/n); T u[16];T uu=var(0,U);I z(z0);u[0]=T(z/I(3.0))*(T(1.0)+var(2,I(0,1,0)*cc*z));u[1]=uu*T(z);u[2]=T(z);u[3]=T(s3)-var(3,I(0,1,0)*I(ch)*z);u[4]=T(iv(b0,b1)*z);u[5]=T(z);u[6]=T(0.0);u[7]=T(0.0)-var(1,iv(q0,q1)*z);
   Out o=run(u,J0); if(!scan){printf("ok %d why %d ln-depth %.4f\n",o.ok,o.why,o.tm);pr("C",o.C);pr("z",o.z);pr("X_T",o.X);printf("\n");pr("dX_T/du",o.dX[0]);pr("dC/du",o.dC[0]);pr("dM/du",o.dM[0]);printf("\n");pr("kappa*=-dC/dM",I(0.0)-o.dC[0]*vinv(o.dM[0]));printf("width C %.2e\n",o.C.h+o.C.n);}
   else{bool g=(o.ok||o.why==10)&&o.X.lo()>0; // why 10: only J undefined (X=g)
   if(!g){all=false;printf("not positive u in [%.6g,%.6g] why %d X_T lo %.3g\n",U.lo(),U.h,o.why,o.X.lo());}else mn=min(mn,o.X.lo());}}
  if(scan)printf("SCAN u in [%g,%g]: X_T>0 %s, min %.3g\n",ulo,uhi,all?"VERIFIED":"NOT verified",mn);return 0;}
 // W3 16 verifies the paper's box and both slopes. Keep W for exploratory runs.
 const bool paper=!strcmp(v[1],"W3");
 double a[8],J0; I kl,kh; int n;
 if(paper){
   for(int i=0;i<8;i++)a[i]=third::endpoint(i,true);
   J0=third::j0;
   kl=(iv(third::apex_lo,third::apex_hi)-I(third::c1))/I(third::m1);
   kh=I(third::kappa_hat);
   n=atoi(v[2]);
 }else{
   if(c!=15||strcmp(v[1],"W"))return 2;
   for(int i=0;i<8;i++)a[i]=atof(v[3+i]);
   J0=atof(v[11]);kl=I(atof(v[12]));kh=I(atof(v[13]));n=atoi(v[14]);
 }
 if(n<=0)return 2;
 double maxM=-INFINITY;
 NCOL=3;double w[8];for(double&x:w)x=1e9;double jm=1e9;bool ok=true;I Cr(1e9),Xr;bool f=true;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){I zr=iv(a[0]+(a[1]-a[0])*i/n,a[0]+(a[1]-a[0])*(i+1)/n),ur=iv(a[2]+(a[3]-a[2])*j/n,a[2]+(a[3]-a[2])*(j+1)/n);T z=var(0,zr),uu=var(1,ur),q=var(2,I(a[4],a[5],0)),X=var(3,I(a[6],a[7],0));
  T u[16];u[0]=q*z;u[1]=uu*z;u[2]=z;u[3]=X;for(int m=4;m<16;m++)u[m]=T(0.0);u[4]=T(1.0);u[8+3]=T(1.0);u[12+1]=T(1.0);
  Out o=run(u,J0);if(!o.ok){ok=false;printf("fail why %d\n",o.why);continue;} if(f){Cr=o.C;Xr=o.X;f=false;}else{Cr=hull(Cr,o.C);Xr=hull(Xr,o.X);} jm=min(jm,(o.J+I(J0)).lo());
  if(paper){
    if(!(o.M.h<third::margin_limit))ok=false;
    maxM=max(maxM,o.M.h);
  }
  I p=iv(b0,b1),Q=iv(q0,q1); for(int m=0;m<2;m++){I k(m?kh:kl);T kt(k); I lv=rng(o.dCt[0]+kt*o.dMt[0]),lx=rng(o.dCt[1]+kt*o.dMt[1]),ly=rng(o.dCt[2]+kt*o.dMt[2]); I du=ly+p*lv-Q*lx; if(m)du=I(0.0)-du; w[4*m]=min(w[4*m],-lv.h);w[4*m+1]=min(w[4*m+1],lx.lo());w[4*m+2]=min(w[4*m+2],du.lo());}}
 for(int m=0;m<8;m++)if(m%4!=3&&!(w[m]>0))ok=false; if(!(jm>0))ok=false;
 // the box must contain the linear star of every (y,z) in it
 I zr=I(a[0],a[1],0),v3=I(1.0)/I(3.0);if(!(a[4]<v3.lo()&&a[5]>(v3*(I(1.0)+cc*I(a[1]))).h&&a[7]>s3.h&&a[6]<(s3-I(ch)*I(a[1])).lo())){ok=false;printf("linear stars not inside W\n");} if(!((I(a[5])*I(a[1])).h<.03)){ok=false;printf("v2 exceeded\n");}
 if(paper){pr("kappa",kl);printf("M_T upper %.12g (required < 0.03)\n",maxM);}
 pr("C over W",Cr);pr("X_T",Xr);printf("\nkappa_lo: -lam_v>=%.3g lam_X>=%.3g dPsi/dy>=%.3g | kappa_hi: -lam_v>=%.3g lam_X>=%.3g -dPsi/dy>=%.3g\nW check s=%g: %s\n",w[0],w[1],w[2],w[4],w[5],w[6],sc,ok?"VERIFIED":"NOT verified");
 return ok?0:1;
}
