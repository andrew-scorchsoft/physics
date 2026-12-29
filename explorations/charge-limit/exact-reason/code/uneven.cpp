// reduced heavy star, d space dims, s=d-2. outward RK (GBS-like RK8 replaced by RK4 w/ small step in long double)
// spherical: U,P,L ; plus l=2 linear ; plus l=0 second-order averaged.  U(0)=1 scaling.
#include <cstdio>
#include <cmath>
#include <vector>
#include <cstdlib>
typedef long double D;
D d,s_;
// pot functions and derivatives. rhs for lapU = A(U,P), lapP = B(U,P,L), lapL=C(U,P,L); k param
struct J2{D v,g[3],h[3][3];}; // vars U,P,L
static J2 term(D c,D a,int p,int l,D U,D P,D L){ // c U^a P^p L^l
  J2 r; D u0=powl(U,a),u1=a*powl(U,a-1),u2=a*(a-1)*powl(U,a-2);
  D p0=p==0?1:p==1?P:P*P,p1=p==0?0:p==1?1:2*P,p2=p==2?2:0,l0=l?L:1,l1=l?1:0;
  r.v=c*u0*p0*l0;r.g[0]=c*u1*p0*l0;r.g[1]=c*u0*p1*l0;r.g[2]=c*u0*p0*l1;
  r.h[0][0]=c*u2*p0*l0;r.h[0][1]=r.h[1][0]=c*u1*p1*l0;r.h[0][2]=r.h[2][0]=c*u1*p0*l1;
  r.h[1][1]=c*u0*p2*l0;r.h[1][2]=r.h[2][1]=c*u0*p1*l1;r.h[2][2]=0;return r;}
static void add(J2&a,const J2&b){a.v+=b.v;for(int i=0;i<3;i++){a.g[i]+=b.g[i];for(int j=0;j<3;j++)a.h[i][j]+=b.h[i][j];}}
static void F(D k,D U,D P,D L,J2 f[3]){D s=s_;
  f[0]=term(-1,(s+2)/s,2,0,U,P,L);
  f[1]=term(-k,2/s,1,0,U,P,L);add(f[1],term(-1,(s+2)/s,1,1,U,P,L));
  f[2]=term(-2*d,2/s-1,0,0,U,P,L);add(f[2],term(-2*k/s,2/s-1,2,0,U,P,L));add(f[2],term(-(s+2)/s,2/s,2,1,U,P,L));}
// state: 0-2 y0, 3-5 y0'; optional l=2: y2[m],y2'[m] m=0..2 sols (3 cols); then second order
struct Out{D U,Up,P,Pp,L,Lp;};
static void deriv(int mode,D k,D r,const D*y,D*dy,const D*amp){
  J2 f[3];F(k,y[0],y[1],y[2],f);
  for(int i=0;i<3;i++){dy[i]=y[3+i];dy[3+i]=f[i].v-(r>0?(d-1)*y[3+i]/r:0);if(r==0)dy[3+i]=f[i].v/d;}
  if(mode>=1){ // l=2: write u=r^2 w : w''+(d+3)/r w' = f.g w
    int nc=mode==1?3:1;
    for(int c=0;c<nc;c++){const D*w=y+6+6*c;D*dw=dy+6+6*c;
      for(int i=0;i<3;i++){dw[i]=w[3+i];D q=0;for(int j=0;j<3;j++)q+=f[i].g[j]*w[j];dw[3+i]=r>0?q-(d+3)*w[3+i]/r:q/(d+4);}}
    if(mode==2){ // second order l=0, sigma=<Y^2>=1 ; two cols: source, and dk
      const D*w=y+6;
      for(int c=0;c<2;c++){const D*z=y+12+6*c;D*dz=dy+12+6*c;
        for(int i=0;i<3;i++){dz[i]=z[3+i];D q=0;for(int j=0;j<3;j++)q+=f[i].g[j]*z[j];
          if(c==0)for(int a=0;a<3;a++)for(int b=0;b<3;b++)q+=0.5L*f[i].h[a][b]*w[a]*w[b]*r*r*r*r;
          else{ if(i==1)q+=-powl(y[0],2/s_)*y[1]; if(i==2)q+=-2/s_*powl(y[0],2/s_-1)*y[1]*y[1];}
          dz[3+i]=r>0?q-(d-1)*z[3+i]/r:q/d;}}}
  }}
static void integ(int mode,D k,D p,D l,const D*w0,D R,int N,D*y,int&n){
  n=mode==0?6:mode==1?24:24;for(int i=0;i<24;i++)y[i]=0;y[0]=1;y[1]=p;y[2]=l;
  if(mode==1)for(int c=0;c<3;c++)y[6+6*c+c]=1;
  if(mode==2)for(int i=0;i<3;i++)y[6+i]=w0[i];
  // grid r = A sinh(b t)
  D A=2,b=asinhl(R/A),h=1.0L/N;D k1[24],k2[24],k3[24],k4[24],t[24];
  // use RK4 with Richardson outside -> instead 6th order via composition is messy; use many steps
  for(int j=0;j<N;j++){D x0=j*h,x1=x0+h/2,x2=x0+h;
    D r0=A*sinhl(b*x0),r1=A*sinhl(b*x1),r2=A*sinhl(b*x2),g0=A*b*coshl(b*x0),g1=A*b*coshl(b*x1),g2=A*b*coshl(b*x2);
    deriv(mode,k,r0,y,k1,0);for(int i=0;i<n;i++)t[i]=y[i]+h/2*g0*k1[i];
    deriv(mode,k,r1,t,k2,0);for(int i=0;i<n;i++)t[i]=y[i]+h/2*g1*k2[i];
    deriv(mode,k,r1,t,k3,0);for(int i=0;i<n;i++)t[i]=y[i]+h*g1*k3[i];
    deriv(mode,k,r2,t,k4,0);for(int i=0;i<n;i++)y[i]+=h/6*(g0*k1[i]+2*g1*k2[i]+2*g1*k3[i]+g2*k4[i]);}
}
int main(int c,char**v){ // d p l k R N mode
  d=strtold(v[1],0);s_=d-2;D p=strtold(v[2],0),l=strtold(v[3],0),k=strtold(v[4],0),R=strtold(v[5],0);int N=atoi(v[6]);
  int dbg=c>7;
  auto Fv=[&](D p,D l,D k){D y[24];int n;integ(0,k,p,l,0,R,N,y,n);return y[1];};
  D x[3]={p,l,k};D best=0;
  if(getenv("FIX")){D k0=x[2],k1=k0+1e-4L,f0=Fv(p,l,k0);for(int i=0;i<30;i++){D f1=Fv(p,l,k1);if(f1==f0)break;D kn=k1-f1*(k1-k0)/(f1-f0);k0=k1;f0=f1;k1=kn;}x[2]=k1;printf("k %.10Lg ",k1);} else for(int it=0;it<40;it++){D hh=2e-4L;
    auto G=[&](D p,D l,D k,D*o){D f0=Fv(p,l,k),a=Fv(p+hh,l,k),b=Fv(p-hh,l,k),e=Fv(p,l+hh,k),g=Fv(p,l-hh,k);
      D a2=Fv(p+2*hh,l,k),b2=Fv(p-2*hh,l,k),e2=Fv(p,l+2*hh,k),g2=Fv(p,l-2*hh,k);
      o[0]=f0;o[1]=(8*(a-b)-(a2-b2))/(12*hh);o[2]=(8*(e-g)-(e2-g2))/(12*hh);
      o[3]=(16*(a+b)-(a2+b2)-30*f0)/(12*hh*hh);o[4]=(16*(e+g)-(e2+g2)-30*f0)/(12*hh*hh);
      o[5]=(Fv(p+hh,l+hh,k)-Fv(p+hh,l-hh,k)-Fv(p-hh,l+hh,k)+Fv(p-hh,l-hh,k))/(4*hh*hh);};
    D o[6],q1[3],q2[3];G(x[0],x[1],x[2],o);D dk=1e-4L;
    auto G1=[&](D k,D*o){D p=x[0],l=x[1];o[0]=Fv(p,l,k);o[1]=(Fv(p+hh,l,k)-Fv(p-hh,l,k))/(2*hh);o[2]=(Fv(p,l+hh,k)-Fv(p,l-hh,k))/(2*hh);};
    G1(x[2]+dk,q1);G1(x[2]-dk,q2);
    D M[3][4]={{o[1],o[2],(q1[0]-q2[0])/(2*dk),-o[0]},{o[3],o[5],(q1[1]-q2[1])/(2*dk),-o[1]},{o[5],o[4],(q1[2]-q2[2])/(2*dk),-o[2]}};
    for(int i=0;i<3;i++){int pv=i;for(int j=i;j<3;j++)if(fabsl(M[j][i])>fabsl(M[pv][i]))pv=j;for(int m=0;m<4;m++)std::swap(M[i][m],M[pv][m]);
      for(int j=0;j<3;j++)if(j!=i){D q=M[j][i]/M[i][i];for(int m=i;m<4;m++)M[j][m]-=q*M[i][m];}}
    D st[3],mx=0;for(int i=0;i<3;i++){st[i]=M[i][3]/M[i][i];mx=fmaxl(mx,fabsl(st[i]));}
    D t=mx>0.1L?0.1L/mx:1;for(int i=0;i<3;i++)x[i]+=t*st[i];
    if(dbg)fprintf(stderr,"%d %.10Lg %.10Lg %.12Lg step %.2Lg det %.3Lg\n",it,x[0],x[1],x[2],mx,o[3]*o[4]-o[5]*o[5]);
    if(!(mx<1e9))return 1;
    if(mx<1e-11L||it==39){printf("d %.4Lf phi0 %.12Lg L0 %.12Lg k %.13Lg c %.12Lf step %.1Le det %.2Lg",d,x[0],x[1],x[2],(x[2]-d)/2,mx,o[3]*o[4]-o[5]*o[5]);break;}}
  D y[24];int n;integ(0,x[2],x[0],x[1],0,R,N,y,n);D Ui=y[0]+y[3]*R/(d-2);printf(" Uinf %.9Lf",Ui);
  // l=2
  integ(1,x[2],x[0],x[1],0,R,N,y,n); // cond: P part 0; u: growing coefficient a in w=a+b/r^{d+2}: a=w+ r w'/(d+2)=0 ; L: a=-Ui (note L also has 1/r tails) 
  {D M[3][4];for(int c=0;c<3;c++){D*w=y+6+6*c;M[0][c]=w[1];M[1][c]=w[0]+R*w[3]/(d+2);M[2][c]=w[2]+R*w[5]/(d+2);}
   // L eq far: lap L = -2d U^{2/s-1}; U=Ui+M/r^{s}+u Y ; perturbation of source by u small ~r^-(..)
   M[0][3]=0;M[1][3]=0;M[2][3]=-powl(Ui,2/s_-1);
   D sc=1;for(int i=0;i<3;i++){int pv=i;for(int j=i;j<3;j++)if(fabsl(M[j][i])>fabsl(M[pv][i]))pv=j;for(int m=0;m<4;m++)std::swap(M[i][m],M[pv][m]);
      for(int j=0;j<3;j++)if(j!=i){D q=M[j][i]/M[i][i];for(int m=i;m<4;m++)M[j][m]-=q*M[i][m];}}
   D w0[3];for(int i=0;i<3;i++)w0[i]=M[i][3]/M[i][i];
   D z[24];integ(2,x[2],x[0],x[1],w0,R,N,z,n);
   // choose k2 so P2(R)=0
   D k2=-z[12+1]/z[18+1];
   printf(" w0 %.6Lg %.6Lg %.6Lg k2(sigma=1) %.8Lf  P1(R) %.2Lg\n",w0[0],w0[1],w0[2],k2,z[7]);}
}
