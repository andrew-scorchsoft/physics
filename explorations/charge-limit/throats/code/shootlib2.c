// Method A: shooting by Gragg-Bulirsch-Stoer, proper-distance gauge ds2=-e^{2a}dt2+ds2+R2 dOm. -DQUAD for 113-bit floats.
#include <math.h>
#include <stdlib.h>
#ifdef QUAD
#include <quadmath.h>
typedef __float128 Q;
#define K 9
#define PW 17
#define FA fabsq
#define POW powq
#define NANQ isnanq
#else
typedef double Q;
#define K 6
#define PW 11
#define FA fabs
#define POW pow
#define NANQ isnan
#endif
#define N 7
static Q m2,q2,TOL; static int ntraj=0;
static inline void f(const Q*y,Q*d){Q R=y[0],P=y[1],k=y[2],E=y[3],B=y[4],p=y[5],s=y[6];Q PR=P/R,b=q2*B*B*p*p;
 d[0]=P;d[1]=k*P-2*R*(s*s+b);d[2]=3-2*m2*p*p+4*b-k*k+E*E-2*PR*k;d[3]=2*q2*B*p*p-2*PR*E;d[4]=E-k*B;d[5]=s;d[6]=-(k+2*PR)*s+(m2-q2*B*B)*p;}
static void mid(const Q*y,Q H,int n,Q*out){Q h=H/n,a[N],b[N],d[N],c;f(y,d);for(int i=0;i<N;i++){a[i]=y[i];b[i]=y[i]+h*d[i];}
 for(int j=1;j<n;j++){f(b,d);for(int i=0;i<N;i++){c=a[i]+2*h*d[i];a[i]=b[i];b[i]=c;}}
 f(b,d);for(int i=0;i<N;i++)out[i]=(a[i]+b[i]+h*d[i])/2;}
static Q step(const Q*y,Q H,Q*o){static Q T[K][K][N];for(int j=0;j<K;j++){mid(y,H,2*(j+1),T[j][0]);for(int l=1;l<=j;l++){Q r=(Q)(j+1)/(Q)(j+1-l);r=r*r-1;for(int i=0;i<N;i++)T[j][l][i]=T[j][l-1][i]+(T[j][l-1][i]-T[j-1][l-1][i])/r;}}
 Q e=0;for(int i=0;i<N;i++){o[i]=T[K-1][K-1][i];Q sc=FA(o[i]);if(i==5||i==6)sc=FA(y[5])+FA(y[6]);if(i==1)sc=FA(o[1])+(Q)1e-3*TOL;Q w=FA(T[K-1][K-1][i]-T[K-1][K-2][i])/(sc+(Q)1e-30);if(i==1)w*=0.01;if(w>e)e=w;}return e;}
static void start(Q p0,Q B0,Q e,Q*y){Q b=q2*B0*B0*p0*p0,k1=(3-2*m2*p0*p0+4*b)/3,E1=2*q2*B0*p0*p0/3,p2=(m2-q2*B0*B0)*p0/6,R3=(k1-2*b)/6;
 y[0]=e+R3*e*e*e;y[1]=1+3*R3*e*e;y[2]=k1*e;y[3]=E1*e;y[4]=B0+(E1-k1*B0)*e*e/2;y[5]=p0+p2*e*e;y[6]=2*p2*e;}
// class: '+'=1 (no node, regular so far), '-'=-1 node, 'c'=0 areal radius turns over. info: throat estimate at minimal |P|+|psi| etc.
static int run(Q p0,Q B0,double*rec,int nrec,int*nout,Q*best){Q y[N],o[N],e=(sizeof(Q)>8)?(Q)1e-7:(Q)1e-4;start(p0,B0,e,y);Q s=e,H=e;int c=0,n=0;Q bm=1e30;ntraj++;
 while(c++<4000){Q er=step(y,H,o);if(NANQ(er))return 0;if(er>TOL){Q g=0.85*POW(TOL/er,(Q)1/PW);H*=(g<0.2?0.2:g);if(H<1e-14*s)return 0;continue;}
  for(int i=0;i<N;i++)y[i]=o[i];s+=H;Q g=0.85*POW(TOL/(er+(Q)1e-40),(Q)1/PW);H*=(g>2.5?2.5:g);if(H>0.4)H=0.4;
  if(rec&&n<nrec){double*z=rec+8*n;z[0]=s;for(int i=0;i<N;i++)z[i+1]=y[i];n++;*nout=n;}
  if(best){Q w=FA(y[1])/y[0]+y[5]*y[5]+y[6]*y[6]; if(w<bm){bm=w;for(int i=0;i<N;i++)best[i]=y[i];best[N]=s;best[N+1]=w;}}
  if(y[1]<=0)return 0; if(y[5]<=0)return -1;
  if(y[6]>0&&q2*y[4]*y[4]<m2&&y[3]<y[2]*y[4]&&y[5]>1.5*p0)return 1;
  if(y[1]>50&&y[1]>0.99*y[0])return 1;}
 return 1;}
void setp(const char*D,const char*x,double tol){
#ifdef QUAD
 Q d=strtoflt128(D,0),X=strtoflt128(x,0);
#else
 Q d=atof(D),X=atof(x);
#endif
 m2=d*(d-3);q2=X*X*d*d;TOL=tol;}
static Q cvt(double a,double b){return (Q)a+(Q)b;}
int cls(double p0,double u){Q B=(Q)u/POW(q2,(Q)0.5);return run(p0,B,0,0,0,0);} // u=q B0
int traj(double p0,double u,double du,double*rec,int nrec){int n=0;Q B=((Q)u+(Q)du)/POW(q2,(Q)0.5);run(p0,B,rec,nrec,&n,0);return n;}
// inner: at fixed phi0, bracket u in [ulo (non +), uhi (+)]; bisect to edge; returns class on the non+ side
static int edge(Q p0,Q ulo,Q uhi,int it,Q*u){Q iq=1/POW(q2,(Q)0.5);int c=9;for(int i=0;i<it;i++){Q m=(ulo+uhi)/2;if(m==ulo||m==uhi)break;int r=run(p0,m*iq,0,0,0,0);if(r==1)uhi=m;else{ulo=m;c=r;}}*u=uhi;if(c==9)c=run(p0,ulo*iq,0,0,0,0);return c;}
int edgecls(double p0,double ulo,double uhi,int it,double*uo){Q u;int c=edge(p0,ulo,uhi,it,&u);*uo=u;return c;}
// outer bisection: phi0 in [pa (c-side), pb (- side)]; out: phi0,u(as hi+lo doubles), throat R, E, k, qB, s, w
int triple(double pa,double pb,double ulo,double uhi,int it,double*out){Q a=pa,b=pb,u=0;Q L=ulo,U=uhi;
 for(int i=0;i<it;i++){Q m=(a+b)/2;if(m==a||m==b)break;int c=edge(m,L,U,it+20,&u);if(c==0)a=m;else b=m;}
 Q p=(a+b)/2;edge(p,L,U,it+30,&u);Q best[N+2];Q sq=POW(q2,(Q)0.5);run(p,u/sq,0,0,0,best);
 out[0]=p;out[1]=(double)(p-(Q)out[0]);out[2]=u;out[3]=(double)(u-(Q)out[2]);out[4]=best[0];out[5]=(double)(best[0]-(Q)out[4]);out[6]=best[3];out[7]=best[2];out[8]=best[4]*sq;out[9]=best[N];out[10]=best[N+1];out[11]=b-a;return ntraj;}
