// Direct sprinkling of causal intervals; rule evaluated from the causal order alone.
// usage: blind-mc frw file.tab D sigma_scale(T0) conv n0 n1 A nsamp seed   |  blind-mc pw k n0 n1 A nsamp seed
// frw: table of a(eta) on eta in [e0,e1]; T0=0 means the exact thin limit. Output strength of rule, error, link check.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static unsigned long long s[4];static inline unsigned long long rl(unsigned long long x,int k){return(x<<k)|(x>>(64-k));}
static inline double U(void){unsigned long long r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((r>>11)+.5)*0x1p-53;}
static void seed(unsigned long long z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;unsigned long long y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s[i]=y^(y>>31);}}
static int pois(double m){int k=0;double t=0;for(;;){t-=log(U());if(t>m)return k;k++;}}
#define NX 4000
static double p[NX],q[NX],X[NX],Y[NX];static int dm[NX],dp[NX];
static double M[4],lf[4000];static int J[4]={1,2,3,2},Kk[4]={0,0,0,2};static double Cc[4]={-2217./16,3795./28,-19305./448,-715./672};
static double bin(int n,int k){double r=1;for(int i=0;i<k;i++)r*=(double)(n-i)/(i+1);return r;}
static double flatq(int n,int a){int j=J[a],k=Kk[a];double r=M[a];for(int i=0;i<j+k;i++)r*=(n-1-i);for(int i=2;i<=j;i++)r/=i;for(int i=2;i<=k;i++)r/=i;return r;}
static double F(int n){double B=9251./192;for(int a=0;a<4;a++){int j=J[a],k=Kk[a];double S=0;for(int i=0;i<n;i++)S+=(bin(dm[i],j)*bin(dp[i],k)+bin(dm[i],k)*bin(dp[i],j))/2;B+=Cc[a]*S/n/flatq(n,a);}return B;}
static double tab[200001],e0,e1;static int nt;static double af(double e){double u=(e-e0)/(e1-e0)*(nt-1);int i=(int)u;if(i<0)i=0;if(i>nt-2)i=nt-2;u-=i;return tab[i]*(1-u)+tab[i+1]*u;}
static double k_;static double act(double du,double x0,double y0,double x1,double y1){double a=k_*du;
 return k_/(2*sin(a))*((x0*x0+x1*x1)*cos(a)-2*x0*x1)+k_/(2*sinh(a))*((y0*y0+y1*y1)*cosh(a)-2*y0*y1);}
int main(int c,char**v){int pw=!strcmp(v[1],"pw");double D=0,T0=0,A;int n0,n1,conv='r';long N;int o;
 if(pw){k_=atof(v[2]);o=3;}else{FILE*f=fopen(v[2],"r");if(fscanf(f,"%d %lf %lf",&nt,&e0,&e1)!=3)return 1;for(int i=0;i<nt;i++)if(fscanf(f,"%lf",tab+i)!=1)return 1;D=atof(v[3]);T0=atof(v[4]);conv=v[5][0];o=6;}
 n0=atoi(v[o]);n1=atoi(v[o+1]);A=atof(v[o+2]);N=atol(v[o+3]);seed(atol(v[o+4]));
 for(int a=0;a<4;a++){int j=J[a],k=Kk[a];M[a]=6*exp(lgamma(2*j+2)+lgamma(2*k+2)-lgamma(2*j+2*k+4)+lgamma(2*j+1)+lgamma(2*k+1)-lgamma(2*j+2*k+2))/(j+k+1);}
 double Z=0;for(int n=n0;n<n1;n++)Z+=exp(lgamma(n+.5)-lgamma(n+1.));double Nn=sqrt(M_PI)/Z;
 // two passes: m uniform over [mlo,mhi]/A for the rule ; link from t=sqrt(m)
 double mlo=fmax(0,n0-7*sqrt(n0)-5)/A*(T0>0?.6:1),mhi=(n1+8*sqrt(n1)+10)/A*(T0>0?1.6:1);double S1=0,S2=0,G1=0,G2=0;long used=0;double fs=0,fs2=0;
 double L1=0,L2=0;double rho=T0>0?24*60/M_PI/pow(T0,4):0;
 for(long it=0;it<2*N;it++){int link=it&1;double m,wt;if(!link){m=mlo+(mhi-mlo)*U();wt=(mhi-mlo)/sqrt(M_PI*m);}else{double tm=6/sqrt(A),t=tm*U();m=t*t;wt=2*tm/sqrt(M_PI);}
  int n=0;double amp;
  if(pw){ // thin plane-wave interval, s=1: points at u, transverse x,y, v ; V/Vflat=A by construction of the count
   amp=1/sqrt(k_/sin(k_)*k_/sinh(k_));
   // bounding cylinder: Q<1, u in (0,1): envelope density in u is W(u)=1/sqrt(alpha beta) <= Wm
   static double Wm=0;if(!Wm)for(int i=1;i<2000;i++){double u=i/2000.,w=sqrt(sin(k_*u)*sin(k_*(1-u))*sinh(k_*u)*sinh(k_*(1-u))/(sin(k_)*sinh(k_)))/k_;if(w>Wm)Wm=w;}Wm=Wm*1.0000001;
   // volume = int du 2pi W dQ (1-Q)  ; flat total pi/6 for s=1 -> m counts flat; envelope count = m*(2pi Wm)/(pi/6)=12 Wm m
   int c0=pois(12*Wm*m);for(int i=0;i<c0;i++){double u=U(),Q=U(),e=U(),w=sqrt(sin(k_*u)*sin(k_*(1-u))*sinh(k_*u)*sinh(k_*(1-u))/(sin(k_)*sinh(k_)))/k_;
     if(U()*Wm>w||e>1-Q)continue;double al=k_*sin(k_)/(sin(k_*u)*sin(k_*(1-u))),be=k_*sinh(k_)/(sinh(k_*u)*sinh(k_*(1-u))),ph=2*M_PI*U();
     X[n]=sqrt(2*Q/al)*cos(ph);Y[n]=sqrt(2*Q/be)*sin(ph);p[n]=u;q[n]=e+act(u,0,0,X[n],Y[n]);n++;}
  }else{double sg=T0>0?sqrt(24*m/(M_PI*rho)):0,ex,ey;
   if(conv=='r'){ex=-sqrt(D*D+sg);ey=0;}else if(conv=='t'){ex=-D;ey=0;if(sg>=D*D)continue;}else{ex=-D;ey=sqrt(D*D+sg)-D;}
   double de=ey-ex,r=sqrt(de*de-sg),amax=pow(af(ey),4);if(ex<e0){fprintf(stderr,"range\n");return 2;}amp=af(ex)*af(ey);
   int c0=pois(m*amax); // flat-uniform points in the unit diamond (p,q,perp in units of tau)
   for(int i=0;i<c0;i++){double P,Q,h;do{P=U();Q=U();h=U()*.25;}while(h>fmin(P*Q,(1-P)*(1-Q)));
     double a=af(ex+(P*(de+r)+Q*(de-r))/2);if(U()*amax>a*a*a*a)continue;double ph=2*M_PI*U();p[n]=P;q[n]=Q;X[n]=sqrt(h)*cos(ph);Y[n]=sqrt(h)*sin(ph);n++;}
  }
  double val=0;
  if(link){val=n==0?wt*amp:0;L1+=val;L2+=val*val;continue;}
  if(n>=n0&&n<n1){memset(dm,0,sizeof(int)*n);memset(dp,0,sizeof(int)*n);
   for(int i=0;i<n;i++)for(int j=0;j<i;j++){int a=i,b=j;if(p[a]>p[b]){a=j;b=i;}double dv=q[b]-q[a],du=p[b]-p[a],S;
     if(pw)S=act(du,X[a],Y[a],X[b],Y[b]);else{double x=X[b]-X[a],y=Y[b]-Y[a];S=(x*x+y*y)/du;}
     if(dv>S){dp[a]++;dm[b]++;}}
   double f=F(n);fs+=f;fs2+=f*f;used++;val=Nn*wt*amp*f;}
  S1+=val;S2+=val*val;}
 double a=S1/N,b=L1/N;printf("rule %.5f +- %.5f  link %.5f +- %.5f  (F/N per interval: mean %.4f sd %.3f)\n",a,sqrt((S2/N-a*a)/N),b,sqrt((L2/N-b*b)/N),fs/used,sqrt(fs2/used-fs*fs/used/used));}
