// Field at y=origin from smooth sources on real flat-space Poisson webs. Order read off the sprinkling.
// usage: blind-webs lambda n0 n1 nwebs seed [brute]. Units: tau60=1, i.e. rho=24*60/pi ; duration T=lambda.
// Only events with proper time to y small enough to have a chance of n<n1 are laid down (all interval points lie in that shell).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static unsigned long long s[4];static inline unsigned long long rl(unsigned long long x,int k){return(x<<k)|(x>>(64-k));}
static inline double U(void){unsigned long long r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((r>>11)+.5)*0x1p-53;}
static void seed(unsigned long long z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;unsigned long long y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s[i]=y^(y>>31);}}
static double gau(void){return sqrt(-2*log(U()))*cos(2*M_PI*U());}
static double M[4];static int J[4]={1,2,3,2},Kk[4]={0,0,0,2};static double Cc[4]={-2217./16,3795./28,-19305./448,-715./672};
static double bi[400][4],fq[400][4];
#define NS 6
typedef struct{double t,x[3];}P;static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return d<0?-1:d>0;}
int main(int c,char**v){double T=atof(v[1]);int n0=atoi(v[2]),n1=atoi(v[3]),nw=atoi(v[4]);seed(atol(v[5]));int brute=c>6;
 double rho=24*60/M_PI,mmax=n1+5*sqrt(n1)+8,smax=sqrt(24*mmax/M_PI/rho);
 for(int a=0;a<4;a++){int j=J[a],k=Kk[a];M[a]=6*exp(lgamma(2*j+2)+lgamma(2*k+2)-lgamma(2*j+2*k+4)+lgamma(2*j+1)+lgamma(2*k+1)-lgamma(2*j+2*k+2))/(j+k+1);}
 for(int n=0;n<400;n++){bi[n][0]=1;for(int k=1;k<4;k++)bi[n][k]=bi[n][k-1]*(n-k+1)/k;for(int a=0;a<4;a++){int j=J[a],k=Kk[a];double r=M[a];for(int i=0;i<j+k;i++)r*=(n-1-i);for(int i=2;i<=j;i++)r/=i;for(int i=2;i<=k;i++)r/=i;fq[n][a]=r;}}
 double Z=0;for(int n=n0;n<n1;n++)Z+=exp(lgamma(n+.5)-lgamma(n+1.));double Nn=sqrt(M_PI)/Z;
 // radial cdf in t of shell volume
 int nt=20000;double*cdf=malloc((nt+1)*sizeof(double));cdf[0]=0;for(int i=0;i<nt;i++){double t=(i+.5)*T/nt,l=t*t>smax?pow(t*t-smax,1.5):0;cdf[i+1]=cdf[i]+4*M_PI/3*(t*t*t-l)*T/nt;}
 double vol=cdf[nt];int cap=rho*vol+20*sqrt(rho*vol)+100;P*pt=malloc(cap*sizeof(P)),*ps=malloc(cap*sizeof(P));
 double h=.35;int g=ceil(2*T/h)+1;int*start=malloc((g*g*g+2)*sizeof(int));int*cel=malloc(cap*sizeof(int));
 double pref=sqrt(rho)/(2*M_PI*sqrt(6))/rho;static P in[400];static int dm[400],dp[400];
 for(int w=0;w<nw;w++){double mu=rho*vol;int n=(int)floor(mu+sqrt(mu)*gau()+.5);  // Poisson, mu>5000: normal approx
  for(int i=0;i<n;i++){double u=U()*vol;int lo=0,hi=nt;while(hi-lo>1){int m=(lo+hi)/2;if(cdf[m]<=u)lo=m;else hi=m;}double t=(lo+(u-cdf[lo])/(cdf[lo+1]-cdf[lo]))*T/nt;
   double l=t*t>smax?pow(t*t-smax,1.5):0,r=cbrt(l+U()*(t*t*t-l)),z=2*U()-1,ph=2*M_PI*U(),q=sqrt(1-z*z);pt[i].t=t;pt[i].x[0]=r*q*cos(ph);pt[i].x[1]=r*q*sin(ph);pt[i].x[2]=r*z;}
  memset(start,0,(g*g*g+2)*sizeof(int));for(int i=0;i<n;i++){int id=0;for(int d=0;d<3;d++)id=id*g+(int)((pt[i].x[d]+T)/h);cel[i]=id;start[id+2]++;}
  for(int i=0;i<g*g*g;i++)start[i+2]+=start[i+1];for(int i=0;i<n;i++)ps[start[cel[i]+1]++]=pt[i];
  for(int i=0;i<g*g*g;i++)if(start[i+1]-start[i]>1)qsort(ps+start[i],start[i+1]-start[i],sizeof(P),cmp);
  double L[NS]={0},R[NS]={0},R0[NS]={0};
  for(int i=0;i<n;i++){P X=ps[i];double r2=X.x[0]*X.x[0]+X.x[1]*X.x[1]+X.x[2]*X.x[2],r=sqrt(r2),sg=X.t*X.t-r2;int k=0;
   if(brute){for(int j=0;j<n&&k<=n1;j++){double dt=X.t-ps[j].t;if(dt<=0)continue;double a=X.x[0]-ps[j].x[0],b=X.x[1]-ps[j].x[1],e=X.x[2]-ps[j].x[2];if(a*a+b*b+e*e<dt*dt)in[k++]=ps[j];}}
   else{int d=0;for(int a=1;a<3;a++)if(fabs(X.x[a])>fabs(X.x[d]))d=a;int e=(d+1)%3,f=(d+2)%3;double ne=X.x[e]/X.x[d],nf=X.x[f]/X.x[d],nd=X.x[d]/r;
    double hd=.5*sqrt(sg*(1-nd*nd)+X.t*X.t*nd*nd),hw=.5*sqrt(sg)*sqrt(1+ne*ne+nf*nf);
    int a0=floor((X.x[d]/2-hd+T)/h),a1=floor((X.x[d]/2+hd+T)/h);if(a0<0)a0=0;if(a1>g-1)a1=g-1;
    for(int a=a0;a<=a1&&k<=n1;a++){double cd=-T+(a+.5)*h,we=hw+fabs(ne)*h/2,wf=hw+fabs(nf)*h/2;
     int b0=floor((cd*ne-we+T)/h),b1=floor((cd*ne+we+T)/h),c0=floor((cd*nf-wf+T)/h),c1=floor((cd*nf+wf+T)/h);if(b0<0)b0=0;if(c0<0)c0=0;if(b1>g-1)b1=g-1;if(c1>g-1)c1=g-1;
     for(int b=b0;b<=b1&&k<=n1;b++)for(int cc=c0;cc<=c1&&k<=n1;cc++){int I[3];I[d]=a;I[e]=b;I[f]=cc;int id=(I[0]*g+I[1])*g+I[2];
      for(int j=start[id];j<start[id+1]&&k<=n1;j++){double dt=X.t-ps[j].t;if(dt<=0)break;double p=X.x[0]-ps[j].x[0],q=X.x[1]-ps[j].x[1],z=X.x[2]-ps[j].x[2];if(p*p+q*q+z*z<dt*dt)in[k++]=ps[j];}}}}
   if(k!=0&&(k<n0||k>=n1))continue;
   double t=X.t,en=pow(sin(M_PI*t/T),2),w0=T/10,z0=T/2;double S[NS];
   S[0]=en;                                                             // smooth pulse from all directions, scales with T
   S[1]=exp(-((t-z0)*(t-z0)+X.x[0]*X.x[0]+X.x[1]*X.x[1]+(X.x[2]-z0)*(X.x[2]-z0))/(2*w0*w0)); // blob on the light cone, scales with T
   S[2]=en*cos(2*M_PI*t/4.);                                            // fixed period 4 tau60, duration T
   S[3]=exp(-((t-z0)*(t-z0)+X.x[0]*X.x[0]+X.x[1]*X.x[1]+(X.x[2]-z0)*(X.x[2]-z0))/(2*.64)); // blob of fixed width 0.8 tau60 at distance T/2
   S[4]=en*cos(2*M_PI*t*4/T);                                           // four periods in T, scales with T
   S[5]=1;
   if(k==0){for(int a=0;a<NS;a++)L[a]+=S[a];if(n0>0)continue;}
   for(int a=0;a<k;a++)dm[a]=dp[a]=0;
   for(int a=0;a<k;a++)for(int b=0;b<a;b++){double dt=in[a].t-in[b].t,p=in[a].x[0]-in[b].x[0],q=in[a].x[1]-in[b].x[1],z=in[a].x[2]-in[b].x[2];if(p*p+q*q+z*z<dt*dt){if(dt>0){dp[a]++;dm[b]++;}else{dp[b]++;dm[a]++;}}}
   double B=9251./192;for(int a=0;a<4;a++){int j=J[a],l=Kk[a];double q=0;for(int u=0;u<k;u++)q+=(bi[dm[u]][j]*bi[dp[u]][l]+bi[dm[u]][l]*bi[dp[u]][j])/2;B+=Cc[a]*q/k/fq[k][a];}
   for(int a=0;a<NS;a++){R[a]+=S[a]*Nn*B;R0[a]+=S[a]*Nn;}
  }
  for(int a=0;a<NS;a++)printf("%.8g %.8g %.8g ",pref*L[a],pref*R[a],pref*R0[a]);printf("%d\n",n);fflush(stdout);}
}
