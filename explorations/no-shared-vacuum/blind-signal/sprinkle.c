/* Direct sprinkling. Observer at eta=0 (look-back conformal time t>0 for the past). Points Poisson with density
   rho a(t)^4 in the shell 0<t^2-r^2<S2 of the past cone. A blocker of a pair with s^2<S2 itself has s^2<S2
   (reverse triangle inequality), so the shell gives exactly the same links as the whole cone.
   usage: sprinkle seed rho S2 model tmax nbin ; model 0 Minkowski, 1 de Sitter 1/(1+t), 2 table on stdin (t a) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
/* splitmix64 */ static unsigned long long s;static double U(){unsigned long long z=(s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return ((z^(z>>31))>>11)*0x1p-53;}
typedef struct{double t,x,y,z;}P;static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return d<0?-1:d>0;}
int main(int c,char**v){s=atoll(v[1])*0xD1342543DE82EF95ULL+12345;for(int i=0;i<50;i++)U();
 double rho=atof(v[2]),S2=atof(v[3]);int mod=atoi(v[4]);double T=atof(v[5]);int nb=atoi(v[6]);
 static double tb[4001];int nt=4000;if(mod==2)for(int i=0;i<=nt;i++){double q;if(scanf("%lf %lf",&q,&tb[i])!=2)return 1;}
 /* envelope a<=1. candidate count: rho*int 4pi r^2 dr dt = rho*2pi int r ds2 dt <= rho*2pi*S2*T^2/2 */
 double mean=rho*M_PI*S2*T*T;long N=(long)(mean+sqrt(mean)*sqrt(-2*log(1-U()))*cos(2*M_PI*U())+.5);
 P*p=malloc(sizeof(P)*(N/2+1000));long n=0,cap=N/2+1000;
 for(long i=0;i<N;i++){double t=T*sqrt(U()),s2=S2*U(),u1=U(),u2=U(),ph=2*M_PI*U(),w=U();if(s2>=t*t)continue;double r=sqrt(t*t-s2);
  double a=mod==0?1:mod==1?1/(1+t):0;if(mod==2){double q=t/T*nt;int k=(int)q;if(k>=nt)k=nt-1;a=tb[k]+(q-k)*(tb[k+1]-tb[k]);}
  if(u1>=(r/t)*a*a*a*a)continue;double ct=2*u2-1,st=sqrt(1-ct*ct);if(n==cap){cap*=2;p=realloc(p,sizeof(P)*cap);}p[n++]=(P){t,r*st*cos(ph),r*st*sin(ph),r*ct};(void)w;}
 qsort(p,n,sizeof(P),cmp);
 /* Links stored by layer of r (NL) and bin of cos(theta) (NB). For a related pair 2(1-cos th) <= (dt^2-dr^2)/(r r1),
    dt-dr <= t-r <= S2/t, dt+dr <= 2t, so th^2 <~ 2 S2/(r r1); window has a 20% margin. Set NB=1 for brute force. */
 enum{NL=32};int NB=c>7?atoi(v[7]):400;P**L=calloc(NL*NB,sizeof(P*));int*ln=calloc(NL*NB,sizeof(int)),*lc=calloc(NL*NB,sizeof(int));
 long m=0;long*h=calloc(nb,sizeof(long));double smax=0;
 for(long i=0;i<n;i++){P q=p[i];int ok=1;double r=sqrt(q.x*q.x+q.y*q.y+q.z*q.z),ct=q.z/r;int top=(int)(r/T*NL);if(top>=NL)top=NL-1;
  for(int l=top;l>=0&&ok;l--){double lo=l*T/NL,th=l?1.2*sqrt(2*S2/(r*lo)):4;int b0=(int)((ct-th+1)/2*NB),b1=(int)((ct+th+1)/2*NB);if(b0<0||ct-th<-1)b0=0;if(b1>=NB)b1=NB-1;
   for(int b=b0;b<=b1&&ok;b++){int k=l*NB+b;P*A=L[k];for(int j=ln[k]-1;j>=0;j--){double dt=q.t-A[j].t,dz=q.z-A[j].z;if(dz>dt||dz<-dt)continue;double dx=q.x-A[j].x,dy=q.y-A[j].y;if(dt*dt>dx*dx+dy*dy+dz*dz){ok=0;break;}}}}
  if(ok){int b=(int)((ct+1)/2*NB);if(b>=NB)b=NB-1;int k=top*NB+b;if(ln[k]==lc[k]){lc[k]=lc[k]*2+4;L[k]=realloc(L[k],sizeof(P)*lc[k]);}L[k][ln[k]++]=q;m++;h[(int)(q.t/T*nb)]++;double s2=q.t*q.t-r*r;if(s2>smax)smax=s2;}}
 fprintf(stderr,"points %ld links %ld s2max/S2 %.3f\n",n,m,smax/S2);for(int i=0;i<nb;i++)printf("%ld ",h[i]);printf("\n");}
