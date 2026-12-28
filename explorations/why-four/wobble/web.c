/* Poisson web in flat D-dim spacetime, density 1. Build: gcc -O3 -march=native web.c -o web -lm
   web chain D R reps seed maxN_for_action : diamond of a ball of radius R (Poisson number of points).
     prints per run: N  longest_chain  n_maximal  gap  S
     gap = distance the ball's radius can shrink before the first point leaves the diamond
     S = discrete (Benincasa-Dowker) action in units where each point counts +1
   web mol D R reps seed : horizon molecules at the ball's edge (definition in REPORT.md). prints per run: count */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline double U(void){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return ((r>>11)+0.5)*0x1p-53;}
static void seed(uint64_t z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t x=z;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;s[i]=x^(x>>31);}}
static double gau(void){return sqrt(-2*log(U()))*cos(2*M_PI*U());}
static long poi(double m){ /* exact: split, then count exponentials */ long n=0;while(m>50){m-=50;double p=1,L=exp(-50.);long k=0;while((p*=U())>L)k++;n+=k;}double p=1,L=exp(-m);while((p*=U())>L)n++;return n;}
static double ball(int d){return pow(M_PI,d/2.)/tgamma(d/2.+1);}
typedef struct{double t,x[3];}P;
static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return (d>0)-(d<0);}
static void dir(int d,double r,double*x){double n=0;x[0]=x[1]=x[2]=0;if(d==1){x[0]=U()<.5?r:-r;return;}for(int i=0;i<d;i++){x[i]=gau();n+=x[i]*x[i];}n=r/sqrt(n);for(int i=0;i<d;i++)x[i]*=n;}
static inline int prec(const P*a,const P*b){double dt=b->t-a->t;if(dt<=0)return 0;double e0=b->x[0]-a->x[0],e1=b->x[1]-a->x[1],e2=b->x[2]-a->x[2];return dt*dt>e0*e0+e1*e1+e2*e2;}
static double rad(const P*p){return sqrt(p->x[0]*p->x[0]+p->x[1]*p->x[1]+p->x[2]*p->x[2]);}
int main(int c,char**v){
 int D=atoi(v[2]),d=D-1;double R=atof(v[3]);int reps=atoi(v[4]);seed(atoi(v[5]));
 if(!strcmp(v[1],"chain")){
  int maxA=atoi(v[6]);double V=2*ball(d)*pow(R,D)/D;
  for(int q=0;q<reps;q++){
   long n=poi(V);P*p=malloc((n+1)*sizeof(P));int*L=malloc((n+1)*sizeof(int));double gap=1e9;
   for(long i=0;i<n;i++){double h=R*(1-pow(U(),1./D));p[i].t=U()<.5?h:-h;dir(d,(R-h)*pow(U(),1./d),p[i].x);double g=R-h-rad(p+i);if(g<gap)gap=g;}
   qsort(p,n,sizeof(P),cmp);int best=0;
   for(long i=0;i<n;i++){int m=0;for(long j=0;j<i;j++)if(L[j]>m&&prec(p+j,p+i))m=L[j];L[i]=m+1;if(m+1>best)best=m+1;}
   long nm=0;P*mx=malloc((n+1)*sizeof(P));for(long i=n-1;i>=0;i--){int ok=1;for(long j=0;j<nm;j++)if(prec(p+i,mx+j)){ok=0;break;}if(ok)mx[nm++]=p[i];}
   double S=NAN;
   if(V<=maxA){long W=(n+63)/64;uint64_t*F=calloc(n*W+1,8),*B=calloc(n*W+1,8);long k[4]={0};
    for(long i=0;i<n;i++)for(long j=i+1;j<n;j++)if(prec(p+i,p+j)){F[i*W+j/64]|=1ULL<<(j%64);B[j*W+i/64]|=1ULL<<(i%64);}
    for(long i=0;i<n;i++)for(long j=i+1;j<n;j++)if(F[i*W+j/64]>>(j%64)&1){int m=0;for(long w=i/64;w<=j/64&&m<4;w++)m+=__builtin_popcountll(F[i*W+w]&B[j*W+w]);if(m<4)k[m]++;}
    if(D==2)S=n-2.*k[0]+4.*k[1]-2.*k[2];
    if(D==3)S=n-2.*(k[0]-27./8*k[1]+9./4*k[2]);
    if(D==4)S=n-k[0]+9.*k[1]-16.*k[2]+8.*k[3];
    free(F);free(B);}
   printf("%ld %d %ld %.6g %.6g\n",n,best,nm,gap,S);free(p);free(L);free(mx);}
 }else{
  double t0=-2.2,t1=5,ri=R>6?R-6:0,ro=R+7;double V=ball(d)*(pow(ro,d)-pow(ri,d))*(t1-t0);
  for(int q=0;q<reps;q++){
   long n=poi(V);P*p=malloc((n+1)*sizeof(P));
   for(long i=0;i<n;i++){p[i].t=t0+(t1-t0)*U();dir(d,pow(pow(ri,d)+U()*(pow(ro,d)-pow(ri,d)),1./d),p[i].x);}
   qsort(p,n,sizeof(P),cmp);long z=0;while(z<n&&p[z].t<0)z++;
   long*X=malloc(n*8),*Y=malloc(n*8),nx=0,ny=0;double*r=malloc((n+1)*8);for(long i=0;i<n;i++)r[i]=rad(p+i);
   for(long i=z-1;i>=0;i--)if(r[i]+p[i].t<R&&r[i]>ri+1){int ok=1;for(long j=i+1;j<z&&ok;j++)if(prec(p+i,p+j))ok=0;if(ok)X[nx++]=i;}
   for(long j=z;j<n;j++)if(r[j]+p[j].t>R){int ok=1;for(long k=j-1;k>=z&&ok;k--)if(r[k]+p[k].t>R&&prec(p+k,p+j))ok=0;if(ok)Y[ny++]=j;}
   long cnt=0;for(long a=0;a<nx;a++)for(long b=0;b<ny;b++)if(prec(p+X[a],p+Y[b])){int ok=1;for(long k=X[a]+1;k<Y[b]&&ok;k++)if(prec(p+X[a],p+k)&&prec(p+k,p+Y[b]))ok=0;cnt+=ok;}
   printf("%ld\n",cnt);free(p);free(X);free(Y);free(r);}
 }}
