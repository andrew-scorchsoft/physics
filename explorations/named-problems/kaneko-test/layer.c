/* Copy of q0031/solve/sprinkle.c with the source changed: phi=1 on all elements with t < layer (v[6]), as in Kaneko sec. 6.
   Element 0 (the tip) is kept in the count but is also in the layer. Raw t x y z phi... go to v[5].
   Retarded solve on one sprinkled causal interval. usage: sprinkle D N seed opsfile outprefix
   Element 0 = bottom tip, phi(0)=1. For x>0: a phi(x)+sum_{y<x} w(n(x,y)) phi(y)=0, forward substitution in time order.
   n(x,y)= number of elements strictly between (bitset popcount). Density 1.
   ops line: name eps a L b0..bL mode  (mode 0: weights w(n)=smeared layer sum; eps=1 is the sharp operator;
   mode 1: surrogate using the true volume V instead of n).
   Output per op and tau bin (tau = proper time from the tip): count, mean, rms, mean ln|phi|. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <immintrin.h>
typedef unsigned long long u64;
static u64 S[4]; static u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
static u64 nx(void){u64 r=rotl(S[1]*5,7)*9,t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rotl(S[3],45);return r;}
static double U(void){return (nx()>>11)*0x1p-53;}
typedef struct{double t,x,y,z;}P; static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return (d>0)-(d<0);}
typedef struct{char nm[32];double eps,a,b[32];int L,mode;double*w;double*phi;}Op;
int main(int c,char**v){ double LAY=atof(v[6]);
 int D=atoi(v[1]);double mean=atof(v[2]);u64 sd=atoll(v[3]);
 for(int i=0;i<4;i++){sd+=0x9e3779b97f4a7c15ULL;u64 z=sd;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;S[i]=z^(z>>31);}
 double CD=D==4?M_PI/24:0.5; double T=pow(mean/CD,1.0/D);
 double box=D==4?T*T*T*T:T*T; double mu=box; long M=(long)floor(mu+sqrt(mu)*sqrt(-2*log(1-U()))*cos(2*M_PI*U())+.5);
 P*p=malloc(sizeof(P)*(size_t)(mean*1.2+2000)); int N=1; p[0]=(P){0,0,0,0};
 for(long i=0;i<M;i++){P q={U()*T,(U()-.5)*T,0,0}; if(D==4){q.y=(U()-.5)*T;q.z=(U()-.5)*T;}
  double r=sqrt(q.x*q.x+q.y*q.y+q.z*q.z); if(r<q.t&&r<T-q.t)p[N++]=q;}
 qsort(p+1,N-1,sizeof(P),cmp);
 Op op[64];int no=0;FILE*f=fopen(v[4],"r");
 while(no<64&&fscanf(f,"%31s %lf %lf %d",op[no].nm,&op[no].eps,&op[no].a,&op[no].L)==4){Op*o=op+no;for(int i=0;i<=o->L;i++)if(fscanf(f,"%lf",o->b+i)!=1)return 1;if(fscanf(f,"%d",&o->mode)!=1)return 1;
  o->phi=calloc(N,8);o->w=calloc(N+1,8);double e=o->eps;
  for(int n=0;n<=N;n++){double s=0;for(int m=0;m<=o->L&&m<=n;m++){double lb=lgamma(n+1.)-lgamma(m+1.)-lgamma(n-m+1.)+m*log(e);if(e<1)lb+=(n-m)*log1p(-e);else if(n!=m)continue;s+=o->b[m]*exp(lb);}o->w[n]=e*s;}
  o->phi[0]=1;no++;}
 fclose(f);
 size_t W=(N+63)/64; W=(W+7)&~7ul; u64*past=aligned_alloc(64,8*W*N),*fut=aligned_alloc(64,8*W*N); memset(past,0,8*W*N);memset(fut,0,8*W*N);
 for(int i=0;i<N;i++){P q=p[i];for(int j=0;j<i;j++){double dt=q.t-p[j].t,dx=q.x-p[j].x,dy=q.y-p[j].y,dz=q.z-p[j].z;if(dt*dt>dx*dx+dy*dy+dz*dz){past[W*i+j/64]|=1ull<<(j%64);fut[W*j+i/64]|=1ull<<(i%64);}}}
 double *acc=malloc(8*no); double link=0;long npair=0; int anyV=0; for(int k=0;k<no;k++)anyV|=op[k].mode;
 for(int i=1;i<N;i++){if(p[i].t<LAY){for(int k=0;k<no;k++)op[k].phi[i]=1;continue;}u64*pi=past+W*i;for(int k=0;k<no;k++)acc[k]=0;
  size_t wi=i/64;
  for(size_t wj=0;wj<=wi;wj++){u64 m=pi[wj];while(m){int j=wj*64+__builtin_ctzll(m);m&=m-1;u64*fj=fut+W*j;long n=0;
    size_t a=wj&~7ul; __m512i s=_mm512_setzero_si512();
    for(;a<=wi;a+=8)s=_mm512_add_epi64(s,_mm512_popcnt_epi64(_mm512_and_si512(_mm512_load_si512(pi+a),_mm512_load_si512(fj+a))));
    n=_mm512_reduce_add_epi64(s); npair++; if(n==0)link++;
    double V=0; if(anyV){double dt=p[i].t-p[j].t,dx=p[i].x-p[j].x,dy=p[i].y-p[j].y,dz=p[i].z-p[j].z,s2=dt*dt-dx*dx-dy*dy-dz*dz;V=D==4?CD*s2*s2:CD*s2;}
    for(int k=0;k<no;k++){Op*o=op+k; if(!o->mode)acc[k]+=o->w[n]*o->phi[j]; else{double u=o->eps*V; if(u<60){double t=0,q=1;for(int mm=0;mm<=o->L;mm++){t+=o->b[mm]*q;q*=u/(mm+1);}acc[k]+=o->eps*t*exp(-u)*o->phi[j];}}}
  }}
  for(int k=0;k<no;k++)op[k].phi[i]=-acc[k]/op[k].a;}
 double db=D==4?1.0:T/40; int nb=(int)(T/db)+1;
 printf("# D %d N %d T %.4f seed %s related pairs %ld links %.0f\n",D,N,T,v[3],npair,link);
 for(int k=0;k<no;k++)for(int b=0;b<nb;b++){double s1=0,s2=0,sl=0;long ct=0;for(int i=1;i<N;i++){double tau=sqrt(p[i].t*p[i].t-p[i].x*p[i].x-p[i].y*p[i].y-p[i].z*p[i].z);if((int)(tau/db)!=b)continue;double h=op[k].phi[i];ct++;s1+=h;s2+=h*h;sl+=log(fabs(h)+1e-300);}
  if(ct)printf("%s %.4f %ld %.6e %.6e %.5f\n",op[k].nm,(b+.5)*db,ct,s1/ct,sqrt(s2/ct),sl/ct);}
 if(c>5){FILE*g=fopen(v[5],"w");for(int i=0;i<N;i++){fprintf(g,"%.6f %.6f %.6f %.6f",p[i].t,p[i].x,p[i].y,p[i].z);for(int k=0;k<no;k++)fprintf(g," %.8e",op[k].phi[i]);fprintf(g,"\n");}fclose(g);}
}
