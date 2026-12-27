/* Referee's own 4D (variant 2: plane wave past data, optional local subtraction phi*(B1)) sprinkling + retarded evolution. Density 1 (unit = discreteness length).
 geom 0: element at origin, Poisson points in the diamond between (0,0) and (T,0).
 geom 1: Poisson points in past cone of (T,0) with t>0 (homogeneous start, mean solution phi=1 for all t).
 usage: sprinkle geom T seed tablefile outfile
 tablefile (text): nop; per op: a eps kind(0 = count, 1 = true volume) src(0 point,1 homog,2 gaussian bump); 
                   then table of 4000 numbers (count weights b~_n, or eps*w(v) on v=eps*V grid dv=0.01 up to 40); then 2000 numbers J(t/lk), dt=0.02*lk
*/
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nx(){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
static double U(){return (nx()>>11)*0x1.0p-53;}
typedef struct{double t,x,y,z;}P;
static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return d<0?-1:d>0;}
#define NT 4000
#define NJ 2000
typedef struct{double a,eps;int kind,src;double tab[NT],J[NJ],Ji[NJ],W[NJ],k;}Op;
int main(int c,char**v){
 int geom=atoi(v[1]);double T=atof(v[2]);uint64_t sd=atoll(v[3]);
 for(int i=0;i<4;i++){sd+=0x9e3779b97f4a7c15ULL;uint64_t z=sd;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;s[i]=z^(z>>31);}
 FILE*f=fopen(v[4],"r");int nop;if(fscanf(f,"%d",&nop)!=1)return 1;Op*op=calloc(nop,sizeof(Op));
 for(int o=0;o<nop;o++){if(fscanf(f,"%lf %lf %d %d",&op[o].a,&op[o].eps,&op[o].kind,&op[o].src)!=4)return 1;
  for(int i=0;i<NT;i++)if(fscanf(f,"%lf",&op[o].tab[i])!=1)return 1;for(int i=0;i<NJ;i++)if(fscanf(f,"%lf",&op[o].J[i])!=1)return 1;for(int i=0;i<NJ;i++)if(fscanf(f,"%lf",&op[o].Ji[i])!=1)return 1;for(int i=0;i<NJ;i++)if(fscanf(f,"%lf",&op[o].W[i])!=1)return 1;if(fscanf(f,"%lf",&op[o].k)!=1)return 1;}
 fclose(f);
 double R=geom?T:T/2, box=8*R*R*R*T;
 /* Poisson(box) candidates by normal approx is not exact; use exact exponential spacing in t */
 long cap=(long)(M_PI*pow(T,4)/(geom?3:24)*1.3+10000);P*p=malloc(cap*sizeof(P));long N=0;
 if(!geom)p[N++]=(P){0,0,0,0};
 double A=8*R*R*R,t=0;
 while(1){t-=log(1-U())/A;if(t>T)break;double x=R*(2*U()-1),y=R*(2*U()-1),z=R*(2*U()-1),r=sqrt(x*x+y*y+z*z);
  if(r>=T-t)continue;if(!geom&&r>=t)continue;if(N>=cap){fprintf(stderr,"cap\n");return 1;}p[N++]=(P){t,x,y,z};}
 long w=(N+63)/64;uint64_t*B=calloc(N*w,8);
 for(long i=0;i<N;i++)for(long j=0;j<i;j++){double d=p[i].t-p[j].t,x=p[i].x-p[j].x,y=p[i].y-p[j].y,z=p[i].z-p[j].z;
  if(d*d>x*x+y*y+z*z){B[i*w+(j>>6)]|=1ULL<<(j&63);B[j*w+(i>>6)]|=1ULL<<(i&63);}}
 double*phi=calloc(N*nop,8);double acc[32],one[32];
 for(long i=0;i<N;i++){
  for(int o=0;o<nop;o++)acc[o]=one[o]=0;
  uint64_t*bi=B+i*w;
  for(long wj=0;wj<=(i>>6)&&wj<w;wj++){uint64_t m=bi[wj];if(wj==(i>>6))m&=(1ULL<<(i&63))-1;
   while(m){long j=wj*64+__builtin_ctzll(m);m&=m-1;uint64_t*bj=B+j*w;long n=0,a=j>>6,b=i>>6;
    if(a==b){uint64_t q=bi[a]&bj[a];/* bits strictly between j and i */ q&=((1ULL<<(i&63))-1);q&=~((2ULL<<(j&63))-1);if((j&63)==63)q=0;n=__builtin_popcountll(q);}
    else{uint64_t q=bi[a]&bj[a];q&=(j&63)==63?0:~((2ULL<<(j&63))-1);n=__builtin_popcountll(q);
     for(long k=a+1;k<b;k++)n+=__builtin_popcountll(bi[k]&bj[k]);
     q=bi[b]&bj[b]&((1ULL<<(i&63))-1);n+=__builtin_popcountll(q);}
    double d=p[i].t-p[j].t,x=p[i].x-p[j].x,y=p[i].y-p[j].y,z=p[i].z-p[j].z,s2=d*d-x*x-y*y-z*z,V=M_PI/24*s2*s2;
    double*pj=phi+j*nop;
    for(int o=0;o<nop;o++){double W;if(op[o].kind==0)W=n<NT?op[o].tab[n]:0;else{double u=op[o].eps*V*100;long k=(long)u;W=k<NT-1?op[o].tab[k]+(u-k)*(op[o].tab[k+1]-op[o].tab[k]):0;}
     acc[o]+=W*pj[o];one[o]+=W;}
   }}
  for(int o=0;o<nop;o++){double lk=pow(op[o].eps,-.25),u=p[i].t/lk/.02;long k=(long)u;double q=u-k;
#define I(A) (k<NJ-1?A[k]+q*(A[k+1]-A[k]):0)
   double ph=op[o].k*p[i].x/lk,J=I(op[o].J)*cos(ph)-I(op[o].Ji)*sin(ph);
   double ae=op[o].a; if(op[o].src==1)ae-=one[o]-I(op[o].W);   /* src=1: subtract the local noise of B1 */
   phi[i*nop+o]=(J-acc[o])/ae;}
 }
 f=fopen(v[5],"wb");double hd[3]={(double)N,(double)nop,T};fwrite(hd,8,3,f);fwrite(p,sizeof(P),N,f);fwrite(phi,8,N*nop,f);fclose(f);
 return 0;}
