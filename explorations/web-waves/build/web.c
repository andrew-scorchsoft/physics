/* The rules on a sprinkled web, with nothing taken from the geometry except which points come before which.
   Observer y at the origin; t = look-back conformal time. Points: Poisson, density rho a(t)^4, in the shell 0 < t^2-r^2 < S2 of
   the past cone (every point between x and y has a smaller s^2, so the shell holds whole intervals).
   For each x: find every web point between x and y, count n; if n=0 it is a link; if N0<=n<8*N0 count, for each point z between,
   d- (points below it) and d+ (points above it) and form the unbiased tree averages q_jk.
   Output, for each bin of t: number of links, then for 3 count windows [N0,2N0),[2N0,4N0),[4N0,8N0): sums over x of 1, q_jk.
   usage: web seed rho S2 T nbin N0 [table of a on stdin: 4001 values, t=0..T] ; no table (first number < 0) means flat */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static unsigned long long s;static double U(){unsigned long long z=(s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return ((z^(z>>31))>>11)*0x1p-53;}
typedef struct{double t,x,y,z,r;}P;static int cmp(const void*a,const void*b){double d=((P*)a)->t-((P*)b)->t;return d<0?-1:d>0;}
static double bin(double a,int k){double f=1;for(int i=0;i<k;i++)f*=(a-i)/(i+1);return f;}
static double Be(double a,double b){return exp(lgamma(a)+lgamma(b)-lgamma(a+b));}
#define NQ 9
static const int J[NQ][2]={{1,0},{2,0},{3,0},{4,0},{5,0},{1,1},{2,1},{2,2},{3,2}};
enum{NL=64};
int main(int c,char**v){s=atoll(v[1])*0xD1342543DE82EF95ULL+99;for(int i=0;i<50;i++)U();
 double rho=atof(v[2]),S2=atof(v[3]),T=atof(v[4]);int nb=atoi(v[5]),N0=atoi(v[6]),NM=8*N0;
 static double tb[4001];int flat=1;double q0;if(scanf("%lf",&q0)==1&&q0>0){flat=0;tb[0]=q0;for(int i=1;i<=4000;i++)if(scanf("%lf",&tb[i])!=1)return 1;}
 double mean=rho*M_PI*S2*T*T;long N=(long)(mean+sqrt(mean)*sqrt(-2*log(1-U()))*cos(2*M_PI*U())+.5);
 long n=0,cap=N/2+1000;P*p=malloc(sizeof(P)*cap);
 for(long i=0;i<N;i++){double t=T*sqrt(U()),s2=S2*U(),u1=U(),u2=U(),ph=2*M_PI*U();if(s2>=t*t)continue;double r=sqrt(t*t-s2),a=1;
  if(!flat){double q=t/T*4000;int k=(int)q;if(k>3999)k=3999;a=tb[k]+(q-k)*(tb[k+1]-tb[k]);}
  if(u1>=(r/t)*a*a*a*a)continue;double ct=2*u2-1,st=sqrt(1-ct*ct);if(n==cap){cap*=2;p=realloc(p,sizeof(P)*cap);}p[n++]=(P){t,r*st*cos(ph),r*st*sin(ph),r*ct,r};}
 qsort(p,n,sizeof(P),cmp);
 /* cells: layer of r, then a cubic grid of the unit vector, spacing set by the widest interval there */
 int G[NL];long off[NL+1];off[0]=0;for(int l=0;l<NL;l++){double r=(l+.5)*T/NL;double h=.7*sqrt(S2)/r;if(h<.02)h=.02;if(h>2)h=2;G[l]=(int)ceil(2/h);off[l+1]=off[l]+(long)G[l]*G[l]*G[l];}
 long nc=off[NL];int*st=calloc(nc+1,sizeof(int)),*id=malloc(sizeof(int)*(n+1)),*cell=malloc(sizeof(int)*(n+1));
 for(long i=0;i<n;i++){int l=(int)(p[i].r/T*NL);if(l>=NL)l=NL-1;int g=G[l];int a[3];double q[3]={p[i].x,p[i].y,p[i].z};for(int k=0;k<3;k++){a[k]=(int)((q[k]/p[i].r+1)/2*g);if(a[k]>=g)a[k]=g-1;if(a[k]<0)a[k]=0;}
  cell[i]=off[l]+((long)a[0]*g+a[1])*g+a[2];st[cell[i]+1]++;}
 for(long i=0;i<nc;i++)st[i+1]+=st[i];{int*w=malloc(sizeof(int)*(nc+1));memcpy(w,st,sizeof(int)*(nc+1));for(long i=0;i<n;i++)id[w[cell[i]]++]=i;free(w);}
 double*o=calloc((size_t)nb*(1+3*(NQ+1)),sizeof(double));int buf[1<<14];static double X[1<<14],Y[1<<14],Z[1<<14],TT[1<<14];static int dm[1<<14],dp[1<<14];
 double *nz=malloc(sizeof(double)*NM*NQ),*B1=malloc(sizeof(double)*(NM+1)*6);
 for(int m=0;m<=NM;m++)for(int k=0;k<6;k++)B1[6*m+k]=bin(m,k);
 for(int m=N0;m<NM;m++)for(int q=0;q<NQ;q++){int j=J[q][0],k=J[q][1];nz[m*NQ+q]=1/(m*bin(m-1,j)*bin(m-1-j,k)*12*Be(2+2*j,2+2*k)*Be(2*j+1,2*k+1)/(2*j+2*k+2));}
 double smax=0;long lost=0;
 for(long i=0;i<n;i++){P q=p[i];int m=0;double un=q.t-q.r,sm=q.t+q.r;int L1=(int)(sm/2/T*NL);if(L1>=NL)L1=NL-1;
  for(int l=L1;l>=0&&m<NM;l--){int g=G[l];double lo=l*T/NL;double th=4;if(l>0){double f=sm-2*lo;if(f<=0)continue;th=sqrt(un*f/(q.r*lo));}
   int a0[3],a1[3];double u[3]={q.x/q.r,q.y/q.r,q.z/q.r};for(int k=0;k<3;k++){a0[k]=(int)floor((u[k]-th+1)/2*g);a1[k]=(int)floor((u[k]+th+1)/2*g);if(a0[k]<0)a0[k]=0;if(a1[k]>=g)a1[k]=g-1;}
   for(int a=a0[0];a<=a1[0]&&m<NM;a++)for(int b=a0[1];b<=a1[1]&&m<NM;b++){long c0=off[l]+((long)a*g+b)*g;for(int e=st[c0+a0[2]];e<st[c0+a1[2]+1];e++){P*w=p+id[e];double dt=q.t-w->t;if(dt<=0)continue;double dx=q.x-w->x,dy=q.y-w->y,dz=q.z-w->z;if(dt*dt>dx*dx+dy*dy+dz*dz){buf[m++]=id[e];if(m>=NM)break;}}}}
  int b=(int)(q.t/T*nb);if(b>=nb)b=nb-1;double*O=o+b*(1+3*(NQ+1));
  if(m==0){O[0]++;continue;}
  if(m<N0||m>=NM)continue;double s2=q.t*q.t-q.r*q.r;if(s2>smax)smax=s2;if(s2>.97*S2)lost++;
  for(int k=0;k<m;k++){P*w=p+buf[k];X[k]=w->x;Y[k]=w->y;Z[k]=w->z;TT[k]=w->t;dm[k]=dp[k]=0;}
  for(int k=0;k<m;k++){int up=0,dn=0;double x=X[k],y=Y[k],z=Z[k],t=TT[k];
   for(int h=0;h<m;h++){double dt=TT[h]-t,dx=X[h]-x,dy=Y[h]-y,dz=Z[h]-z;int rel=dt*dt>dx*dx+dy*dy+dz*dz;up+=rel&(dt>0);dn+=rel&(dt<0);}dm[k]=up;dp[k]=dn;}
  double*W=O+1+(m>=4*N0?2:m>=2*N0?1:0)*(NQ+1);W[0]++;
  for(int e=0;e<NQ;e++){double u=0;int j=J[e][0],k=J[e][1];for(int h=0;h<m;h++)u+=B1[6*dm[h]+j]*B1[6*dp[h]+k]+B1[6*dp[h]+j]*B1[6*dm[h]+k];W[1+e]+=.5*u*nz[m*NQ+e];}}
 fprintf(stderr,"points %ld s2max/S2 %.3f near edge %ld\n",n,smax/S2,lost);
 for(int i=0;i<nb;i++){for(int j=0;j<1+3*(NQ+1);j++)printf("%.8g ",o[i*(1+3*(NQ+1))+j]);printf("\n");}}
