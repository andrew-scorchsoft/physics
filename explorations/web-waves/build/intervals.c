/* Second method. Sprinkle single intervals of an expanding universe (a from a table, w=0 at x, 1 at y), exact causal order.
   Finite thickness: x and y joined by dt=1, r=sqrt(1-S): S=s^2/dt^2. S=0 means the limit S->0 (boosted).
   Coordinates: point z has u,v,X with interval -du dv + X^2; x=(0,0), y=(S,1) in (u,v) with v ~ conformal time in the limit.
   In a frame: t = (v*V1+u)/... for finite S: k=(1+r)/2 -> v'=v*(1+r), u'=u*(1-r)/S; t=(v'+u')/2 ; so t(z)=(v(1+r)+u(1-r)/S)/2.
   usage: iv n reps seed S ; table of a (4001) on stdin; prints mean and sd-of-mean of each q_jk given n, and means of products via rule weights in args */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned long long s;static double U(){unsigned long long z=(s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return ((z^(z>>31))>>11)*0x1p-53;}
static double bin(double a,int k){double f=1;for(int i=0;i<k;i++)f*=(a-i)/(i+1);return f;}
static double Be(double a,double b){return exp(lgamma(a)+lgamma(b)-lgamma(a+b));}
#define NQ 9
static const int J[NQ][2]={{1,0},{2,0},{3,0},{4,0},{5,0},{1,1},{2,1},{2,2},{3,2}};
int main(int c,char**v){int n=atoi(v[1]);long R=atol(v[2]);s=atoll(v[3])*0xD1342543DE82EF95ULL+7;double S=atof(v[4]);static double tb[4001];double mx=0;for(int i=0;i<=4000;i++){if(scanf("%lf",&tb[i])!=1)return 1;tb[i]*=tb[i];tb[i]*=tb[i];if(tb[i]>mx)mx=tb[i];}
 double r=sqrt(1-S),*u=malloc(8*n),*V=malloc(8*n),*X=malloc(8*n),*Y=malloc(8*n);int*d=malloc(4*n),*D=malloc(4*n);double nz[NQ],m[NQ][NQ]={{0}},m1[NQ]={0};
 for(int q=0;q<NQ;q++){int j=J[q][0],k=J[q][1];nz[q]=1/(n*bin(n-1,j)*bin(n-1-j,k)*12*Be(2+2*j,2+2*k)*Be(2*j+1,2*k+1)/(2*j+2*k+2));}
 for(long e=0;e<R;e++){for(int i=0;i<n;){double w=U(),h=U(),q=U()*.25;if(q>=w*h||q>=(1-w)*(1-h))continue; /* |X|^2/S=q uniform in area */
   double t=S>0?(w*(1+r)+h*(1-r))/2:w;double g=t*4000;int k=(int)g;if(k>3999)k=3999;if(U()*mx>tb[k]+(g-k)*(tb[k+1]-tb[k]))continue;double ph=2*M_PI*U();u[i]=h;V[i]=w;X[i]=sqrt(q)*cos(ph);Y[i]=sqrt(q)*sin(ph);i++;}
  for(int i=0;i<n;i++){int a=0,b=0;double ui=u[i],vi=V[i],xi=X[i],yi=Y[i];for(int k=0;k<n;k++){double du=u[k]-ui,dv=V[k]-vi,dx=X[k]-xi,dy=Y[k]-yi;int rel=du*dv>dx*dx+dy*dy;a+=rel&(dv<0);b+=rel&(dv>0);}d[i]=a;D[i]=b;}
  double q[NQ];for(int p=0;p<NQ;p++){double z=0;int j=J[p][0],k=J[p][1];for(int i=0;i<n;i++)z+=bin(d[i],j)*bin(D[i],k)+bin(D[i],j)*bin(d[i],k);q[p]=.5*z*nz[p]-1;m1[p]+=q[p];}
  for(int a=0;a<NQ;a++)for(int b=0;b<NQ;b++)m[a][b]+=q[a]*q[b];}
 for(int a=0;a<NQ;a++)printf("%.10g ",m1[a]/R);printf("\n");for(int a=0;a<NQ;a++){for(int b=0;b<NQ;b++)printf("%.10g ",(m[a][b]/R-m1[a]*m1[b]/R/R)/R);printf("\n");}}
