/* Empty curved space: single intervals of a vacuum plane wave with constant tide k^2 diag(1,-1), one ray of affine length 1.
   Exact causal order from the world function. usage: vacuum n reps seed k ; output as intervals.c */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned long long s;static double U(){unsigned long long z=(s+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return ((z^(z>>31))>>11)*0x1p-53;}
static double bin(double a,int k){double f=1;for(int i=0;i<k;i++)f*=(a-i)/(i+1);return f;}
static double Be(double a,double b){return exp(lgamma(a)+lgamma(b)-lgamma(a+b));}
#define NQ 9
static const int J[NQ][2]={{1,0},{2,0},{3,0},{4,0},{5,0},{1,1},{2,1},{2,2},{3,2}};
int main(int c,char**v){int n=atoi(v[1]);long R=atol(v[2]);s=atoll(v[3])*0xD1342543DE82EF95ULL+7;double K=atof(v[4]);
 double*L=malloc(8*n),*u=malloc(8*n),*X=malloc(8*n),*Y=malloc(8*n);int*d=malloc(4*n),*D=malloc(4*n);double nz[NQ],m[NQ][NQ]={{0}},m1[NQ]={0};
 for(int q=0;q<NQ;q++){int j=J[q][0],k=J[q][1];nz[q]=1/(n*bin(n-1,j)*bin(n-1-j,k)*12*Be(2+2*j,2+2*k)*Be(2*j+1,2*k+1)/(2*j+2*k+2));}
 double mx=0;for(int i=1;i<2000;i++){double w=i/2000.,f=1/sqrt(K*K*(1/tan(K*w)+1/tan(K*(1-w)))*(1/tanh(K*w)+1/tanh(K*(1-w))));if(f>mx)mx=f;}mx*=1.0001;
 for(long e=0;e<R;e++){for(int i=0;i<n;){double w=U(),a=K/tan(K*w),b=K/tan(K*(1-w)),h=K/tanh(K*w),g=K/tanh(K*(1-w));if(U()*mx>1/sqrt((a+b)*(h+g)))continue;
   double q=1-sqrt(U()),ph=2*M_PI*U();double x=sqrt(q/(a+b))*cos(ph),y=sqrt(q/(h+g))*sin(ph);L[i]=w;X[i]=x;Y[i]=y;u[i]=a*x*x+h*y*y+U()*(1-q);i++;} /* u stands for 2u */
  for(int i=0;i<n;i++)d[i]=D[i]=0;
  for(int i=0;i<n;i++)for(int k=0;k<n;k++){double t=L[k]-L[i];if(t<=0)continue;double sn=sin(K*t),cs=cos(K*t),sh=sinh(K*t),ch=cosh(K*t);
    if(u[k]-u[i]>K/sn*((X[i]*X[i]+X[k]*X[k])*cs-2*X[i]*X[k])+K/sh*((Y[i]*Y[i]+Y[k]*Y[k])*ch-2*Y[i]*Y[k])){d[k]++;D[i]++;}}
  double q[NQ];for(int p=0;p<NQ;p++){double z=0;int j=J[p][0],k=J[p][1];for(int i=0;i<n;i++)z+=bin(d[i],j)*bin(D[i],k)+bin(D[i],j)*bin(d[i],k);q[p]=.5*z*nz[p]-1;m1[p]+=q[p];}
  for(int a=0;a<NQ;a++)for(int b=0;b<NQ;b++)m[a][b]+=q[a]*q[b];}
 for(int a=0;a<NQ;a++)printf("%.10g ",m1[a]/R);printf("\n");for(int a=0;a<NQ;a++){for(int b=0;b<NQ;b++)printf("%.10g ",(m[a][b]/R-m1[a]*m1[b]/R/R)/R);printf("\n");}}
