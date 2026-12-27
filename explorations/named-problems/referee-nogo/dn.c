// E D^m phi(x), m=1,2, zig-zag boosted steps, by adding fixed points to common 2D sprinklings (smeared 2D operator).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned long long s[2]={12345,678910111213ULL};
static double rnd(){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b)>>11)*0x1p-53;}
typedef struct{double u,w;}P; static int cmp(const void*a,const void*b){double x=((P*)a)->u,y=((P*)b)->u;return (x>y)-(x<y);}
static double Un[5000];
static double phi(P*p,int m){static double ph[5000];ph[0]=1;for(int j=1;j<m;j++){double t=0; // naive counting, small m
   static double st[5000];int c=0; // go i downward, count dominated points via insertion into sorted list
   for(int i=j-1;i>=0;i--)if(p[i].w<p[j].w){int a=0,b=c;while(a<b){int q=(a+b)/2;if(st[q]>p[i].w)b=q;else a=q+1;}
     int n=c-a;t+=Un[n]*ph[i];for(int k=c;k>a;k--)st[k]=st[k-1];st[a]=p[i].w;c++;}
   ph[j]=t;}return ph[m-1];}
int main(int c,char**v){double k=atof(v[1]),t=atof(v[2]);int R=atoi(v[3]);
 for(int n=0;n<5000;n++)Un[n]=2*k*pow(1-k,n)*(1-2*k*n/(1-k)+k*k*n*(double)(n-1)/2/(1-k)/(1-k));
 for(int i=0;i<99;i++)rnd();
 double a=sqrt(t); // each step has u*w=t in element units
 for(int M=1;M<=2;M++)for(double g=0;g<=6;g+=1){double e=exp(g/2);P z[4]={{0,0}};for(int i=1;i<=M+1;i++){z[i].u=z[i-1].u+a*(i%2?e:1/e);z[i].w=z[i-1].w+a*(i%2?1/e:e);}
  double A=z[M+1].u,B=z[M+1].w,V=A*B;if(V>1500)continue;double s1=0,s2=0;int RR=R*(M==1&&V<200?4:1);
  for(int r=0;r<RR;r++){double L=0;int n=-1;while(L<V){L-=log(1-rnd());n++;}
   static P q[5000],b[5000];for(int i=0;i<n;i++)q[i]=(P){A*rnd(),B*rnd()};
   double d=0;for(int S=0;S<1<<M;S++){int m=0;b[m++]=z[0];for(int i=0;i<n;i++)b[m++]=q[i];int sg=1;for(int i=0;i<M;i++){if(S>>i&1)b[m++]=z[i+1];else sg=-sg;}b[m++]=z[M+1];qsort(b,m,sizeof(P),cmp);d+=sg*phi(b,m);}
   s1+=d;s2+=d*d;}
  s1/=RR;s2/=RR;printf("m=%d gap %.0f V=%.0f  E D^m phi = %.5f +- %.5f\n",M,g,V,s1,sqrt((s2-s1*s1)/RR));fflush(stdout);}
}
