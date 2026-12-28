// thin FRW interval with exactly n points: means of each q_jk and of F/N, against the exact values. blind-qcheck file.tab D n N seed
#define main main0
#include "blind-mc.c"
#undef main
int main(int c,char**v){FILE*f=fopen(v[1],"r");if(fscanf(f,"%d %lf %lf",&nt,&e0,&e1)!=3)return 1;for(int i=0;i<nt;i++)if(fscanf(f,"%lf",tab+i)!=1)return 1;
 double D=atof(v[2]);int n=atoi(v[3]);long N=atol(v[4]);seed(atol(v[5]));
 for(int a=0;a<4;a++){int j=J[a],k=Kk[a];M[a]=6*exp(lgamma(2*j+2)+lgamma(2*k+2)-lgamma(2*j+2*k+4)+lgamma(2*j+1)+lgamma(2*k+1)-lgamma(2*j+2*k+2))/(j+k+1);}
 double s1[5]={0},s2[5]={0};for(long it=0;it<N;it++){for(int i=0;i<n;){double P,Q,h;do{P=U();Q=U();h=U()*.25;}while(h>fmin(P*Q,(1-P)*(1-Q)));double a=af(-D+P*D);if(U()>a*a*a*a)continue;double ph=2*M_PI*U();p[i]=P;q[i]=Q;X[i]=sqrt(h)*cos(ph);Y[i]=sqrt(h)*sin(ph);dm[i]=dp[i]=0;i++;}
  for(int i=0;i<n;i++)for(int j=0;j<i;j++){int a=i,b=j;if(p[a]>p[b]){a=j;b=i;}double x=X[b]-X[a],y=Y[b]-Y[a];if((q[b]-q[a])*(p[b]-p[a])>x*x+y*y){dp[a]++;dm[b]++;}}
  double o[5];o[4]=F(n);for(int a=0;a<4;a++){int j=J[a],k=Kk[a];double S=0;for(int i=0;i<n;i++)S+=(bin(dm[i],j)*bin(dp[i],k)+bin(dm[i],k)*bin(dp[i],j))/2;o[a]=S/n/flatq(n,a);}
  for(int a=0;a<5;a++){s1[a]+=o[a];s2[a]+=o[a]*o[a];}}
 const char*nm[]={"q10","q20","q30","q22","F/N"};for(int a=0;a<5;a++){double m=s1[a]/N;printf("%s %.5f +- %.5f (sd %.3f)  ",nm[a],m,sqrt((s2[a]/N-m*m)/N),sqrt(s2[a]/N-m*m));}printf("\n");}
