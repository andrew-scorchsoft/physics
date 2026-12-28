// q s1 s2 n : width of the class-1 strip above the horizon boundary at each s0
#include "bs.h"
int main(int c,char**v){double q=atof(v[1]),s1=atof(v[2]),s2=atof(v[3]);int n=atoi(v[4]);g=10*q;double tol=1e-11;
 for(int i=0;i<n;i++){double s0=s1*pow(s2/s1,(double)i/(n-1));
  // scan up for first non-H
  double lo=0,hi=0,w=1.0;for(;w<1e5;w*=1.002){int k=shoot(s0,w*10/g,1e-7,0,1e3).cls;if(k!=2){hi=w;break;}lo=w;}
  if(lo==0){printf("%.4f noH\n",s0);continue;}
  R a=lo*0.9999,b=hi*1.0001;for(int j=0;j<45;j++){R m=(a+b)/2;if(shoot(s0,m*10/g,tol,0,1e3).cls==2)a=m;else b=m;}
  R wH=b; // find largest delta with class 1 contiguous
  char st[40];int k=0;for(double d=1e-9;d<0.3;d*=3.1623){st[k++]="0-HX"[shoot(s0,wH*(1+(R)d)*10/g,tol,0,1e3).cls];}st[k]=0;
  printf("%.4f wH=%.8f %s\n",s0,(double)wH,st);}}
