#include "bs.h"
int main(int c,char**v){if(getenv("NODE"))NODE=atoi(getenv("NODE"));double q=atof(v[1]);double s0=atof(v[2]),w1=atof(v[3]),w2=atof(v[4]);int n=atoi(v[5]);g=10*q;int p=-1;double wp=0;
 for(int i=0;i<=n;i++){double w=w1*pow(w2/w1,(double)i/n);int k=shoot(s0,w*10/g,1e-10,0,1e3).cls;if(p>=0&&k!=p)printf("%c>%c %.8f %.8f\n","0-HX"[p],"0-HX"[k],wp,w);p=k;wp=w;}}
