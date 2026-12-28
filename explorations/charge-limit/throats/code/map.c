#include "shootd_lib.c"
int main(int c,char**v){double D=atof(v[1]),x=atof(v[2]);m2=D*(D-3);q2=x*x*D*D;TOL=1e-11;double a=atof(v[3]),b=atof(v[4]);int n=atoi(v[5]);double u0=atof(v[6]),u1=atof(v[7]);int M=110;
 printf("rows phi0, cols qB0/D from %g to %g\n",u0,u1);
 for(int j=0;j<n;j++){double p0=a+(b-a)*j/(n-1);printf("%8.4f ",p0);for(int i=0;i<=M;i++){double u=u0+(u1-u0)*i/M;Res r=run(p0,u/x,100,0,0);char ch=r.sc>0?(r.geo<0?'P':'+'):r.sc<0?(r.geo<0?'N':'-'):(r.geo<0?'c':'0');putchar(ch);}puts("");}}

