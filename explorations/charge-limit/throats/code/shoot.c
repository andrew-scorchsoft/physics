// Quad-precision shooting (Gragg-Bulirsch-Stoer), proper-distance gauge. Method A.
// y=(R,P=R',k=alpha',E,B,phi,psi)
#include <quadmath.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef __float128 Q;
#define N 7
static Q m2,q2;
static void f(const Q*y,Q*d){Q R=y[0],P=y[1],k=y[2],E=y[3],B=y[4],p=y[5],s=y[6];Q PR=P/R,b=q2*B*B*p*p;
 d[0]=P; d[1]=k*P-2*R*(s*s+b); d[2]=3-2*m2*p*p+4*b-k*k+E*E-2*PR*k; d[3]=2*q2*B*p*p-2*PR*E; d[4]=E-k*B; d[5]=s; d[6]=-(k+2*PR)*s+(m2-q2*B*B)*p;}
static void mid(const Q*y,Q H,int n,Q*out){Q h=H/n,a[N],b[N],d[N],c;f(y,d);for(int i=0;i<N;i++){a[i]=y[i];b[i]=y[i]+h*d[i];}
 for(int j=1;j<n;j++){f(b,d);for(int i=0;i<N;i++){c=a[i]+2*h*d[i];a[i]=b[i];b[i]=c;}}
 f(b,d);for(int i=0;i<N;i++)out[i]=(a[i]+b[i]+h*d[i])/2;}
#define K 9
static Q step(const Q*y,Q H,Q*o){static Q T[K][K][N];for(int j=0;j<K;j++){int n=2*(j+1);mid(y,H,n,T[j][0]);for(int l=1;l<=j;l++){Q r=(Q)(j+1)/(Q)(j+1-l);r=r*r-1;for(int i=0;i<N;i++)T[j][l][i]=T[j][l-1][i]+(T[j][l-1][i]-T[j-1][l-1][i])/r;}}
 Q e=0;for(int i=0;i<N;i++){o[i]=T[K-1][K-1][i];Q w=fabsq(T[K-1][K-1][i]-T[K-1][K-2][i])/(1e-6Q*(i==5||i==6?fabsq(y[5])+fabsq(y[6]):1)+fabsq(o[i]));if(w>e)e=w;}return e;}
static Q TOL=1e-24Q;
static void start(Q p0,Q B0,Q e,Q*y){ // series: R=e+R3 e^3, etc
 Q b=q2*B0*B0*p0*p0; Q k1=(3-2*m2*p0*p0+4*b)/3, E1=2*q2*B0*p0*p0/3, p2=(m2-q2*B0*B0)*p0/6; Q R3=(k1-2*b)/6;
 y[0]=e+R3*e*e*e;y[1]=1+3*R3*e*e;y[2]=k1*e;y[3]=E1*e;y[4]=B0+(E1-k1*B0)*e*e/2;y[5]=p0+p2*e*e;y[6]=2*p2*e;}
// result: scalar class: +1 phi turns up, -1 node, 0 neither;  geometry info
typedef struct{int sc,geo;Q s,R,P,k,E,B,p,psi,Rmin;Q s_turn;Q c;}Res;
static Res run(Q p0,Q B0,Q smax,FILE*fp,int stopgeo){Q y[N],o[N];Q e=1e-8Q;start(p0,B0,e,y);Q s=e,H=1e-4Q;Res r;r.sc=0;r.geo=0;
 int cnt=0;Q bestP=1e30Q;r.s_turn=-1;
 while(s<smax&&cnt++<20000){Q er=step(y,H,o);if(!(er<TOL)){H*=(isnanq(er)?0.25Q:fmaxq(0.2Q,0.85Q*powq(TOL/er,1.0Q/17)));continue;}
  for(int i=0;i<N;i++)y[i]=o[i];s+=H;H*=fminq(2.5Q,0.85Q*powq(TOL/(er+1e-40Q),1.0Q/17));if(H>0.5Q)H=0.5Q;
  if(fp){fprintf(fp,"%.10g %.14g %.10g %.14g %.14g %.14g %.14g %.10g\n",(double)s,(double)y[0],(double)y[1],(double)y[2],(double)y[3],(double)y[4],(double)y[5],(double)y[6]);}
  if(r.geo==0){ if(y[1]<0){r.geo=-1;r.s_turn=s;} }
  if(y[5]<0){r.sc=-1;break;} if(y[6]>0){r.sc=1;break;}
  if(y[1]<bestP){bestP=y[1];} 
  if(r.geo==0&&y[1]>10*(bestP+1e-25Q)&&y[1]>1e-22Q&&y[2]*y[1]>4*y[0]*(y[6]*y[6]+q2*y[4]*y[4]*y[5]*y[5])&&s>1e-2Q&&(bestP<0.9Q)){r.geo=1;}
  if(stopgeo&&r.geo)break;
  if(y[0]<1e-3Q*0||y[0]>1e6Q||y[2]<-50)break;
 }
 r.s=s;r.R=y[0];r.P=y[1];r.k=y[2];r.E=y[3];r.B=y[4];r.p=y[5];r.psi=y[6];r.Rmin=bestP;
 Q b=q2*y[4]*y[4]*y[5]*y[5]; r.c=y[0]*y[0]*(2*m2*y[5]*y[5]-2*b-2*y[6]*y[6]-3+y[3]*y[3])+2*y[0]*y[1]*y[2]+y[1]*y[1]-1; return r;}
static Q g(Q x){return x;}
// inner bisection in B0. lo gives sc=+1 (too small), hi gives sc=-1
static int inner(Q p0,Q lo,Q hi,Q*B,int it){Res a=run(p0,lo,400,0,0),b=run(p0,hi,400,0,0);if(a.sc!=1||b.sc!=-1)return 0;
 for(int i=0;i<it;i++){Q c=(lo+hi)/2;if(c==lo||c==hi)break;Res r=run(p0,c,400,0,0);if(r.sc>=0)lo=c;else hi=c;}*B=(lo+hi)/2;return 1;}
#ifndef LIB
int main(int c,char**v){double De=atof(v[1]),x=atof(v[2]);Q D=strtoflt128(v[1],0),qq=strtoflt128(v[2],0)*D;m2=D*(D-3);q2=qq*qq;
 // scan: print class for grid of phi0; for each, scan B0 upward to find first node threshold (ground state)
 TOL=1e-20Q; double p1=atof(v[3]),p2=atof(v[4]);int n=atoi(v[5]);int it=atoi(v[6]);
 for(int j=0;j<n;j++){Q p0=p1*pow(p2/p1,j/(double)(n>1?n-1:1));
  Q lo=0,B;int prev=0;Q pb=0;int found=0;
  for(int i=0;i<=60&&!found;i++){Q b0=(0.2+0.05*i)/(double)x;Res r=run(p0,b0,200,0,0);
    if(r.sc==-1&&prev==1){found=1; Q l=pb,h=b0;for(int t=0;t<it;t++){Q m=(l+h)/2;Res r2=run(p0,m,200,0,0);if(r2.sc==-1)h=m;else l=m;}B=(l+h)/2;}
    prev=r.sc;pb=b0;}
  if(!found){printf("phi0=%.5g none\n",(double)p0);continue;}
  Res r=run(p0,B,200,0,1);printf("phi0=%.6g qB0/D=%.12g geo=%d s=%.4g R=%.8g P=%.3g k=%.5g B=%.5g phi=%.3g Pmin=%.3g c=%.2g\n",(double)p0,(double)(B*qq/D),r.geo,(double)r.s,(double)r.R,(double)r.P,(double)r.k,(double)r.B,(double)r.p,(double)r.Rmin,(double)r.c);fflush(stdout);}
}
#endif
