// jets: variables 0=phi0,1=B0 (or free),2=E=e^2 (or k). second order.
#include <cstdio>
#include <cmath>
#include <cstdlib>
#include <vector>
#include <string>
#include <functional>
#include "dop.h"
using namespace std; typedef long double D;
struct J{D c[10];};// v,g0,g1,g2,h00,h01,h02,h11,h12,h22 (true second derivs)
static const int I1[6]={0,0,0,1,1,2},I2[6]={0,1,2,1,2,2};
J K(D a){J r;for(int i=0;i<10;i++)r.c[i]=0;r.c[0]=a;return r;}
J var(D a,int i){J r=K(a);r.c[1+i]=1;return r;}
J operator+(const J&a,const J&b){J r;for(int i=0;i<10;i++)r.c[i]=a.c[i]+b.c[i];return r;}
J operator-(const J&a,const J&b){J r;for(int i=0;i<10;i++)r.c[i]=a.c[i]-b.c[i];return r;}
J operator*(D a,const J&b){J r;for(int i=0;i<10;i++)r.c[i]=a*b.c[i];return r;}
J operator*(const J&a,const J&b){J r;r.c[0]=a.c[0]*b.c[0];for(int i=1;i<4;i++)r.c[i]=a.c[0]*b.c[i]+a.c[i]*b.c[0];
 for(int k=0;k<6;k++){int i=I1[k]+1,j=I2[k]+1;r.c[4+k]=a.c[0]*b.c[4+k]+a.c[4+k]*b.c[0]+a.c[i]*b.c[j]+a.c[j]*b.c[i];}return r;}
J fn(const J&a,D f,D f1,D f2){J r;r.c[0]=f;for(int i=1;i<4;i++)r.c[i]=f1*a.c[i];
 for(int k=0;k<6;k++)r.c[4+k]=f1*a.c[4+k]+f2*a.c[I1[k]+1]*a.c[I2[k]+1];return r;}
J inv(const J&a){D x=1/a.c[0];return fn(a,x,-x*x,2*x*x*x);}
J operator/(const J&a,const J&b){return a*inv(b);}
J powi(const J&a,int n){J r=K(1);for(int i=0;i<n;i++)r=r*a;return r;}
typedef vector<J> V;
int d; D Del,m2; int mode; // 0 full, 1 reduced
J Epar;
void rhs(D r,const V&y,V&f){
 if(mode==0){ // y: phi, P=phi', B, Q=B', M, S
  const J&p=y[0],&P=y[1],&B=y[2],&Q=y[3],&M=y[4],&S=y[5];
  D rd=powl(r,d-2);
  J g=K(1+r*r)-(1/rd)*M, gi=inv(g),S2=S*S,p2=p*p;
  J a=B*B*p2*S2*gi;                    // e^2A^2phi^2 S^2/g
  J rho=0.5L*(S2*Q*Q/Epar)+g*P*P+a+m2*p2;
  J Mp=(2*rd*r/(d-1))*rho;
  J chi=(-2*r/(d-1))*(P*P+a*gi);
  J gp=K(2*r)-(1/rd)*Mp+((d-2)/(rd*r))*M;
  f[0]=P;
  f[1]=(-(D)(d-1)/r)*P-(gp*gi-chi)*P-(B*B*S2*gi-K(m2))*gi*p;
  f[2]=Q; f[3]=(-(D)(d-1)/r)*Q-chi*Q+2*(Epar*p2*B*gi);
  f[4]=Mp; f[5]=S*chi;
 } else { // y: Phi,Phi',U,U',L,L' ; Epar=k ; s=d-2
  const J&p=y[0],&P=y[1],&U=y[2],&W=y[3],&L=y[4],&T=y[5]; D q=-(D)(d-1)/r; J p2=p*p;
  J a1,a2,a3; // U^{2/s-1},U^{2/s},U^{(s+2)/s}
  if(d==3){a1=U;a2=U*U;a3=a2*U;} else {a1=K(1);a2=U;a3=U*U;}
  D s=d-2;
  f[0]=P; f[1]=q*P-(Epar*a2+L*a3)*p;
  f[2]=W; f[3]=q*W-p2*a3;
  f[4]=T; f[5]=q*T-(2.0L*d)*a1-(2/s)*(Epar*p2*a1)-((s+2)/s)*(L*p2*a2);
 }
}
int nodes; bool fail;
// integrate from r0 to R, returns state
V integ(V y,D r0,D R,D tol,FILE*out=0){
 int n=y.size(); vector<V> k(13,V(n)); D r=r0,h=r0*0.5; V yt(n),yn(n); rhs(r,y,k[0]); nodes=0; fail=false; int steps=0;
 while(r<R){ if(r+h>R)h=R-r;
  for(int s=1;s<12;s++){ for(int i=0;i<n;i++){J a=y[i];for(int j=0;j<s;j++)if(A[s][j]!=0)a=a+(h*A[s][j])*k[j][i];yt[i]=a;} rhs(r+C[s]*h,yt,k[s]); }
  for(int i=0;i<n;i++){J a=y[i];for(int j=0;j<12;j++)if(Bc[j]!=0)a=a+(h*Bc[j])*k[j][i];yn[i]=a;}
  rhs(r+h,yn,k[12]);
  D e5=0,e3=0; for(int i=0;i<n;i++)for(int c=0;c<4;c++){D a=0,b=0;for(int j=0;j<13;j++){a+=E5[j]*k[j][i].c[c];b+=E3[j]*k[j][i].c[c];}
    D sc=0; for(int q=0;q<1;q++)sc=1e-3L+fabsl(y[i].c[c])+fabsl(yn[i].c[c])+ fabsl(h*k[0][i].c[c]); sc*=tol; e5+=a*a/sc/sc;e3+=b*b/sc/sc;}
  D den=e5+0.01L*e3; D err= den>0? fabsl(h)*e5/sqrtl(den*n*4):0;
  if(!(err==err)||isinf(err)){h*=0.2;if(++steps>200000||h<1e-12*r){fail=true;return y;}continue;}
  if(err<1){ if(y[0].c[0]*yn[0].c[0]<0)nodes++; r+=h; y=yn; k[0]=k[12]; 
    if(out)fprintf(out,"%.10Lg %.10Lg %.10Lg %.10Lg %.10Lg %.10Lg %.10Lg\n",r,y[0].c[0],y[1].c[0],y[2].c[0],y[3].c[0],y[4].c[0],y[5].c[0]);
    if(fabsl(y[0].c[0])>1e8L*0+1e30L){fail=true;return y;}
    if(mode==0){D g=1+r*r-y[4].c[0]/powl(r,d-2);if(g<1e-9){fail=true;return y;}} else if(y[2].c[0]<=0){fail=true;return y;}
    h*=fminl(4.0L,0.9L*powl(err+1e-30L,-1.0L/8)); }
  else h*=fmaxl(0.2L,0.9L*powl(err,-1.0L/8));
  if(++steps>200000){fail=true;return y;}
 } return y;}
D TOL=1e-14L,R0=1e-3L,RM=0;
V start(D p0,D b0,D E,D r0){
 J p=var(p0,0),b=var(b0,1);Epar=var(E,2);V y(6);D r2=r0*r0;
 if(mode==0){ // B0=b (chi(0)=0)
  J p2=(1.0L/(2*d))*((K(m2)-b*b)*p), b2=(1.0L/d)*(Epar*p*p*b);
  J M0=(2.0L/(d*(d-1)))*(p*p*(b*b+K(m2)));
  y[0]=p+r2*p2; y[1]=(2*r0)*p2; y[2]=b+r2*b2; y[3]=(2*r0)*b2; y[4]=powl(r0,d)*M0; y[5]=K(1)-(r2/(d-1))*(p*p*b*b);
 } else { // reduced: U(0)=1 by scaling; p0=Phi(0), b0=L(0)
  D s=d-2; J p2=(-1.0L/(2*d))*((Epar+b)*p), u2=(-1.0L/(2*d))*(p*p), l2=(-1.0L/(2*d))*(K(2.0L*d)+(2/s)*(Epar*p*p)+((s+2)/s)*(b*p*p));
  y[0]=p+r2*p2;y[1]=(2*r0)*p2;y[2]=K(1)+r2*u2;y[3]=(2*r0)*u2;y[4]=b+r2*l2;y[5]=(2*r0)*l2;
 }
 return y;}

D Rend; 
J Fval(D p0,D b0,D E,bool&ok){ V y=start(p0,b0,E,R0); y=integ(y,R0,Rend,TOL); ok=!fail; 
 if(mode==0) return Rend*y[1]+Del*y[0];
 D s=d-2; D kap=sqrtl(fabsl(Epar.c[0]*powl(y[2].c[0],2/s)+y[4].c[0]*powl(y[2].c[0],(s+2)/s))); return y[1]+kap*y[0]; }
void setup(int md,int dd,D De){mode=md;d=dd;Del=De;m2=De*(De-dd); if(mode==0){Rend=powl(10.0L,16.0L/(2*De-d+2)); if(Rend<1.6L)Rend=1.6L; if(Rend>1e5L)Rend=1e5L; R0=1e-3L/sqrtl(1+De/4);} else {Rend=7;R0=1e-3L;}}
int solve3(D M[3][3],D b[3],D x[3]){D a[3][4];for(int i=0;i<3;i++){for(int j=0;j<3;j++)a[i][j]=M[i][j];a[i][3]=b[i];}
 for(int c=0;c<3;c++){int p=c;for(int i=c;i<3;i++)if(fabsl(a[i][c])>fabsl(a[p][c]))p=i;for(int j=0;j<4;j++)swap(a[c][j],a[p][j]);
  for(int i=0;i<3;i++)if(i!=c){D f=a[i][c]/a[c][c];for(int j=c;j<4;j++)a[i][j]-=f*a[c][j];}} for(int i=0;i<3;i++)x[i]=a[i][3]/a[i][i];return 0;}
bool saddle(D&p,D&b,D&E,D&det,bool verb){ bool ok; D last=1;
 for(int it=0;it<40;it++){ J F=Fval(p,b,E,ok); if(!ok){ if(verb)printf(" fail p=%.8Lg b=%.8Lg E=%.8Lg nodes %d\n",p,b,E,nodes); return false;}
  // c: v,g0,g1,g2,h00,h01,h02,h11,h12,h22 
  D M[3][3]={{F.c[1],F.c[2],F.c[3]},{F.c[4],F.c[5],F.c[6]},{F.c[5],F.c[7],F.c[8]}}; D rh[3]={-F.c[0],-F.c[1],-F.c[2]},x[3]; solve3(M,rh,x);
  D st=fmaxl(fabsl(x[0]/p),fmaxl(fabsl(x[1]/(fabsl(b)+1)),fabsl(x[2]/(fabsl(E)+1)))); D lam=st>0.1L?0.1L/st:1; 
  p+=lam*x[0];b+=lam*x[1];E+=lam*x[2]; det=(F.c[4]*F.c[7]-F.c[5]*F.c[5])/(F.c[3]*F.c[3]);
  if(verb)printf(" it%d p=%.14Lg b=%.14Lg E=%.16Lg st=%.2Lg det=%.4Lg\n",it,p,b,E,st,det);
  if(st<1e-13L||(st<1e-10L&&st>=last))return true; last=st; }
 return false;}
// nodeless root in E at fixed (p,b): scan E in [E1,E2] n pts
D rootE(D p,D b,D E1,D E2,int n){ bool ok;auto G=[&](D E){J F=Fval(p,b,E,ok);return F.c[0];}; D pe=E1,pf=G(E1);int pn=nodes;bool po=ok;
 for(int i=1;i<=n;i++){D e=E1+(E2-E1)*i/n,f=G(e);if(po&&ok&&pf*f<0&&min(pn,nodes)==0){D a=pe,c=e,fa=pf;for(int j=0;j<30;j++){D m=(a+c)/2,fm=G(m);if(fa*fm<=0)c=m;else{a=m;fa=fm;}}return(a+c)/2;} pe=e;pf=f;pn=nodes;po=ok;} return NAN;}
int main(int ac,char**av){ string w=av[1]; setup(atoi(av[2]),atoi(av[3]),strtold(av[4],0));
 if(w=="scan"){ TOL=1e-8L; D p1=atof(av[5]),p2=atof(av[6]);int np=atoi(av[7]);D b1=atof(av[8]),b2=atof(av[9]);int nb=atoi(av[10]);D E1=atof(av[11]),E2=atof(av[12]);
  printf("%8s","p\\b");for(int j=0;j<nb;j++)printf("%8.3f",(double)(b1+(b2-b1)*j/(nb-1)));puts("");
  for(int i=0;i<np;i++){D p=p1+(p2-p1)*i/(np-1);printf("%8.3f",(double)p);for(int j=0;j<nb;j++){printf("%8.4f",(double)rootE(p,b1+(b2-b1)*j/(nb-1),E1,E2,30));}puts("");fflush(stdout);} }
 if(w=="trace"){ // p b E ds nsteps dirsign every
  D p=strtold(av[5],0),b=strtold(av[6],0),E=strtold(av[7],0),ds=strtold(av[8],0);int ns=atoi(av[9]);D sg=atof(av[10]);int ev=atoi(av[11]);TOL=1e-12L;bool ok;D tp=sg,tb=0;D sb=Del;
  for(int i=0;i<=ns;i++){ int it;for(it=0;it<12;it++){J F=Fval(p,b,E,ok);if(!ok){printf("fail\n");return 0;}D gp=F.c[1],gb=F.c[2]*sb,n2=gp*gp+gb*gb,l=-F.c[0]/n2;p+=l*gp;b+=l*gb*sb;if(fabsl(l)*sqrtl(n2)<1e-10L)break;}
   J F=Fval(p,b,E,ok);D gp=F.c[1],gb=F.c[2]*sb,n=sqrtl(gp*gp+gb*gb);D np=-gb/n,nb=gp/n;if(np*tp+nb*tb<0){np=-np;nb=-nb;}tp=np;tb=nb;
   if(i%ev==0){V y=start(p,b,E,R0);y=integ(y,R0,Rend,TOL);D Si=y[5].c[0],e=sqrtl(E);D q=powl(Rend,d-1)*y[3].c[0]*Si/(d-2)/e;printf("%Lg %Lg lapse0=%Lg q=%.7Lg m=%.7Lg nodes=%d\n",p,b,Si,q,y[4].c[0],nodes);fflush(stdout);}
   p+=ds*tp;b+=ds*tb*sb; if(p<=0.02L)return 0; } }
 if(w=="saddle"){ if(ac>8)TOL=strtold(av[8],0); if(ac>9)Rend=strtold(av[9],0); if(ac>10)R0=strtold(av[10],0); D p=strtold(av[5],0),b=strtold(av[6],0),E=strtold(av[7],0),det; bool r=saddle(p,b,E,det,true); printf("%d p=%.15Lg b=%.15Lg E=%.16Lg det=%.5Lg Rend=%.4Lg\n",r,p,b,E,det,Rend); if(mode==0){TOL=1e-15L;V y=start(p,b,E,R0);y=integ(y,R0,Rend,TOL);D Si=y[5].c[0],e=sqrtl(E);D q=powl(Rend,d-1)*y[3].c[0]*Si/(d-2)/e; D Ainf=(y[2].c[0]+Rend*y[3].c[0]/(d-2))*Si/e; printf("lapse0=%.10Lg qtilde=%.12Lg m=%.12Lg mu=%.12Lg e*mu=%.10Lg\n",Si,q,y[4].c[0],Ainf,e*Ainf);} if(mode==1){bool ok;TOL=1e-15L;V y=start(p,b,E,R0);y=integ(y,R0,Rend,TOL);D s=d-2;D Uinf=y[2].c[0]+Rend*y[3].c[0]/s;printf("Uinf=%.12Lg Phi(R)=%.3Lg nodes=%d  U0/Uinf=%.10Lg\n",Uinf,y[0].c[0],nodes,1/Uinf);}}
}
