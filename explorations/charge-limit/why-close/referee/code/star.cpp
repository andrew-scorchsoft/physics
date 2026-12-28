// RK4-adaptive (DP5) star shooter; usage: star D Delta q0 p0 A0
#include <cstdio>
#include <cmath>
#include <cstdlib>
typedef long double R; int D; R Del,m2; R Rm=60;
void rhs(R x,const R*y,R q,R*d){ // x=ln r ; y=f,h,A,E=r^{D-2}A'/h,p,s=p'
  R r=expl(x),f=y[0],h=y[1],A=y[2],E=y[3],p=y[4],s=y[5];
  R Ap=E*h/powl(r,D-2), w=q*q*A*A/(f*h*h); R k=2.L/(D-2);
  R hp=h*2*k*r*(w*p*p/f+s*s);
  R fp=(D-1)*r+(D-3)*(1-f)/r-k*r*(Ap*Ap/(h*h)+2*(m2*p*p+w*p*p+f*s*s));
  R Epr=2*powl(r,D-2)*q*q*A*p*p/(f*h);
  R sp=(m2*p-w*p)/f-s*((D-2)/r+fp/f+hp/h);
  d[0]=r*fp;d[1]=r*hp;d[2]=r*Ap;d[3]=r*Epr;d[4]=r*s;d[5]=r*sp;}
R out[8];
R F(R q,R p0,R A0){ R r0=1e-4L; R c=(m2-q*q*A0*A0)*p0/(2*(D-1));
  R k=2.L/(D-2); R y[6]={1+r0*r0*(1-k*2*(m2*p0*p0+q*q*A0*A0*p0*p0)/(D-1)),1+k*r0*r0*q*q*A0*A0*p0*p0,A0+q*q*A0*p0*p0/(D-1)*r0*r0,2*q*q*A0*p0*p0/(D-1)*powl(r0,D-1),p0+c*r0*r0,2*c*r0};
  R x=logl(r0),X=logl(Rm); int n=6000; R h=(X-x)/n,k1[6],k2[6],k3[6],k4[6],z[6];
  for(int i=0;i<n;i++){ rhs(x,y,q,k1); for(int j=0;j<6;j++)z[j]=y[j]+h/2*k1[j]; rhs(x+h/2,z,q,k2); for(int j=0;j<6;j++)z[j]=y[j]+h/2*k2[j]; rhs(x+h/2,z,q,k3);
    for(int j=0;j<6;j++)z[j]=y[j]+h*k3[j]; rhs(x+h,z,q,k4); for(int j=0;j<6;j++)y[j]+=h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]); x+=h; if(!(y[0]>0)||!std::isfinite((double)y[4]))return NAN;}
  R r=Rm; out[0]=y[2]/y[1]*q; out[1]=y[3]; out[2]=1/y[1];
  return (r*y[5]+Del*y[4])*powl(r,(D-1)-Del);}
int main(int c,char**v){ D=atoi(v[1]);Del=atof(v[2]);m2=Del*(Del-(D-1)); R u[3]={(R)atof(v[3]),(R)atof(v[4]),(R)atof(v[5])}; if(c>6)Rm=atof(v[6]);
  auto G=[&](R*u,R*g){R e=2e-4L*u[1],e2=2e-4L*u[2]; g[0]=F(u[0],u[1],u[2]); 
    g[1]=(8*(F(u[0],u[1]+e,u[2])-F(u[0],u[1]-e,u[2]))-(F(u[0],u[1]+2*e,u[2])-F(u[0],u[1]-2*e,u[2])))/(12*e);
    g[2]=(8*(F(u[0],u[1],u[2]+e2)-F(u[0],u[1],u[2]-e2))-(F(u[0],u[1],u[2]+2*e2)-F(u[0],u[1],u[2]-2*e2)))/(12*e2);};
  for(int it=0;it<40;it++){ R g[3],J[3][4]; G(u,g); for(int j=0;j<3;j++){R w[3]={u[0],u[1],u[2]};R e=1e-3L*u[j];w[j]+=e;R a[3];G(w,a);w[j]-=2*e;R b[3];G(w,b);for(int i=0;i<3;i++)J[i][j]=(a[i]-b[i])/(2*e);} for(int i=0;i<3;i++)J[i][3]=-g[i];
    for(int i=0;i<3;i++){int p=i;for(int k=i;k<3;k++)if(fabsl(J[k][i])>fabsl(J[p][i]))p=k;for(int j=0;j<4;j++){R t=J[i][j];J[i][j]=J[p][j];J[p][j]=t;}for(int k=0;k<3;k++)if(k!=i){R m=J[k][i]/J[i][i];for(int j=i;j<4;j++)J[k][j]-=m*J[i][j];}}
    R s=0,dx[3];for(int i=0;i<3;i++){dx[i]=J[i][3]/J[i][i];s=fmaxl(s,fabsl(dx[i]/u[i]));} R la=s>0.1?0.1/s:1; for(int i=0;i<3;i++)u[i]+=la*dx[i]; if(s<1e-11||!std::isfinite((double)s)){printf("%d ",it);break;}}
  F(u[0],u[1],u[2]); R qW=Del*sqrtl(2.L*(D-3)/(D-2)); printf("D=%d Del=%.3Lf q=%.8Lf q/qW=%.7Lf q2/2=%.7Lf p0=%.5Lf A0=%.5Lf mu*q=%.5Lf Q=%.5Lf\n",D,Del,u[0],u[0]/qW,u[0]*u[0]/2,u[1],u[2],out[0],out[1]); }
