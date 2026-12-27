// Static charged solitons, slices of curvature k (k=1 sphere). ds2=-h^2 F dt^2+dr^2/F+r^2 dOmega_k. zero temperature, horizonless.
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef double R; 
static R q,m2,D,K=1;
// x=ln r ; y={psi, p=r psi', phi, e=r^2 phi'/h, F, lnh}
static void f(R x,const R*y,R*d){R r=exp(x),r2=r*r,F=y[4],h=exp(y[5]);R A2=y[2]*y[2]/(h*h*F); // phi^2/N^2
 R j=q*q*A2*y[0]*y[0]; R ph=y[1]*y[1]/r2;
 d[5]=2*r2*(ph+j/F);
 R rho=-3+y[3]*y[3]/(r2*r2)+2*F*ph+2*j+2*m2*y[0]*y[0];
 d[4]=K-F-r2*rho;
 d[0]=y[1];
 d[1]=-y[1]*(1+d[4]/F+d[5])-r2/F*(q*q*A2-m2)*y[0];
 d[2]=y[3]*h/r; d[3]=r*2*q*q*y[0]*y[0]*y[2]*r2/(h*F)/1; // (r^2 phi'/h)'=2q^2psi^2 phi r^2/(hF)
}
// return sign of source; out: mu, Q, M etc
static int run(R psi0,R phi0,R rmax,R*out,int verb){R r=1e-3,x=log(r),y[6];
 R c=(m2-q*q*phi0*phi0)*psi0/6; y[0]=psi0+c*r*r;y[1]=2*c*r*r;y[2]=phi0+2*q*q*psi0*psi0*phi0*r*r/6;
 y[3]=2*q*q*psi0*psi0*phi0*r*r*r/3; R rho=-3+2*q*q*phi0*phi0*psi0*psi0+2*m2*psi0*psi0; y[4]=1-rho*r*r/3; y[5]=q*q*phi0*phi0*psi0*psi0*r*r;
 R hs=0.02,xe=log(rmax),tol=1e-9; R k[7][6],t[6],e;
 static const R a[7][6]={{0},{1./5},{3./40,9./40},{44./45,-56./15,32./9},{19372./6561,-25360./2187,64448./6561,-212./729},{9017./3168,-355./33,46732./5247,49./176,-5103./18656},{35./384,0,500./1113,125./192,-2187./6784,11./84}};
 static const R b[7]={5179./57600,0,7571./16695,393./640,-92097./339200,187./2100,1./40};
 f(x,y,k[0]); long n=0; R Fmin=1e9,rF=0;
 while(x<xe){ if(++n>4000) return -3; if(x+hs>xe)hs=xe-x;
  for(int s=1;s<7;s++){for(int i=0;i<6;i++){t[i]=y[i];for(int l=0;l<s;l++)t[i]+=hs*a[s][l]*k[l][i];}
   static const R cc[7]={0,.2,.3,.8,8./9,1,1}; f(x+cc[s]*hs,t,k[s]);}
  e=0;for(int i=0;i<6;i++){R w=0;for(int l=0;l<7;l++)w+=(b[l]-a[6][l>5?5:l]*(l<6))*k[l][i];w*=hs; R sc=fabs(y[i])+ (i==1?psi0*1e-6:1e-12)+ (i==1?fabs(y[0]):0); w=fabs(w)/sc; if(w>e)e=w;}
  if(!(e<1e30)||t[4]<=0){hs*=.2; if(hs<1e-12){return t[0]>0?2:-2;} continue;}
  if(e<tol){x+=hs;memcpy(y,t,sizeof t);memcpy(k[0],k[6],sizeof t); R rr=exp(x); if(verb)printf("P %g %g %g %g %g %g\n",rr,y[0],y[1],y[2],y[4],y[5]);
   if(y[4]/(rr*rr)<Fmin){Fmin=y[4]/(rr*rr);rF=rr;}
   if(y[0]<0)return -1; if(y[0]>(m2>0?2*psi0:20*psi0+50))return 1; if(y[1]>0&&rr>1e3)return 1;}
  hs*=fmin(4,fmax(.2,.9*pow(tol/(e+1e-30),.2)));
 }
 r=exp(x);R hh=exp(y[5]); out[0]=(y[2]+y[3]*hh/r)/hh; out[1]=y[3]; out[2]=(r*r+K-y[4]+y[3]*y[3]/r/r)*r; out[3]=Fmin;out[4]=rF; out[5]=1/hh; out[6]=y[0]*pow(r,D); out[7]=fabs(y[0])/psi0;
 return (y[1]+D*y[0])>0?1:-1;}
int main(int c,char**v){ // D q psimin psimax n [rmax]
 D=atof(v[1]);q=atof(v[2]);R a=atof(v[3]),b=atof(v[4]);int n=atoi(v[5]);R rm=c>6?atof(v[6]):1e4; m2=D*(D-3); int ns=c>7?atoi(v[7]):400; R umax=c>8?atof(v[8]):3;
 // output psi0, phi0, mu, Q, M, min(F/r^2), rF, N0
 for(int i=0;i<n;i++){R p=a*pow(b/a,(R)i/(n>1?n-1:1)); R out[8]={0};
  // scan phi0 upward in units of D/q for sign changes
  R lo=1e-4*D/q; int s0=run(p,lo,rm,out,0); int found=0; R prev=lo; int sp=s0;
  for(int j=1;j<=ns&&found<3;j++){R u=1e-4*D/q*pow(umax/1e-4,(R)j/ns); int s=run(p,u,rm,out,0); if((s>0)!=(sp>0)){R l=prev,hi=u;int sl=sp; for(int it=0;it<70;it++){R md=(l+hi)/2;int sm=run(p,md,rm,out,0); if((sm>0)==(sl>0))l=md;else hi=md; if(hi-l<3e-16*hi)break;}
     R o2[8]={0}; memset(out,0,sizeof out); R r2=rm; int z,zz; /* reduce rmax until both brackets agree */
     for(;r2>3;r2*=0.6){z=run(p,l,r2,out,0);zz=run(p,hi,r2,o2,0); if(abs(z)==1&&abs(zz)==1&&out[0]!=0&&o2[0]!=0&&fabs(out[0]/o2[0]-1)<1e-3&&out[7]<0.05&&o2[7]<0.05)break;out[0]=o2[0]=0;}
     if(r2>3&&sl>0)printf("%g %.10g %.7g %.6g %.6g %.4g %.4g %.4g %.3g %.3g\n",p,l,out[0],out[1],out[2],out[3],out[4],out[5],r2,out[7]); fflush(stdout); found++;}
   prev=u;sp=s;}
 }}
