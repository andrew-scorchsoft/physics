// G=1, s=1. Layered cloud, variable h=ln(rho_c/rho). Layer k: jump J[k] (ln ratio) then width dh[k], c2=cb[k], perturbation c2 ca[k].
#include <math.h>
#include <string.h>
#define FP 12.566370614359172
typedef struct {double L,z;} S; // L=ln r, z=ln u
static inline S f(S y,double h,double c2){double u=exp(y.z),w=FP*exp(2*y.L-h);S d={c2/u,(w/u-1)*c2/u};return d;}
// out: 0 ustab,1 uany,2 mstab(m sqrt rho),3 many,4 rebound stab,5 rebound any,6 u at end-of-prefix,7 h there,8 min trunc-rel, 9 h at ustab, 10 u of last peak before rebound, 11 h total
int cloud(int K,const double*J,const double*dh,const double*cb,const double*ca,int slow,double del,double Dip,double*out,double*dump,int maxd){
  double h=0,C,tr=0; int nd=0,stab=1; S y; double r,m,rho=1,g; 
  for(int i=0;i<12;i++)out[i]=0;
  // central ball
  int k0=0; double h1=1e-6; if(h1>dh[0]*0.01)h1=dh[0]*0.01;
  double c2=cb[0],q=FP/3*(1-0.6*h1),x=2*c2/(FP/3)*(h1+0.3*h1*h1);
  r=sqrt(x);m=q*x*r;y.L=log(r);y.z=log(m/r);h=h1;rho=exp(-h);
  C=3*r*(2./3.)*h1*cb[0]/ca[0]; 
  double V=FP/3*r*r*r; g=4*m/(9*r*V*V); 
  tr=1/C-g*m/2; if(tr<=0)stab=0;
  double u=m/r,pk=u;int dip=0;double lastm=m;
  
#define REC(st,uu,mm,rr,hh) do{ if((st)&&(uu)>out[0]){out[0]=uu;out[9]=hh;} if((uu)>out[1])out[1]=uu; double q_=(mm)*sqrt(rr); if((st)&&q_>out[2])out[2]=q_; if(q_>out[3])out[3]=q_; if(dip){if((st)&&(uu)>out[4])out[4]=uu; if((uu)>out[5])out[5]=uu;} }while(0)
#define DUMP(type) do{if(dump&&nd<maxd){double*d=dump+6*nd;d[0]=r;d[1]=m;d[2]=rho;d[3]=type;d[4]=tr;d[5]=cc;nd++;}}while(0)
  double cc=ca[0];DUMP(0);
  for(int k=0;k<K;k++){
    c2=cb[k];cc=ca[k];
    if(k>0&&J[k]>0){
      double rn=rho*exp(-J[k]);
      if(!slow){C=FP*r*r*r*r/m*(1/rn-1/rho); tr=stab?tr/(1+C*tr):-1; }
      h+=J[k];rho=rn;DUMP(1);
      REC(stab,u,m,rho,h);
    }
    double left=dh[k]-(k==0?h1:0);
    while(left>1e-13){
      double st=del*u/c2; if(st>2.5*del)st=2.5*del; 
      double w=FP*r*r*rho; double st2=del*u*u/(w*c2)*4; if(st>st2)st=st2;
      if(st>left*0.999)st=left;
      S a=f(y,h,c2),b,c,d,t;
      t.L=y.L+st/2*a.L;t.z=y.z+st/2*a.z;b=f(t,h+st/2,c2);
      t.L=y.L+st/2*b.L;t.z=y.z+st/2*b.z;c=f(t,h+st/2,c2);
      t.L=y.L+st*c.L;t.z=y.z+st*c.z;d=f(t,h+st,c2);
      double r0=r,m0=m,rho0=rho,u0=u,h0=h;
      y.L+=st/6*(a.L+2*b.L+2*c.L+d.L);y.z+=st/6*(a.z+2*b.z+2*c.z+d.z);h+=st;left-=st;
      r=exp(y.L);u=exp(y.z);m=u*r;rho=exp(-h);
      double rm=sqrt(r*r0),mm=sqrt(m*m0);
      C=FP*rm*rm*rm*rm/mm*expm1(st)/rho0*c2/cc;
      // coordinate eta: gravity lumped, g*dm/2 on either node
      double dm; {
#define MD(yy,hh) (FP*exp(3*(yy).L-(hh))*c2/exp((yy).z))
        S y0={y.L-st/6*(a.L+2*b.L+2*c.L+d.L),y.z-st/6*(a.z+2*b.z+2*c.z+d.z)},p; double k1=MD(y0,h0),k2,k3,k4;
        p.L=y0.L+st/2*a.L;p.z=y0.z+st/2*a.z;k2=MD(p,h0+st/2);
        p.L=y0.L+st/2*b.L;p.z=y0.z+st/2*b.z;k3=MD(p,h0+st/2);
        p.L=y0.L+st*c.L;p.z=y0.z+st*c.z;k4=MD(p,h0+st);
        dm=st/6*(k1+2*k2+2*k3+k4); } V=FP/3*r*r*r; double V0=FP/3*r0*r0*r0;
      g=4*m/(9*r*V*V); double g0=4*m0/(9*r0*V0*V0);
      double trold=tr,e0=tr-g0*dm/2,t1=1+C*e0,trn;
      if(t1<=0)trn=-1e300; else trn=e0/t1-g*dm/2;
      if(stab&&trn<=0){ // interpolate crossing; use scaled values trunc*V/m
        double A=trold*V0*r0*r0*r0/m0/m0,B=(trn<-1e299)?-A:trn*V*r*r*r/m/m; double fr=A/(A-B); double uc=u0+fr*(u-u0),hc=h0+fr*(h-h0),mc=m0+fr*dm;
        REC(1,uc,mc,exp(-hc),hc); out[6]=uc;out[7]=hc; stab=0;
      }
      tr=stab?trn:-1;
      if(u>pk&&!dip)pk=u; if(!dip&&u<pk-Dip){dip=1;out[10]=pk;}
      REC(stab,u,m,rho,h); DUMP(0);
    }
  }
  if(stab){out[6]=u;out[7]=h;} out[8]=stab; out[11]=h;
  return nd;
}
void batch(int N,int K,const double*J,const double*dh,const double*cb,const double*ca,int slow,double del,double Dip,double*out){
  for(int i=0;i<N;i++)cloud(K,J+i*K,dh+i*K,cb+i*K,ca+i*K,slow,del,Dip,out+12*i,0,0);
}
