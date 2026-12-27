#include <math.h>
#include <string.h>
#define N 7
/* y: tau sig chi tau' sig' chi' a a' (8) */
static void eos(double w,double*Nn,double*E,double*P){
  if(w<=1){*Nn=*E=*P=0;return;}
  double u2=w*w-1,u=sqrt(u2),u3=u*u2; *Nn=u3/3;
  if(u<0.08){*E=u3*(1./3+u2*(1./10+u2*(-1./56+u2*(1./144-u2*5./1408))));
    *P=u3*u2*(1./15+u2*(-1./42+u2*(1./72-u2*5./528)));}
  else{*E=(w*u*(2*w*w-1)-acosh(w))/8;*P=w*(*Nn)-*E;}
}
static int DUST=0; /* 1 inside star of dust */
static void f(const double*Y,double*D,double x,double b){
  double st=exp(Y[0]),Ri=exp(-2*Y[1]),t=Y[3],s=Y[4],c=Y[5],th=t+s+c;
  double A=Y[6]/st,e2=Y[7]/st,E1=A*A*Ri,E2=e2*e2,Nn,E,P;
  if(DUST){double ix=1/(x*x);Nn=E=6/(x*x-1)-2*ix*(Ri+t*t);P=0;b=1;}else eos(x*A,&Nn,&E,&P);
  D[0]=t;D[1]=s;D[2]=c;
  D[3]=-t*th-Ri+3+E1+E2+.5*b*(E+3*P);
  D[4]=-s*th-Ri+3+E1-E2-.5*b*(E-P);
  D[5]=-c*th+3-E1-E2-.5*b*(E-P);
  D[6]=Y[7];D[7]=-Y[7]*(th-2*t)+.5*b*x*Nn*st;
}
/* out: G=2(sig-chi), aphys, code, yend, ham, mom, Wmin.. ; traj optional */
static int core(double R0,double A0,double x,double b,double y1,double rtol,double sigmax,double*out,double*traj,int maxtr){
  int dm=y1>0;double nmin=1e99;
  const int M=8;double Y[8],D[8],k[7][8],Z[8],y=1e-3,Nn,E,P;
  eos(x*A0,&Nn,&E,&P);if(dm){A0=1/x;Nn=E=6/(x*x-1)-2/(x*x)/R0;P=0;b=1;nmin=E;}DUST=dm;double E1=A0*A0/R0;
  double rt=-1/R0+3+E1+.5*b*(E+3*P),rs=-1/R0+3+E1-.5*b*(E-P),rc=3-E1-.5*b*(E-P);
  double sc=fabs(rt)+fabs(rs)+fabs(rc)+1; y=1e-3/sqrt(sc);
  double t2=rt/2,s2=rs/2,c2=(rc-t2-s2)/6,S=.5*b*x*Nn;
  Y[0]=t2*y*y/2;Y[1]=.5*log(R0)+s2*y*y/2;Y[2]=log(y)+c2*y*y;Y[3]=t2*y;Y[4]=s2*y;Y[5]=1/y+2*c2*y;Y[6]=A0+S*y*y/4;Y[7]=S*y/2;
  double h=y*.1;int code=0,nt=0,n,i,j;
  static const double a[7][6]={{0},{1./5},{3./40,9./40},{44./45,-56./15,32./9},{19372./6561,-25360./2187,64448./6561,-212./729},{9017./3168,-355./33,46732./5247,49./176,-5103./18656},{35./384,0,500./1113,125./192,-2187./6784,11./84}};
  static const double e[7]={71./57600,0,-71./16695,71./1920,-17253./339200,22./525,-1./40};
  if(dm&&y1<2*y){y1=2*y;}
  f(Y,k[0],x,b);
  for(n=0;n<400000;n++){
    int hit=0;double hs=h;if(DUST&&y+h*1.0001>=y1){h=y1-y;hit=1;}
    for(j=1;j<7;j++){for(i=0;i<M;i++){double q=0;int l;for(l=0;l<j;l++)q+=a[j][l]*k[l][i];Z[i]=Y[i]+h*q;}f(Z,k[j],x,b);}
    double er=0;for(i=0;i<M;i++){double q=0;for(j=0;j<7;j++)q+=e[j]*k[j][i];double s=fabs(Y[i])+fabs(h*k[0][i])+ (i<6?1e-3:1e-3);q=fabs(h*q)/(rtol*s);if(q>er)er=q;}
    if(!(er<1e30)){h*=.2;hit=0;if(h<1e-13){code=5;break;}continue;}
    if(er<=1){y+=h;memcpy(Y,Z,sizeof Y);memcpy(k[0],k[6],sizeof D);
      if(traj&&nt<maxtr){traj[nt*9]=y;for(i=0;i<8;i++)traj[nt*9+1+i]=Y[i];nt++;}
      if(DUST){double q=6/(x*x-1)-2/(x*x)*(exp(-2*Y[1])+Y[3]*Y[3]);if(q<nmin)nmin=q;}
      if(hit){DUST=0;b=0;f(Y,k[0],x,b);h=fmin(hs,1e-3);continue;}
      if(Y[1]>sigmax&&Y[4]>.9){code=1;break;}
      if(Y[3]<-300||Y[4]<-300||Y[5]<-300||Y[2]<-40){code=2;break;} /* volume shrinks: no boundary */
      if(y>4000){code=3;break;}
    }
    double g=.9*pow(er+1e-20,-.2);if(g>4)g=4;if(g<.2)g=.2;h*=g;if(h<1e-13){code=4;break;}
  }
  double st=exp(Y[0]),A=Y[6]/st,e2=Y[7]/st,Ri=exp(-2*Y[1]);eos(x*A,&Nn,&E,&P);
  out[0]=2*(Y[1]-Y[2]);out[1]=(Y[6]+Y[7])*exp(Y[2]-Y[0]);out[2]=code;out[3]=y;
  out[4]=Y[3]*Y[4]+Y[3]*Y[5]+Y[4]*Y[5]+Ri-3-(A*A*Ri-e2*e2)-b*P;
  out[5]=Y[3]-Y[4]-2*A*e2;out[6]=nt;if(dm)out[7]=nmin;else out[7]=Y[7]*exp(Y[1]+Y[2]-Y[0]-Y[1]); 
  for(i=0;i<8;i++)out[8+i]=Y[i];
  return code;
}
int shoot(double,double,double,double,double,double,double*,double*,int);
void grid(int n,const double*R0,const double*A0,double x,double b,double rtol,double sm,double*out){for(int i=0;i<n;i++)shoot(R0[i],A0[i],x,b,rtol,sm,out+16*i,0,0);}

/* dust limit b=inf: axis w=1, star edge at proper distance y1 */
int dust(double R0,double x,double y1,double rtol,double sigmax,double*out,double*traj,int maxtr){return core(R0,1/x,x,0,y1,rtol,sigmax,out,traj,maxtr);}
int shoot(double R0,double A0,double x,double b,double rtol,double sigmax,double*out,double*traj,int maxtr){return core(R0,A0,x,b,0,rtol,sigmax,out,traj,maxtr);}
