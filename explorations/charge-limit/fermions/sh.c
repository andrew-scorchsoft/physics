#include <math.h>
#include <string.h>
static double Bq,h;
/* I(y)=int_h^y (x^2-h^2)^1.5 */
static void eos(double y,double*P,double*R,double*nq){
  if(y<=h){*P=*R=*nq=0;return;}
  double k=sqrt(y*y-h*h),k3=k*k*k,I;
  if(k<0.05*h){double u=k/h; /* int k^4/sqrt(k^2+h^2) dk */ I=h*h*h*h*(pow(u,5)/5-pow(u,7)/14+pow(u,9)/24-5*pow(u,11)/176);}
  else I=(h>0)?(y*k*(2*y*y-5*h*h)+3*h*h*h*h*log((y+k)/h))/8:y*y*y*y/4;
  *P=Bq*I;*nq=Bq*k3;*R=Bq*(k3*y-I);}
/* v = al,be,ga,H,al',be',ga',H' */
static void f(const double*v,double*d,double*Kr,double*xx){
  double ia=exp(-v[0]),ib2=exp(-2*v[1]),A=v[4],B=v[5],C=v[6],y=v[3]*ia,hp=v[7]*ia,P,R,n;
  eos(y,&P,&R,&n);
  double e1=y*y*ib2,e2=hp*hp;
  double a2=0.75*P+0.25*R+e1+3-ib2-A*C-A*B+e2;   /* a''/a */
  double b2=0.25*(P-R)+e1+3-B*C-ib2-A*B-e2;
  double c2=0.25*(P-R)-e1+3-B*C-A*C-e2;
  d[0]=A;d[1]=B;d[2]=C;d[3]=v[7];d[4]=a2-A*A;d[5]=b2-B*B;d[6]=c2-C*C;
  d[7]=0.25*n/ia+v[7]*(A-B-C);
  if(Kr)*Kr=4*a2*a2+4*b2*b2+4*c2*c2+8*(B-A)*(B-A)*ib2+4*(ib2+A*B)*(ib2+A*B)+4*B*B*C*C+4*A*A*C*C;
  if(xx)*xx=-P-2*e1-6+2*B*C+2*ib2+2*A*C+2*A*B+2*e2;
}
/* out: gam-bet, a, Kaxis,Kmax,xKmax,ymax,xedge,maxxx,xend, charge ; prof optional rows of (x,v,K) */
int shoot(double y0,double b0,double Bq_,double h_,double rtol,double xmax,double*out,double*prof,int nmax,int*np){
  Bq=Bq_;h=h_;double P,R,n;eos(y0,&P,&R,&n);
  double ib2=1/(b0*b0),e1=y0*y0*ib2;
  double a2=(0.75*P+0.25*R+e1+3-ib2)/2,b2=(0.25*(P-R)+e1+3-ib2)/2; /* C=1/x: a''/a+A/x */
  double x=1e-3/sqrt(1+ib2+fabs(a2)+R);
  double H2=0.25*n/2; 
  /* c = x + c3 x^3: c''/c=6c3 = .25(P-R)-e1+3 -a2-b2 */
  double c6=0.25*(P-R)-e1+3-a2-b2;
  double v[8]={a2*x*x/2,log(b0)+b2*x*x/2,log(x)+c6*x*x/6,y0+H2*x*x/2,a2*x,b2*x,1/x+c6*x/3,H2*x};
  double k[7][8],w[8],w5[8],dx=x*0.5,K,xx;f(v,k[0],&K,&xx);
  out[2]=K;out[3]=K;out[4]=0;out[5]=y0;out[6]=(y0>h)?0:-1;out[7]=0;int cnt=0;
  static const double A_[7][6]={{0},{1./5},{3./40,9./40},{44./45,-56./15,32./9},{19372./6561,-25360./2187,64448./6561,-212./729},{9017./3168,-355./33,46732./5247,49./176,-5103./18656},{35./384,0,500./1113,125./192,-2187./6784,11./84}};
  static const double E[7]={71./57600,0,-71./16695,71./1920,-17253./339200,22./525,-1./40};
  for(int it=0;it<200000;it++){
    if(prof&&cnt<nmax){prof[cnt*10]=x;memcpy(prof+cnt*10+1,v,64);prof[cnt*10+9]=K;cnt++;}
    for(int s=1;s<7;s++){for(int i=0;i<8;i++){double t=0;for(int j=0;j<s;j++)t+=A_[s][j]*k[j][i];w[i]=v[i]+dx*t;}f(w,k[s],&K,&xx);}
    double er=0;for(int i=0;i<8;i++){double t=0;for(int j=0;j<7;j++)t+=E[j]*k[j][i];double sc=rtol*(1e-2+fabs(w[i])*(i==2?0:1)+(i==2?1:0));if(i<3)sc=rtol; double z=dx*t/sc;er+=z*z;}
    er=sqrt(er/8);if(!(er<1e30)){dx*=0.2;if(dx<1e-13)return 3;continue;}
    if(er<=1){x+=dx;memcpy(v,w,64);memcpy(k[0],k[6],64);f(v,k[0],&K,&xx);
      if(K>out[3]){out[3]=K;out[4]=x;}double y=v[3]*exp(-v[0]);if(y>out[5])out[5]=y;if(y>h)out[6]=x;if(fabs(xx)>out[7])out[7]=fabs(xx);
      if(v[4]>300/b0||v[5]<-300/b0||v[6]<-300/b0||v[4]<-300/b0||K>1e26){out[0]=(v[6]<v[5])?-1e3:1e3;return 2;}
      double tail=fabs(v[4]-1)+fabs(v[5]-1)+fabs(v[6]-1);
      if((tail<1e-11&&v[1]>12)||x>xmax){out[0]=v[2]-v[1];out[1]=v[3]*exp(v[2]-v[0]);out[8]=x;out[9]=v[7]*exp(2*v[2]-v[0]);if(np)*np=cnt;return x>xmax?1:0;}
    }
    double fac=0.9*pow(er+1e-30,-0.2);dx*=fac<0.2?0.2:(fac>5?5:fac);
  }
  return 4;}
