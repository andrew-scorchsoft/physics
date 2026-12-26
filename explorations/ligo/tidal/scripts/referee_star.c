/* Referee's own star solver, written before opening the authors' code.
   Independent variable: h = integral dp/(e+p). G=c=1, lengths in km.
   Pieces ordered outward->inward (h increasing). Type 0: polytrope p=K rho^G, e=(1+a)rho+p/(G-1),
   type 1: p = p0 + s (e-e0). A density jump sits wherever e differs across a piece boundary.
   out: M R Lambda y  n_fast n_slow (negative squared-frequency radial modes, fast / slow conversion) */
#include <math.h>
#define MAXP 24
typedef struct {int type; double h0,h1,a,b,c,d;} Piece; /* poly: K,G,a ; css: s,p0,w0 */
static void eos(const Piece*q,double h,double*e,double*p,double*c2){
  if(q->type==0){ double K=q->a,G=q->b,a=q->c; double x=(exp(h)*q->d-1-a)*(G-1)/(G*K); if(x<1e-300)x=1e-300;
    double r=pow(x,1/(G-1)); *p=K*pow(r,G); *e=(1+a)*r+*p/(G-1); *c2=G*(*p)/(*e+*p);
  } else { double s=q->a,k=1+1/s,w=q->c*exp(k*(h-q->h0)); *p=q->b+(w-q->c)/k; *e=w-*p; *c2=s; } }
/* state: r,m,y,xi,Dp(fast),xi,Dp(slow) */
static void rhs(const Piece*q,double h,const double*Y,double*D){
  double e,p,c2; eos(q,h,&e,&p,&c2); double r=Y[0],m=Y[1],y=Y[2],w=e+p,pi=M_PI;
  double A=m+4*pi*r*r*r*p, f=1-2*m/r, rh=-r*r*f/A;
  D[0]=rh; D[1]=4*pi*r*r*e*rh;
  double F=(1-4*pi*r*r*(e-p))/f, Q=4*pi*r*r*(5*e+9*p+w/c2)/f-6/f-4*A*A/(r*r*f*f);
  D[2]=-(y*y+y*F+Q)/r*rh;
  double pp=w/rh, el=1/f;           /* dp/dr */
  for(int k=3;k<7;k+=2){ double x=Y[k],P=Y[k+1];
    D[k]=(-(3*x+P/(c2*w))/r - pp*x/w)*rh;
    D[k+1]=(x*(-4*pp+pp*pp*r/w-8*pi*el*w*p*r)+P*(pp/w-4*pi*w*r*el))*rh; }
}
int star(int np,const Piece*P,double hc,int ns,double*out){
  int i=np-1; while(i>0&&hc<=P[i].h0)i--; 
  double e,p,c2; eos(&P[i],hc,&e,&p,&c2);
  double span=hc-P[i].h0, dh=1e-5*(span<hc*1e-3?hc*1e-3:span); if(dh>0.05*span)dh=0.05*span; double pi=M_PI;
  double r=sqrt(3*dh/(2*pi*(e+3*p))); double Y[7],k1[7],k2[7],k3[7],k4[7],T[7];
  Y[0]=r;Y[1]=4*pi/3*e*r*r*r;Y[2]=2;Y[3]=Y[5]=1;Y[4]=Y[6]=-3*c2*(e+p);
  double h=hc-dh; double th[2]={-M_PI/2,-M_PI/2}; /* angle of (xi, Dp) tracked loosely */
  double scale=e; int cross[2]={0,0};
  for(;i>=0;i--){
    /* step = eta * (shortest local scale); eta = 1/ns. A tiny dense core needs short steps just outside it. */
    double lo=P[i].h0, eta=1.0/ns; if(i==0&&P[0].type==0)lo+=1e-8;
    int guard=0; while(h>lo){ double hn; if(++guard>200*ns){for(int k=0;k<6;k++)out[k]=NAN; out[4]=out[5]=9; return 1;}
      { double ee,pp_,cc,DD[7]; eos(&P[i],h,&ee,&pp_,&cc); rhs(&P[i],h,Y,DD);
        double sc=fabs(Y[0]/DD[0])/(1+0.3*fabs(Y[2])), sm=3*fabs(Y[1]/DD[1]); if(sm<sc)sc=sm;
        double se=1/(1+1/cc); if(4*M_PI*Y[0]*Y[0]*Y[0]*ee>1e-9*Y[1]&&se<sc)sc=se; else if(h*.5<sc&&se<sc)sc=h*.5;
        hn=h-eta*sc; if(hn<lo+0.2*eta*sc)hn=lo; }
      double H=hn-h;
      rhs(&P[i],h,Y,k1); for(int k=0;k<7;k++)T[k]=Y[k]+H/2*k1[k];
      rhs(&P[i],h+H/2,T,k2); for(int k=0;k<7;k++)T[k]=Y[k]+H/2*k2[k];
      rhs(&P[i],h+H/2,T,k3); for(int k=0;k<7;k++)T[k]=Y[k]+H*k3[k];
      rhs(&P[i],h+H,T,k4);
      for(int b=0;b<2;b++){T[3+2*b]=Y[3+2*b];T[4+2*b]=Y[4+2*b];}
      for(int k=0;k<7;k++)Y[k]+=H/6*(k1[k]+2*k2[k]+2*k3[k]+k4[k]);
      for(int b=0;b<2;b++){ double x=Y[3+2*b],Q=Y[4+2*b],Q0=T[4+2*b],x0=T[3+2*b];
        if(Q*Q0<0){ double xm=x0+(x-x0)*Q0/(Q0-Q); cross[b]+= ((Q>Q0)==(xm>0))?1:-1; } }
      h=hn; }
    if(i>0){ double ei,pi_,ci,eo,po,co; eos(&P[i],P[i].h0,&ei,&pi_,&ci); eos(&P[i-1],P[i].h0,&eo,&po,&co);
      double r=Y[0],A=Y[1]+4*M_PI*r*r*r*pi_;
      if(fabs(ei-eo)>1e-12*ei){ Y[2]-=4*M_PI*r*r*r*(ei-eo)/A;
        /* fast: xi - Dp/(r p') continuous */ double g=-A/(r*r*(1-2*Y[1]/r));
        double ppi=(ei+pi_)*g, ppo=(eo+po)*g; Y[3]+= -Y[4]/(r*ppi)+Y[4]/(r*ppo); }
    } else if(P[0].type==1){ double es,ps,cs; eos(&P[0],P[0].h0,&es,&ps,&cs); Y[2]-=4*M_PI*Y[0]*Y[0]*Y[0]*es/Y[1]; }
  }
  double M=Y[1],R=Y[0],y=Y[2],C=M/R,q=1-2*C;
  double num=8./5*pow(C,5)*q*q*(2+2*C*(y-1)-y);
  double den=2*C*(6-3*y+3*C*(5*y-8))+4*C*C*C*(13-11*y+C*(3*y-2)+2*C*C*(1+y))+3*q*q*(2-y+2*C*(y-1))*log(q);
  if(C<0.02){ /* series for low compactness: Newtonian */ out[2]=2./3*(2-y)/(2*(y+3))/pow(C,5); } else out[2]=2./3*num/den/pow(C,5);
  out[0]=M/1.476625038; out[1]=R; out[3]=y; out[4]=cross[0]; out[5]=cross[1];
  (void)scale;(void)th; return 0; }
void seq(int np,const Piece*P,int n,const double*hc,int ns,double*out){ for(int i=0;i<n;i++) star(np,P,hc[i],ns,out+6*i); }
