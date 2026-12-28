// Einstein-Maxwell-scalar + DeTurck residual on static axisymmetric ansatz, by jets and forward-mode AD
#include <cmath>
#include <cstring>
typedef long double LD;
const int NV=43; // 7 fields * 6 jets + q
struct Du{ double v; double d[NV]; Du(){} Du(double a){v=a;for(int i=0;i<NV;i++)d[i]=0;} };
static inline Du operator+(const Du&a,const Du&b){Du r;r.v=a.v+b.v;for(int i=0;i<NV;i++)r.d[i]=a.d[i]+b.d[i];return r;}
static inline Du operator-(const Du&a,const Du&b){Du r;r.v=a.v-b.v;for(int i=0;i<NV;i++)r.d[i]=a.d[i]-b.d[i];return r;}
static inline Du operator*(const Du&a,const Du&b){Du r;r.v=a.v*b.v;for(int i=0;i<NV;i++)r.d[i]=a.d[i]*b.v+a.v*b.d[i];return r;}
static inline Du operator*(double c,const Du&b){Du r;r.v=c*b.v;for(int i=0;i<NV;i++)r.d[i]=c*b.d[i];return r;}
static inline Du inv(const Du&b){Du r;r.v=1/b.v;double m=-r.v*r.v;for(int i=0;i<NV;i++)r.d[i]=m*b.d[i];return r;}
static inline LD inv(LD b){return 1/b;}
static LD XT[10];static inline void put(int i,LD v){XT[i]=v;}static inline void put(int,const Du&){}
template<class S> struct J2{S v,x,y,xx,xy,yy;};
template<class S> struct J1{S v,x,y; };
#define T1 template<class S> static inline
T1 J2<S> operator*(const J2<S>&a,const J2<S>&b){J2<S> r;r.v=a.v*b.v;r.x=a.x*b.v+a.v*b.x;r.y=a.y*b.v+a.v*b.y;
 r.xx=a.xx*b.v+2.0*(a.x*b.x)+a.v*b.xx;r.yy=a.yy*b.v+2.0*(a.y*b.y)+a.v*b.yy;r.xy=a.xy*b.v+a.x*b.y+a.y*b.x+a.v*b.xy;return r;}
T1 J2<S> operator+(const J2<S>&a,const J2<S>&b){J2<S> r;r.v=a.v+b.v;r.x=a.x+b.x;r.y=a.y+b.y;r.xx=a.xx+b.xx;r.xy=a.xy+b.xy;r.yy=a.yy+b.yy;return r;}
T1 J2<S> jinv(const J2<S>&a){J2<S> r;r.v=inv(a.v);S i2=r.v*r.v;S i3=i2*r.v;S m=S(0.0)-i2;r.x=m*a.x;r.y=m*a.y;
 r.xx=2.0*(i3*(a.x*a.x))-i2*a.xx;r.yy=2.0*(i3*(a.y*a.y))-i2*a.yy;r.xy=2.0*(i3*(a.x*a.y))-i2*a.xy;return r;}
T1 J1<S> operator*(const J1<S>&a,const J1<S>&b){J1<S> r;r.v=a.v*b.v;r.x=a.x*b.v+a.v*b.x;r.y=a.y*b.v+a.v*b.y;return r;}
T1 J1<S> operator+(const J1<S>&a,const J1<S>&b){J1<S> r;r.v=a.v+b.v;r.x=a.x+b.x;r.y=a.y+b.y;return r;}
T1 J1<S> operator-(const J1<S>&a,const J1<S>&b){J1<S> r;r.v=a.v-b.v;r.x=a.x-b.x;r.y=a.y-b.y;return r;}
T1 J1<S> sc(double c,const J1<S>&a){J1<S> r;r.v=c*a.v;r.x=c*a.x;r.y=c*a.y;return r;}
T1 J1<S> j1(const J2<S>&a){J1<S> r;r.v=a.v;r.x=a.x;r.y=a.y;return r;}
T1 J1<S> dX(const J2<S>&a){J1<S> r;r.v=a.x;r.x=a.xx;r.y=a.xy;return r;}
T1 J1<S> dY(const J2<S>&a){J1<S> r;r.v=a.y;r.x=a.xy;r.y=a.yy;return r;}
template<class S> struct Met{J2<S> T,P,h[2][2];};
template<class S> struct Geo{J1<S> hi[2][2],G[2][2][2],GT[2],GP[2],Ti,Pi;}; // GT^i=Gamma^i_tt, GP^i=Gamma^i_phiphi
template<class S> void geo(const Met<S>&m,Geo<S>&g){
 J2<S> det=m.h[0][0]*m.h[1][1]; {J2<S> o=m.h[0][1]*m.h[0][1]; S mo=S(-1.0); J2<S> n; n.v=mo*o.v;n.x=mo*o.x;n.y=mo*o.y;n.xx=mo*o.xx;n.xy=mo*o.xy;n.yy=mo*o.yy; det=det+n;}
 J1<S> di=j1(jinv(det));
 g.hi[0][0]=j1(m.h[1][1])*di;g.hi[1][1]=j1(m.h[0][0])*di;g.hi[0][1]=sc(-1,j1(m.h[0][1])*di);g.hi[1][0]=g.hi[0][1];
 J1<S> dh[2][2][2];for(int i=0;i<2;i++)for(int j=0;j<2;j++){dh[0][i][j]=dX(m.h[i][j]);dh[1][i][j]=dY(m.h[i][j]);}
 J1<S> L[2][2][2];for(int k=0;k<2;k++)for(int i=0;i<2;i++)for(int j=0;j<2;j++)L[k][i][j]=sc(0.5,dh[i][k][j]+dh[j][k][i]-dh[k][i][j]);
 for(int k=0;k<2;k++)for(int i=0;i<2;i++)for(int j=0;j<2;j++)g.G[k][i][j]=g.hi[k][0]*L[0][i][j]+g.hi[k][1]*L[1][i][j];
 J1<S> dT[2]={dX(m.T),dY(m.T)},dP[2]={dX(m.P),dY(m.P)};
 for(int k=0;k<2;k++){g.GT[k]=sc(0.5,g.hi[k][0]*dT[0]+g.hi[k][1]*dT[1]);g.GP[k]=sc(-0.5,g.hi[k][0]*dP[0]+g.hi[k][1]*dP[1]);}
 g.Ti=j1(jinv(m.T));g.Pi=j1(jinv(m.P));
}
template<class S> static inline S&c1(J1<S>&a,int i){return i==0?a.x:a.y;}
// E[0..6]: tt/T, phph/P, xx, xy, yy, Maxwell, scalar.  xi2, K outputs
template<class S> void eom(const Met<S>&m,const Met<S>&b,const J2<S>&A,const J2<S>&F,const S&q,double m2,S*E,S*xi2,S*K){
 Geo<S> g,gb;geo(m,g);geo(b,gb);
 J1<S> X[2];
 for(int k=0;k<2;k++){J1<S> s=g.hi[0][0]*(g.G[k][0][0]-gb.G[k][0][0])+sc(2,g.hi[0][1]*(g.G[k][0][1]-gb.G[k][0][1]))+g.hi[1][1]*(g.G[k][1][1]-gb.G[k][1][1]);
  s=s-g.Ti*(g.GT[k]-gb.GT[k])+g.Pi*(g.GP[k]-gb.GP[k]);X[k]=s;}
 S Tv=m.T.v,Pv=m.P.v,Ti=g.Ti.v,Pi=g.Pi.v;
 S dT[2]={m.T.x,m.T.y},dP[2]={m.P.x,m.P.y},ddT[2][2]={{m.T.xx,m.T.xy},{m.T.xy,m.T.yy}},ddP[2][2]={{m.P.xx,m.P.xy},{m.P.xy,m.P.yy}};
 S u[2][2],w[2][2]; // DiDj alpha/alpha, DiDj beta/beta with alpha^2=T
 S hi[2][2];S G[2][2][2];for(int i=0;i<2;i++)for(int j=0;j<2;j++){hi[i][j]=g.hi[i][j].v;for(int k=0;k<2;k++)G[k][i][j]=g.G[k][i][j].v;}
 for(int i=0;i<2;i++)for(int j=0;j<2;j++){
  S a=ddT[i][j]-G[0][i][j]*dT[0]-G[1][i][j]*dT[1];S c=ddP[i][j]-G[0][i][j]*dP[0]-G[1][i][j]*dP[1];
  u[i][j]=0.5*(a*Ti)-0.25*((dT[i]*dT[j])*(Ti*Ti)); w[i][j]=0.5*(c*Pi)-0.25*((dP[i]*dP[j])*(Pi*Pi));}
 #define CON(M,N) (hi[0][0]*(M[0]*N[0])+hi[0][1]*(M[0]*N[1]+M[1]*N[0])+hi[1][1]*(M[1]*N[1]))
 #define TR(M) (hi[0][0]*M[0][0]+2.0*(hi[0][1]*M[0][1])+hi[1][1]*M[1][1])
 S ab=0.25*(CON(dT,dP)*(Ti*Pi)); S uu=TR(u),ww=TR(w);
 // 2D curvature: R^k_{l i j}=d_i G^k_{jl}-d_j G^k_{il}+...
 // Ricci_ij = d_k G^k_ij - d_j G^k_ik + G^k_kl G^l_ij - G^k_jl G^l_ik
 S R2[2][2];
 for(int i=0;i<2;i++)for(int j=i;j<2;j++){S r=c1(g.G[0][i][j],0)+c1(g.G[1][i][j],1)-c1(g.G[0][i][0],j)-c1(g.G[1][i][1],j);
  for(int l=0;l<2;l++){r=r+(G[0][0][l]+G[1][1][l])*G[l][i][j];for(int k=0;k<2;k++)r=r-G[k][j][l]*G[l][i][k];}R2[i][j]=r;R2[j][i]=r;}
 S KG=0.5*TR(R2);
 S xl[2]={m.h[0][0].v*X[0].v+m.h[0][1].v*X[1].v,m.h[1][0].v*X[0].v+m.h[1][1].v*X[1].v};
 *xi2=xl[0]*X[0].v+xl[1]*X[1].v;
 S dA[2]={A.x,A.y},dF[2]={F.x,F.y};S A2=CON(dA,dA)*Ti;S f2=F.v*F.v;S pot=(2*m2)*f2;
 // R_tt/T = uu+ab
 E[0]=uu+ab-S(3.0)-S(0.0)+0.5*(X[0].v*dT[0]+X[1].v*dT[1])*Ti-A2-4.0*(q*q*(A.v*A.v)*(f2*Ti))+pot;
 E[1]=S(0.0)-ww-ab+S(3.0)-0.5*(X[0].v*dP[0]+X[1].v*dP[1])*Pi-A2-pot;
 // D_(i xi_j) = 1/2 (X^k d_k h_ij + h_kj d_i X^k + h_ik d_j X^k)
 int e=2;
 for(int i=0;i<2;i++)for(int j=i;j<2;j++,e++){
  S L=X[0].v*m.h[i][j].x+X[1].v*m.h[i][j].y;
  for(int k=0;k<2;k++)L=L+m.h[k][j].v*c1(X[k],i)+m.h[i][k].v*c1(X[k],j);
  E[e]=R2[i][j]-u[i][j]-w[i][j]+3.0*m.h[i][j].v-0.5*L+2.0*(dA[i]*dA[j]*Ti)-m.h[i][j].v*A2-4.0*(dF[i]*dF[j])-pot*m.h[i][j].v;}
 // scalar: h^ij DiDj F + dF.(dT/2T+dP/2P) + q^2 A^2/T F - m2 F
 S ddA[2][2]={{A.xx,A.xy},{A.xy,A.yy}},ddF[2][2]={{F.xx,F.xy},{F.xy,F.yy}};
 for(int i=0;i<2;i++)for(int j=0;j<2;j++){ddA[i][j]=ddA[i][j]-G[0][i][j]*dA[0]-G[1][i][j]*dA[1];ddF[i][j]=ddF[i][j]-G[0][i][j]*dF[0]-G[1][i][j]*dF[1];}
 S fT=0.5*(CON(dF,dT)*Ti),fP=0.5*(CON(dF,dP)*Pi),aT=0.5*(CON(dA,dT)*Ti),aP=0.5*(CON(dA,dP)*Pi);
 E[6]=TR(ddF)+fT+fP+q*q*(A.v*A.v)*(Ti*F.v)-m2*F.v;
 // Maxwell nabla_a F^{a t}: (1/(alpha beta)) D_i(alpha beta * T^{-1} dA) -> D2A - dA.dT/(2T) + dA.dP/(2P) = 2 q^2 F^2 A
 E[5]=TR(ddA)-aT+aP-2.0*(q*q*(f2*A.v));
 S um[2][2],wm[2][2];for(int i=0;i<2;i++)for(int j=0;j<2;j++){um[i][j]=hi[i][0]*u[0][j]+hi[i][1]*u[1][j];wm[i][j]=hi[i][0]*w[0][j]+hi[i][1]*w[1][j];}
 S U=um[0][0]*um[0][0]+2.0*(um[0][1]*um[1][0])+um[1][1]*um[1][1],W=wm[0][0]*wm[0][0]+2.0*(wm[0][1]*wm[1][0])+wm[1][1]*wm[1][1];
 *K=4.0*(U+W+ab*ab+KG*KG);
 put(0,U);put(1,W);put(2,ab*ab);put(3,KG*KG);put(4,uu+ab);put(5,ww+ab);{ // Ricci^2 in ij
  S r[2][2];for(int i=0;i<2;i++)for(int j=0;j<2;j++)r[i][j]=(i==j?KG:S(0.0))-um[i][j]-wm[i][j];
  put(6,r[0][0]*r[0][0]+2.0*(r[0][1]*r[1][0])+r[1][1]*r[1][1]);put(7,r[0][0]+r[1][1]);} put(8,A2); put(9,f2);
}

template<class S> static J2<S> cj(LD v,LD x,LD y,LD xx,LD xy,LD yy){J2<S> r;r.v=S(v);r.x=S(x);r.y=S(y);r.xx=S(xx);r.xy=S(xy);r.yy=S(yy);return r;}
static void fx(LD x,LD*f,LD*fp,LD*fpp,int w){ // functions of x or y needed
 LD s=1-x*x,t=2-x*x;
 if(w==0){*f=1/(s*s);*fp=4*x/(s*s*s);*fpp=4/(s*s*s)+24*x*x/(s*s*s*s);} // (1-x^2)^-2
 if(w==1){*f=1/t;*fp=2*x/(t*t);*fpp=2/(t*t)+8*x*x/(t*t*t);}            // 1/(2-x^2)
 if(w==2){*f=x*x*t;*fp=4*x-4*x*x*x;*fpp=4-12*x*x;}                    // x^2(2-x^2)
 if(w==3){*f=1/s;*fp=2*x/(s*s);*fpp=2/(s*s)+8*x*x/(s*s*s);}           // 1/(1-y^2)
 if(w==4){*f=s*s;*fp=-4*x*s;*fpp=-4*s+8*x*x;}                         // (1-x^2)^2
}
template<class S> static J2<S> FX(LD x,int w){LD a,b,c;fx(x,&a,&b,&c,w);return cj<S>(a,b,0,c,0,0);}
template<class S> static J2<S> FY(LD x,int w){LD a,b,c;fx(x,&a,&b,&c,w);return cj<S>(a,0,b,0,0,c);}
template<class S> static void build(LD x,LD y,const J2<S>*Q,Met<S>&m,J2<S>&A,J2<S>&F){
 J2<S> Oi=FX<S>(x,0),y2=FY<S>(y,2),y2i=jinv(y2),four=cj<S>(4,0,0,0,0,0);
 J2<S> s1=FY<S>(y,3); // 1/(1-y^2)
 m.T=Oi*(FY<S>(y,4)*(y2i*Q[0]));
 J2<S> c4=four*(Oi*(FX<S>(x,1)*Q[3]));
 m.P=Oi*(FX<S>(x,2)*Q[4]);
 m.h[0][0]=c4; J2<S> q3=s1*Q[2]; m.h[0][1]=c4*q3;m.h[1][0]=m.h[0][1];
 { // 4 Q2/(y^2 (1-y^2)^2 (2-y^2)^2) = 4 Q2 y^2/(y^2(2-y^2))^2/(1-y^2)^2
  J2<S> yy=cj<S>(y*y,0,2*y,0,0,2); m.h[1][1]=m.h[0][1]*q3+four*(Oi*((s1*s1)*(((y2i*y2i)*yy)*Q[1])));}
 A=Q[5]; F=FX<S>(x,4)*(y2*Q[6]);
}
extern "C" {
LD*XO=0;void setxo(LD*p){XO=p;}
// Qj: [7][6][n] long double jets. out E [7][n] LD, xi2[n], K[n]
void resid(int n,const LD*x,const LD*y,const LD*Qj,const LD*Qr,LD q,double m2,LD*Eo,LD*xi,LD*K){
 for(int p=0;p<n;p++){J2<LD> Q[7],one=cj<LD>(1,0,0,0,0,0),z=cj<LD>(0,0,0,0,0,0);
  for(int f=0;f<7;f++){const LD*b=Qj+(size_t)f*6*n+p;Q[f].v=b[0];Q[f].x=b[n];Q[f].y=b[2*n];Q[f].xx=b[3*n];Q[f].xy=b[4*n];Q[f].yy=b[5*n];}
  J2<LD> B[7]={one,one,z,one,one,z,z};for(int f=0;f<5;f++){const LD*b=Qr+(size_t)f*6*n+p;B[f].v=b[0];B[f].x=b[n];B[f].y=b[2*n];B[f].xx=b[3*n];B[f].xy=b[4*n];B[f].yy=b[5*n];}Met<LD> m,mb;J2<LD> A,F,a2,f2;build(x[p],y[p],Q,m,A,F);build(x[p],y[p],B,mb,a2,f2);
  LD E[7];eom<LD>(m,mb,A,F,q,m2,E,xi+p,K+p);if(XO)for(int e=0;e<10;e++)XO[(size_t)e*n+p]=XT[e];for(int e=0;e<7;e++)Eo[(size_t)e*n+p]=E[e];}
}
// Jacobian coefficients C[7][7][6][n], dq [7][n]
void jacob(int n,const LD*x,const LD*y,const LD*Qj,const LD*Qr,double q,double m2,double*C,double*dq){
 for(int p=0;p<n;p++){J2<Du> Q[7],one=cj<Du>(1,0,0,0,0,0),z=cj<Du>(0,0,0,0,0,0);
  for(int f=0;f<7;f++){const LD*b=Qj+(size_t)f*6*n+p;Du*s[6]={&Q[f].v,&Q[f].x,&Q[f].y,&Q[f].xx,&Q[f].xy,&Q[f].yy};for(int k=0;k<6;k++){*s[k]=Du((double)b[(size_t)k*n]);s[k]->d[f*6+k]=1;}}
  J2<Du> B[7]={one,one,z,one,one,z,z};for(int f=0;f<5;f++){const LD*b=Qr+(size_t)f*6*n+p;B[f]=cj<Du>(b[0],b[n],b[2*n],b[3*n],b[4*n],b[5*n]);}Met<Du> m,mb;J2<Du> A,F,a2,f2;build(x[p],y[p],Q,m,A,F);build(x[p],y[p],B,mb,a2,f2);
  Du E[7],xi,K,qq(q);qq.d[42]=1;eom<Du>(m,mb,A,F,qq,m2,E,&xi,&K);
  for(int e=0;e<7;e++){for(int f=0;f<7;f++)for(int k=0;k<6;k++)C[(((size_t)e*7+f)*6+k)*n+p]=E[e].d[f*6+k];dq[(size_t)e*n+p]=E[e].d[42];}}
}
// raw metric test: jets of T,P,hxx,hxy,hyy,A,F and of reference
void raw(const LD*M,const LD*Bm,LD q,double m2,LD*E,LD*xi,LD*K){
 auto g=[](const LD*b){J2<LD> r;r.v=b[0];r.x=b[1];r.y=b[2];r.xx=b[3];r.xy=b[4];r.yy=b[5];return r;};
 Met<LD> m,b;m.T=g(M);m.P=g(M+6);m.h[0][0]=g(M+12);m.h[0][1]=m.h[1][0]=g(M+18);m.h[1][1]=g(M+24);
 b.T=g(Bm);b.P=g(Bm+6);b.h[0][0]=g(Bm+12);b.h[0][1]=b.h[1][0]=g(Bm+18);b.h[1][1]=g(Bm+24);
 eom<LD>(m,b,g(M+30),g(M+36),q,m2,E,xi,K);}
void metric(int n,const LD*x,const LD*y,const LD*Qj,LD*out){ // T,P,hxx,hxy,hyy,A,Phi values
 for(int p=0;p<n;p++){J2<LD> Q[7];for(int f=0;f<7;f++){const LD*b=Qj+(size_t)f*6*n+p;Q[f].v=b[0];Q[f].x=b[n];Q[f].y=b[2*n];Q[f].xx=b[3*n];Q[f].xy=b[4*n];Q[f].yy=b[5*n];}
 Met<LD> m;J2<LD> A,F;build(x[p],y[p],Q,m,A,F);LD o[7]={m.T.v,m.P.v,m.h[0][0].v,m.h[0][1].v,m.h[1][1].v,A.v,F.v};for(int k=0;k<7;k++)out[(size_t)k*n+p]=o[k];}
}
}
