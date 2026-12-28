// Einstein-DeTurck-Maxwell-scalar residual at a point, with exact 42-column Jacobian. Rederived from the covariant equations.
// coords 0=t 1=s 2=w 3=phi. Fields Q1,Q2,Q3,Q4,Q5,h,Q7; jets f,fs,fw,fss,fsw,fww
#include <cmath>
#include <cstring>
#include <type_traits>
const int NP=42;
struct D{ double v; double d[NP]; D(){} D(double x):v(x){memset(d,0,sizeof d);} };
#define LOOP for(int i=0;i<NP;i++)
static inline D operator+(const D&a,const D&b){D r;r.v=a.v+b.v;LOOP r.d[i]=a.d[i]+b.d[i];return r;}
static inline D operator-(const D&a,const D&b){D r;r.v=a.v-b.v;LOOP r.d[i]=a.d[i]-b.d[i];return r;}
static inline D operator*(const D&a,const D&b){D r;r.v=a.v*b.v;LOOP r.d[i]=a.d[i]*b.v+a.v*b.d[i];return r;}
static inline D operator*(double a,const D&b){D r;r.v=a*b.v;LOOP r.d[i]=a*b.d[i];return r;}
static inline D inv(const D&a){D r;r.v=1/a.v;double c=-r.v*r.v;LOOP r.d[i]=c*a.d[i];return r;}
static inline double inv(double a){return 1/a;}
template<class T> struct J2{T f,s,w,ss,sw,ww;};
template<class T> struct J1{T f,s,w;};
template<class T> J2<T> operator*(const J2<T>&a,const J2<T>&b){J2<T> r;
 r.f=a.f*b.f; r.s=a.s*b.f+a.f*b.s; r.w=a.w*b.f+a.f*b.w;
 r.ss=a.ss*b.f+2.*(a.s*b.s)+a.f*b.ss; r.ww=a.ww*b.f+2.*(a.w*b.w)+a.f*b.ww; r.sw=a.sw*b.f+a.s*b.w+a.w*b.s+a.f*b.sw; return r;}
template<class T> J2<T> operator+(const J2<T>&a,const J2<T>&b){return {a.f+b.f,a.s+b.s,a.w+b.w,a.ss+b.ss,a.sw+b.sw,a.ww+b.ww};}
template<class T> J2<T> mulc(const J2<double>&c,const J2<T>&b){J2<T> r; // double-jet times T-jet
 r.f=c.f*b.f; r.s=c.s*b.f+c.f*b.s; r.w=c.w*b.f+c.f*b.w;
 r.ss=c.ss*b.f+(2*c.s)*b.s+c.f*b.ss; r.ww=c.ww*b.f+(2*c.w)*b.w+c.f*b.ww; r.sw=c.sw*b.f+c.s*b.w+c.w*b.s+c.f*b.sw; return r;}
template<class T> J1<T> operator*(const J1<T>&a,const J1<T>&b){return {a.f*b.f,a.s*b.f+a.f*b.s,a.w*b.f+a.f*b.w};}
template<class T> J1<T> operator+(const J1<T>&a,const J1<T>&b){return {a.f+b.f,a.s+b.s,a.w+b.w};}
template<class T> J1<T> operator-(const J1<T>&a,const J1<T>&b){return {a.f-b.f,a.s-b.s,a.w-b.w};}
template<class T> J1<T> operator*(double c,const J1<T>&a){return {c*a.f,c*a.s,c*a.w};}
template<class T> J1<T> lo(const J2<T>&a){return {a.f,a.s,a.w};}
template<class T> J1<T> ds(const J2<T>&a){return {a.s,a.ss,a.sw};}
template<class T> J1<T> dw(const J2<T>&a){return {a.w,a.sw,a.ww};}
template<class T> J1<T> inv(const J1<T>&a){T i=inv(a.f),c=-1.*(i*i);return {i,c*a.s,c*a.w};}
template<class T> J1<T> zero(){return {T(0.),T(0.),T(0.)};}
template<class T> struct Geo{ J2<T> tt,ss,sw,ww,pp; J1<T> itt,iss,isw,iww,ipp; J1<T> G[4][4][4]; bool nz[4][4][4];};
static inline D Exp(const D&a){D r;r.v=exp(a.v);LOOP r.d[i]=r.v*a.d[i];return r;}
static inline double Exp(double a){return exp(a);}
template<class T> J2<T> jexp(const J2<T>&a){T E=Exp(a.f);return {E,E*a.s,E*a.w,E*(a.ss+a.s*a.s),E*(a.sw+a.s*a.w),E*(a.ww+a.w*a.w)};}
struct Base{ J2<double> itz,c,cY,cYY; J2<double> hA,pr; double P,D,Y,z; };
static J2<double> jc(double a){return {a,0,0,0,0,0};}
static J2<double> jfun(const J2<double>&a,double f,double f1,double f2){return {f,f1*a.s,f1*a.w,f1*a.ss+f2*a.s*a.s,f1*a.sw+f2*a.s*a.w,f1*a.ww+f2*a.w*a.w};}
static void mkbase(double X,double Y,double z0,double Dl,Base&b){
 J2<double> D={1-X*X-Y*Y,-2*X,-2*Y,-2,0,-2}, S={(1-X)*(1-X)+Y*Y,-2*(1-X),2*Y,2,0,2}, y={Y,0,1,0,0,0};
 J2<double> iD=jfun(D,1/D.f,-1/(D.f*D.f),2/(D.f*D.f*D.f)), iD2=iD*iD;
 J2<double> S2=S*S; b.itz=(jc(-1/(z0*z0))*S2)*iD2; b.c=jc(4)*iD2; b.cY=b.c*y; b.cYY=b.cY*y; b.D=D.f;b.Y=Y;b.z=z0*D.f/S.f;
 b.hA=jfun(S,sqrt(S.f),.5/sqrt(S.f),-.25/(S.f*sqrt(S.f)));  // A_t = |1-W| h
 // Phi = P Q7, P = D^Dl / |1-W|, jets of P divided by P
 double l=Dl*log(D.f)-.5*log(S.f); J2<double> L; L.f=l; L.s=Dl*D.s/D.f-.5*S.s/S.f; L.w=Dl*D.w/D.f-.5*S.w/S.f;
 L.ss=Dl*(D.ss/D.f-D.s*D.s/(D.f*D.f))-.5*(S.ss/S.f-S.s*S.s/(S.f*S.f)); L.ww=Dl*(D.ww/D.f-D.w*D.w/(D.f*D.f))-.5*(S.ww/S.f-S.w*S.w/(S.f*S.f)); L.sw=Dl*(-D.s*D.w/(D.f*D.f))-.5*(-S.s*S.w/(S.f*S.f));
 b.P=exp(l); b.pr={1,L.s,L.w,L.ss+L.s*L.s,L.sw+L.s*L.w,L.ww+L.w*L.w};
}
template<class T> void geo(const J2<T>*q,const Base&bs,Geo<T>&g){
 g.tt=mulc(bs.itz,jexp(q[0])); g.ss=mulc(bs.c,jexp(q[1])); g.sw=mulc(bs.cY,q[2]); g.ww=mulc(bs.c,jexp(q[3])); g.pp=mulc(bs.cYY,jexp(q[4]));
 g.itt=inv(lo(g.tt)); g.ipp=inv(lo(g.pp));
 J1<T> a=lo(g.ss),b=lo(g.sw),c=lo(g.ww); J1<T> id=inv(a*c-b*b); g.iss=id*c; g.iww=id*a; g.isw=-1.*(id*b);
 for(int i=0;i<64;i++){((bool*)g.nz)[i]=false;}
 auto set=[&](int a,int b,int c,const J1<T>&x){g.G[a][b][c]=x;g.nz[a][b][c]=true;if(b!=c){g.G[a][c][b]=x;g.nz[a][c][b]=true;}};
 set(0,0,1,0.5*(g.itt*ds(g.tt))); set(0,0,2,0.5*(g.itt*dw(g.tt)));
 set(3,3,1,0.5*(g.ipp*ds(g.pp))); set(3,3,2,0.5*(g.ipp*dw(g.pp)));
 J1<T> ts=-0.5*ds(g.tt),tw=-0.5*dw(g.tt),ps=-0.5*ds(g.pp),pw=-0.5*dw(g.pp);
 set(1,0,0,g.iss*ts+g.isw*tw); set(2,0,0,g.isw*ts+g.iww*tw);
 set(1,3,3,g.iss*ps+g.isw*pw); set(2,3,3,g.isw*ps+g.iww*pw);
 J1<T> l1[3],l2[3]; // lowered: l1[k]=Gamma_{s,k}, k=ss,sw,ww
 l1[0]=0.5*ds(g.ss); l2[0]=ds(g.sw)-0.5*dw(g.ss); l1[1]=0.5*dw(g.ss); l2[1]=0.5*ds(g.ww); l1[2]=dw(g.sw)-0.5*ds(g.ww); l2[2]=0.5*dw(g.ww);
 int kb[3]={1,1,2},kc[3]={1,2,2};
 for(int k=0;k<3;k++){ set(1,kb[k],kc[k],g.iss*l1[k]+g.isw*l2[k]); set(2,kb[k],kc[k],g.isw*l1[k]+g.iww*l2[k]); }
}
template<class T> const T& der(const J1<T>&x,int a){return a==1?x.s:x.w;}
template<class T> void phys(const J2<T>*Q,const Geo<double>&rf,const Base&bs,double q2,double Dl,T*R,T*Rlin,double*diag,bool dg){
 Geo<T> g; geo(Q,bs,g); double m2=Dl*(Dl-3);
 // Ricci
 T Rc[4][4]; J1<T> tr[3]; // Gamma^c_{ca}
 for(int a=1;a<3;a++){ tr[a]=zero<T>(); for(int c=0;c<4;c++) if(g.nz[c][c][a]) tr[a]=tr[a]+g.G[c][c][a]; }
 int ia[5]={0,1,1,2,3},ib[5]={0,1,2,2,3};
 // xi
 J1<T> xi[3]; J1<T>*gi[4][4]; memset(gi,0,sizeof gi); gi[0][0]=&g.itt;gi[1][1]=&g.iss;gi[1][2]=gi[2][1]=&g.isw;gi[2][2]=&g.iww;gi[3][3]=&g.ipp;
 for(int a=1;a<3;a++){ xi[a]=zero<T>(); for(int b=0;b<4;b++)for(int c=0;c<4;c++) if(gi[b][c]&&(g.nz[a][b][c])){
   J1<T> d=g.G[a][b][c]; const J1<double>&r=rf.G[a][b][c]; d.f=d.f-T(r.f); d.s=d.s-T(r.s); d.w=d.w-T(r.w); xi[a]=xi[a]+(*gi[b][c])*d; } }
 J2<T>*gg[4][4]; memset(gg,0,sizeof gg); gg[0][0]=&g.tt;gg[1][1]=&g.ss;gg[1][2]=gg[2][1]=&g.sw;gg[2][2]=&g.ww;gg[3][3]=&g.pp;
 // matter: A_t = h e^{-s}; Phi = P Q7, ln P = Dl*(ln w - ln cosh(s-sc))
 J2<T> A=mulc(bs.hA,Q[5]); const J2<double>&pr=bs.pr; double P=bs.P;
 J2<T> ph=mulc(pr,Q[6]); // Phi/P
 T Fs=A.s,Fw=A.w; T F2=2.*(g.itt.f*(g.iss.f*Fs*Fs+2.*(g.isw.f*Fs*Fw)+g.iww.f*Fw*Fw));
 T dF[4]={T(0.),Fs,Fw,T(0.)},dp[4]={T(0.),ph.s,ph.w,T(0.)}; double P2=P*P;
 T p2=ph.f*ph.f, AA=A.f*A.f;
 for(int k=0;k<5;k++){ int a=ia[k],b=ib[k]; T r(0.);
  for(int c=1;c<3;c++) if(g.nz[c][a][b]) r=r+der(g.G[c][a][b],c)+tr[c].f*g.G[c][a][b].f;
  if(a>=1&&a<=2) r=r-der(tr[b],a);  // symmetric since tr=d ln sqrt g
  for(int c=0;c<4;c++)for(int d=0;d<4;d++) if(g.nz[c][a][d]&&g.nz[d][b][c]) r=r-g.G[c][a][d].f*g.G[d][b][c].f;
  Rc[a][b]=Rc[b][a]=r; const J2<T>&G=*gg[a][b];
  // Lie derivative/2
  T L=xi[1].f*G.s+xi[2].f*G.w;
  for(int c=1;c<3;c++){ if(a>=1&&a<=2&&gg[c][b]) L=L+gg[c][b]->f*der(xi[c],a); if(b>=1&&b<=2&&gg[a][c]) L=L+gg[a][c]->f*der(xi[c],b); }
  T EE=r+3.*G.f-0.5*L;
  // F_a^c F_bc
  T FF(0.); if(a==0) FF=0.5*(F2*g.tt.f); else if(a<3) FF=g.itt.f*dF[a]*dF[b];
  EE=EE-2.*FF+0.5*(G.f*F2);
  T S=2*m2*(G.f*p2); if(a==0) S=S+(4*q2)*(AA*p2); if(a>=1&&a<=2) S=S+4.*(dp[a]*dp[b]);
  EE=EE-P2*S; 
  double sc_=bs.D*bs.D; if(k==0) sc_=-bs.z*bs.z; if(k==2) sc_/=bs.Y; if(k==4) sc_/=bs.Y*bs.Y;
  R[k]=sc_*EE;
 }
 auto lap=[&](const J2<T>&f){ T r=g.iss.f*f.ss+2.*(g.isw.f*f.sw)+g.iww.f*f.ww;
  T cs(0.),cw(0.); // g^{ab}Gamma^c_ab
  for(int b=0;b<4;b++)for(int c=0;c<4;c++) if(gi[b][c]){ if(g.nz[1][b][c]) cs=cs+gi[b][c]->f*g.G[1][b][c].f; if(g.nz[2][b][c]) cw=cw+gi[b][c]->f*g.G[2][b][c].f; }
  return r-cs*f.s-cw*f.w; };
 // Maxwell: box A_t (scalar laplacian) + g^tt Gamma^c_tt dA_c - g^{ab}Gamma^t_{bt} dA_a
 T Mx=lap(A)+g.itt.f*(g.G[1][0][0].f*Fs+g.G[2][0][0].f*Fw);
 T us=g.iss.f*Fs+g.isw.f*Fw,uw=g.isw.f*Fs+g.iww.f*Fw; Mx=Mx-g.G[0][0][1].f*us-g.G[0][0][2].f*uw-(2*q2*P2)*(A.f*p2);
 R[5]=(1/(bs.D*bs.D*bs.hA.f))*Mx;
 T L0=lap(ph)-m2*ph.f, LA=g.itt.f*AA*ph.f; *Rlin=(1/bs.D)*LA; R[6]=(1/bs.D)*(L0-q2*LA);
 if(dg){ if constexpr(std::is_same<T,double>::value){
  diag[0]=g.ss.f*xi[1].f*xi[1].f+2*g.sw.f*xi[1].f*xi[2].f+g.ww.f*xi[2].f*xi[2].f;
  // Riemann^a_{bcd}
  double Rm[4][4][4][4]; double gl[4][4]={},gu[4][4]={}; 
  for(int a=0;a<4;a++)for(int b=0;b<4;b++){ if(gg[a][b])gl[a][b]=gg[a][b]->f; if(gi[a][b])gu[a][b]=gi[a][b]->f; }
  double G[4][4][4],dG[4][4][4][4]={}; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){G[a][b][c]=g.nz[a][b][c]?g.G[a][b][c].f:0; if(g.nz[a][b][c]){dG[1][a][b][c]=g.G[a][b][c].s;dG[2][a][b][c]=g.G[a][b][c].w;}}
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){ double r=dG[c][a][d][b]-dG[d][a][c][b]; for(int x=0;x<4;x++) r+=G[a][c][x]*G[x][d][b]-G[a][d][x]*G[x][c][b]; Rm[a][b][c][d]=r; }
  auto con=[&](double (*X)[4][4][4]){ static thread_local double Y[4][4][4][4],Z[4][4][4][4]; double K=0; // K=R^a_bcd R_a^bcd
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){double r=0;for(int x=0;x<4;x++)for(int y=0;y<4;y++) if(gl[a][x]!=0&&gu[b][y]!=0) r+=gl[a][x]*gu[b][y]*X[x][y][c][d]; Y[a][b][c][d]=r;}
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){double r=0;for(int x=0;x<4;x++)for(int y=0;y<4;y++) if(gu[c][x]!=0&&gu[d][y]!=0) r+=gu[c][x]*gu[d][y]*Y[a][b][x][y]; Z[a][b][c][d]=r;}
   for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)K+=Z[a][b][c][d]*X[a][b][c][d]; return K;};
  diag[1]=con(Rm); diag[2]=F2; double tr0=0,r2=0; for(int a=0;a<4;a++)for(int b=0;b<4;b++){ if(gi[a][b])tr0+=gu[a][b]*Rc[a][b]; }
  double M[4][4]={}; Rc[0][1]=Rc[1][0]=Rc[0][2]=Rc[2][0]=Rc[0][3]=Rc[3][0]=Rc[1][3]=Rc[3][1]=Rc[2][3]=Rc[3][2]=0; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)M[a][b]+=gu[a][c]*Rc[c][b]; for(int a=0;a<4;a++)for(int b=0;b<4;b++)r2+=M[a][b]*M[b][a];
  diag[3]=tr0; diag[4]=r2; diag[5]=P*ph.f; diag[6]=g.tt.f; diag[7]=g.ss.f; diag[8]=g.pp.f; diag[9]=g.ww.f; diag[10]=g.sw.f; diag[11]=A.f; } }
}
static void refgeo(const double*ref,const Base&b,Geo<double>&g){ J2<double>Q[7]; for(int f=0;f<7;f++){ if(ref){const double*x=ref+6*f;Q[f]={x[0],x[1],x[2],x[3],x[4],x[5]};} else Q[f]={0.,0,0,0,0,0}; } geo(Q,b,g); }
extern "C" void evalj(int n,const double*q,const double*s,const double*w,const double*ref,double q2,double Dl,double sc,double*R,double*J,double*Jq){
#pragma omp parallel for schedule(static)
 for(int p=0;p<n;p++){ J2<D>Q[7]; for(int f=0;f<7;f++){ D v[6]; for(int k=0;k<6;k++){v[k]=D(q[p*42+6*f+k]);v[k].d[6*f+k]=1;} Q[f]={v[0],v[1],v[2],v[3],v[4],v[5]}; }
  Base bs; mkbase(s[p],w[p],sc,Dl,bs); Geo<double> rf; refgeo(ref?ref+42*p:0,bs,rf); D r[7],rl; phys<D>(Q,rf,bs,q2,Dl,r,&rl,0,false);
  // d/dq2 : numerically exact since linear
  J2<double>q0[7]; for(int f=0;f<7;f++){const double*x=q+p*42+6*f;q0[f]={x[0],x[1],x[2],x[3],x[4],x[5]};} double r0[7],r1[7],l; phys<double>(q0,rf,bs,0.,Dl,r0,&l,0,false); phys<double>(q0,rf,bs,1.,Dl,r1,&l,0,false);
  for(int e=0;e<7;e++){R[p*7+e]=r[e].v; Jq[p*7+e]=r1[e]-r0[e]; for(int k=0;k<42;k++)J[(p*7+e)*42+k]=r[e].d[k];} }
}
extern "C" void diags(int n,const double*q,const double*s,const double*w,const double*ref,double q2,double Dl,double sc,double*R,double*dg){
 for(int p=0;p<n;p++){ J2<double>q0[7]; for(int f=0;f<7;f++){const double*x=q+p*42+6*f;q0[f]={x[0],x[1],x[2],x[3],x[4],x[5]};} Base bs; mkbase(s[p],w[p],sc,Dl,bs); Geo<double> rf; refgeo(ref?ref+42*p:0,bs,rf); double l; phys<double>(q0,rf,bs,q2,Dl,R+7*p,&l,dg+12*p,true); }
}
