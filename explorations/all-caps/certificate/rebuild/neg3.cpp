// Independent rigorous check of (H*) (PROOF.md s.5-6) with CAPD (filib intervals, high order Taylor + Lohner doubletons).
// usage: prove i0 i1 n maxdepth leaf.txt [kappa cmin]      -- s-strips [i/n,(i+1)/n], i0<=i<i1, whole th in [0,1]
//        prove -t s0 s1 th0 th1                           -- trace one cell
//        prove -p file                                    -- print enclosures at step ends for point parameters "s th" per line
// Everything proved for each closed cell (s,th): from the centre up to a time by which EVERY star of the cell
// has met Y=0 or t=pi+atan K0:   Zs-V>0, V+sY>0, q^2>0, r(t)>0, c*P/n<kappa(=1), and c>=cmin(=0).
#include "capd/capdlib.h"
#include <fstream>
#include <functional>
#include <memory>
using namespace capd; using namespace std;
typedef interval Iv; typedef autodiff::Node Nd;
enum {V_,Y_,T_,O_,C_,R_,S_,H_,NN};
static double L(const Iv&a){return a.leftBound();} static double U(const Iv&a){return a.rightBound();}
// vector field d/dx, x=ln r. state V,Y,t,Om,c,rho,s,th
static void field(Nd, Nd u[], int, Nd f[], int, Nd[], int){
  Nd V=u[V_],Y=u[Y_],Om=u[O_],c=u[C_],rho=u[R_],s=u[S_],th=u[H_];
  Nd Z=1-th+Y, W=Z+s*Y, q=sqrt(1-2*s*rho*V), nn=(V+s*Y)/q, n=s*rho*nn, a=q+n, zv=Z-V;
  Nd Pn=s*(2*Y/nn-rho*nn), zn=zv/nn, Nn=Pn+zn, kn=rho*nn;      // P/n, (z-v)/n, N/n, k0 n
  Nd S=sin(u[T_]),C=cos(u[T_]), SS=S*S, CC=C*C, SC=S*C, a2=a*a, n2=n*n;
  Nd bs=2*s*s*rho*Y, m=1-2*n2;                                 // 2y
  Nd r=(1+bs)*SS+m*SC+2*CC;
  Nd rn=(4*CC-4*n2*SC-2*a2*SS)/r, ra=(n/a)*((a2+n2)*SS-m*SC-2*CC)/r;
  Nd zpz=(2*Z-kn*W/q)/zv;                                      // z'/(z-v)
  f[V_]=Z-3*V;
  f[Y_]=-(kn*W)/q;
  f[T_]=(r/a-2*Nn*SC)/q;
  f[O_]=(kn*(nn*q+W)/zv+Om*(3*q-kn-2*a+4*n+Nn-2*q*zpz)-Pn*Om*Om)/q;
  f[C_]=((1-c*Pn)*(rn+ra+Om)-c*(2*a-4*n-Nn+zn*rn))/q;
  f[R_]=2*rho; f[S_]=0*s; f[H_]=0*th;
}
static double kappa=1,cmin=0; static const Iv PI=Iv::pi();
static string why; static bool L10; // L10: does Lemma 10's condition hold as well on all enclosures so far?
struct Rec{double cPn=-1e9,c=1e9,zv=1e9,r=1e9;}; static Rec best,cur; // cur: this run; best: worst values over successful cells only
static bool conds(const IVector&E){
  Iv V=E[V_],Y=E[Y_],c=E[C_],rho=E[R_],s=E[S_],th=E[H_];
  Iv q2=Iv(1)-Iv(2)*s*rho*V; if(!(L(q2)>0)){why="q";return false;} Iv q=sqrt(q2);
  Iv num=V+s*Y; if(!(L(num)>0)){why="nn";return false;} Iv nn=num/q,n=s*rho*nn,a=q+n;
  Iv zv=Iv(1)-th+Y-V; if(!(L(zv-V/Iv(2))>0)){why="zv";return false;}
  Iv S=sin(E[T_]),C=cos(E[T_]),SS=sqr(S),CC=sqr(C),SC=S*C; Iv n2=sqr(n);
  // second enclosure of S*C through sin(2t)/2, and of r; intersect
  Iv SC2=sin(Iv(2)*E[T_])/Iv(2); Iv x; if(intersection(SC,SC2,x))SC=x;
  Iv r=(Iv(1)+Iv(2)*s*s*rho*Y)*SS+(Iv(1)-Iv(2)*n2)*SC+Iv(2)*CC; if(!(L(r)>0)){why="r";return false;}
  Iv Pn=s*(Iv(2)*Y/nn-rho*nn);
  Iv cp=c*Pn; if(!(U(cp)<kappa)){why="I1";return false;}
  if(!(L(c)>=cmin)){why="I2";return false;}     // c>=0 everywhere, which contains (I2)
  if(U(cp)>cur.cPn)cur.cPn=U(cp); if(L(c)<cur.c)cur.c=L(c); if(L(zv)<cur.zv)cur.zv=L(zv); if(L(r)<cur.r)cur.r=L(r);
  if(L10&&U(Iv(2)*Y-rho*sqr(nn))>0){ // T1 cos^2 t/(s^2 rho) = b(2CC-a^2SS) + rho nn^2[2(1-beta)SC+SS(4a^2-2 n^2)], b=2Y+rho nn^2, >0 whenever Y>=0,P>0 if both brackets>0
    Iv y=s*s*rho*Y,be=Iv(2)*y+n2,a2=sqr(a); Iv A=Iv(2)*CC-a2*SS,B=Iv(2)*(Iv(1)-be)*SC+SS*(Iv(4)*a2-Iv(2)*n2);
    bool ok=(L(A)>0&&L(B)>0); if(!ok){ // P>0 gives 0<rho nn^2<2Y, i.e. ratio e=rho nn^2/(2Y) in (0,1): need A(1+e)+B e>0 at e=0..1: linear in e
      ok=(L(A)>0&&L(Iv(2)*A+B)>0); if(!ok){ double e0=0; if(L(Y)>0){e0=L(rho*sqr(nn)/(Iv(2)*Y)); if(e0<0)e0=0;} if(e0<=1)ok=L(A*(Iv(1)+Iv(e0))+B*Iv(e0))>0&&L(Iv(2)*A+B)>0; else ok=true; } }
    if(!ok)L10=false; }
  return true;
}
static bool ended(const IVector&E){ // every point of E is past one of the two events
  if(U(E[Y_])<0){why="Y";return true;}
  Iv V=E[V_],Y=E[Y_],rho=E[R_],s=E[S_]; Iv q2=Iv(1)-Iv(2)*s*rho*V; if(!(L(q2)>0))return false; Iv q=sqrt(q2);
  Iv num=V+s*Y; if(!(L(num)>0))return false; Iv nn=num/q,n=s*rho*nn; // n-2a=-n-2q
  Iv K0=Iv(2)*s*Y/(nn*q)-n/q-Iv(2);
  if(L(E[T_]-PI-atan(K0))>0){why="T";return true;} return false; }
static IMap*vf; static unique_ptr<IOdeSolver> sol; static int ORDER=6; static double RHO0=1./128,HMAX=1./8; static bool dbg=false; static long nsteps=0; static double RATIO=2;
// ---- centre: U=(V,Y,t,Om,c)=U0(th)+rho*W, W in box; show the box attracts for 0<rho<=RHO0
static bool centre(const Iv&s,const Iv&th,IVector&W){
  IVector P0(NN); P0[V_]=Iv(1)/Iv(3);P0[Y_]=th;P0[T_]=PI/Iv(4);P0[O_]=Iv(0);P0[C_]=Iv(1)/Iv(2);P0[R_]=Iv(0);P0[S_]=s;P0[H_]=th;
  Iv RR(0,RHO0); W=IVector(5);
  auto hull=[&](const IVector&W){IVector B=P0;for(int i=0;i<5;i++)B[i]=P0[i]+RR*W[i];B[R_]=RR;return B;};
  for(int it=0;it<60;it++){
    IMatrix D=vf->derivative(hull(W)); IVector N(5); bool ok=true;
    for(int i=0;i<5;i++){Iv g=D[i][R_];for(int j=0;j<5;j++)if(j!=i)g+=D[i][j]*W[j]; Iv d=Iv(2)-D[i][i]; if(!(L(d)>0)){why="cd";return false;} N[i]=g/d;
      // strict inward flow on both faces: W_i' = g + (D_ii-2) W_i
      if(!(U(g-d*W[i].right())<0&&L(g-d*W[i].left())>0))ok=false;}
    if(ok&&it>0)return true;
    for(int i=0;i<5;i++){ Iv h=intervalHull(N[i],N[i]); double w=(U(h)-L(h))*0.02+1e-6; W[i]=Iv((Iv(L(h))-Iv(w)).leftBound(),(Iv(U(h))+Iv(w)).rightBound()); }
  }
  why="centre";return false; }
static double tEnd; static ostream*pr=nullptr;
static bool run(double s0,double s1,double h0,double h1){
  sol=make_unique<IOdeSolver>(*vf,ORDER); // fresh solver: a cell's result doesn't depend on earlier cells
  Iv s(s0,s1),th(h0,h1); IVector W; L10=true; if(!centre(s,th,W))return false;
  { IVector B(NN); Iv RR(0,RHO0); B[V_]=Iv(1)/Iv(3)+RR*W[0];B[Y_]=th+RR*W[1];B[T_]=PI/Iv(4)+RR*W[2];B[O_]=RR*W[3];B[C_]=Iv(1)/Iv(2)+RR*W[4];B[R_]=RR;B[S_]=s;B[H_]=th;
    if(!conds(B)){why="c:"+why;return false;} if(dbg)cout<<"W="<<W<<endl; }
  // start set at rho=RHO0: x + C r0 + r
  IVector x(NN),r0(NN),r(NN); IMatrix C(NN,NN),B=IMatrix::Identity(NN); Iv R(RHO0);
  IVector X(NN); Iv ms=s.mid(),mh=th.mid(); X[V_]=Iv(1)/Iv(3)+R*W[0];X[Y_]=mh+R*W[1];X[T_]=PI/Iv(4)+R*W[2];X[O_]=R*W[3];X[C_]=Iv(1)/Iv(2)+R*W[4];X[R_]=R;X[S_]=ms;X[H_]=mh;
  for(int i=0;i<NN;i++){x[i]=X[i].mid();r[i]=X[i]-x[i];} r0[S_]=s-ms;r0[H_]=th-mh; C[S_][S_]=Iv(1);C[H_][H_]=Iv(1);C[Y_][H_]=Iv(1);
  C0HOTripletonSet set(x,C,r0,B,r); double t=0; IVector E0(set); if(ended(E0)){tEnd=0;return true;}
  double h=HMAX/2;
  while(t<6){ C0HOTripletonSet prev(set); bool ok=false;
    for(;h>=HMAX/64;h*=0.5){ if(ok)break; set=prev; nsteps++;
      try{ sol->setStep(Iv(h)); set.move(*sol); const IVector&E=set.getLastEnclosure(); bool fin=true; for(int i=0;i<NN;i++)if(!(U(E[i])<1e6&&L(E[i])>-1e6))fin=false;
        if(fin&&conds(E)){ok=true;break;} if(!fin)why="big"; }
      catch(exception&e){why="exc";sol=make_unique<IOdeSolver>(*vf,ORDER);} 
      IVector P(prev); if(!conds(P))return false; /* hopeless already at a point in time */ }
    if(!ok)return false; t+=sol->getStep().rightBound(); if(h<HMAX)h*=2; // CAPD may take a smaller step than asked; t is only a label, the true position is the component rho
    IVector E(set); if(dbg)cout<<t<<" "<<h<<" "<<E<<endl;
    if(pr){*pr<<t;for(int i=0;i<6;i++)*pr<<" "<<L(E[i])<<" "<<U(E[i]);*pr<<"\n";}
    if(ended(E)){tEnd=t;return true;} }
  why="noend";return false; }
int main(int c,char**v){ cout.precision(17); if(getenv("HMAX"))HMAX=atof(getenv("HMAX")); if(getenv("ORD"))ORDER=atoi(getenv("ORD")); if(getenv("RATIO"))RATIO=atof(getenv("RATIO")); if(getenv("RHO0"))RHO0=atof(getenv("RHO0"));
  vf=new IMap(field,NN,NN,0); sol=make_unique<IOdeSolver>(*vf,ORDER);
  // sanity: rounding really is directed in this build
  { Iv a(1.),b(3.);Iv q=a/b; volatile double d=1.0/3.0; if(!(L(q)<U(q)&&L(q)<=d&&d<=U(q)&&L(q*b)<1&&U(q*b)>1)){cerr<<"rounding broken\n";return 9;} }
  if(string(v[1])=="-t"){dbg=true;cout<<run(atof(v[2]),atof(v[3]),atof(v[4]),atof(v[5]))<<" "<<why<<" steps "<<nsteps<<" L10="<<L10<<endl;return 0;}
  if(string(v[1])=="-p"){ifstream in(v[2]);double s,h;ofstream o(v[3]);o.precision(17);pr=&o;while(in>>s>>h){o<<"# "<<s<<" "<<h<<"\n";bool ok=run(s,s,h,h);o<<"end "<<ok<<" "<<why<<"\n";}return 0;}
  int i0=atoi(v[1]),i1=atoi(v[2]),n=atoi(v[3]),md=atoi(v[4]); ofstream leaf(v[5]); leaf.precision(17); if(c>6)kappa=atof(v[6]); if(c>7)cmin=atof(v[7]);
  if(n&(n-1)){cerr<<"n must be a power of 2\n";return 2;} // cell corners are then exact dyadic doubles
  long good=0,bad=0,l10=0,runs=0; clock_t T0=clock(); std::map<string,long> wh;
  function<void(double,double,double,double,int)> rec=[&](double s0,double s1,double h0,double h1,int d){
    runs++; bool ok=false; cur=Rec(); try{ok=run(s0,s1,h0,h1);}catch(exception&e){why=string("exc:")+e.what();sol=make_unique<IOdeSolver>(*vf,ORDER);}
    if(ok){best.cPn=std::max(best.cPn,cur.cPn);best.c=std::min(best.c,cur.c);best.zv=std::min(best.zv,cur.zv);best.r=std::min(best.r,cur.r);good++;l10+=L10;leaf<<"C "<<s0<<" "<<s1<<" "<<h0<<" "<<h1<<" "<<why<<" "<<tEnd<<" "<<(L10?1:0)<<endl;return;}
    wh[why]++; if(d>=md){bad++;leaf<<"F "<<s0<<" "<<s1<<" "<<h0<<" "<<h1<<" "<<why<<endl;return;}
    if((s1-s0)>(h1-h0)*RATIO){double m=.5*(s0+s1);rec(s0,m,h0,h1,d+1);rec(m,s1,h0,h1,d+1);}else{double m=.5*(h0+h1);rec(s0,s1,h0,m,d+1);rec(s0,s1,m,h1,d+1);} };
  for(int i=i0;i<i1;i++)rec(double(i)/n,double(i+1)/n,0,1,0);
  cout<<"strips "<<i0<<".."<<i1<<"/"<<n<<" kappa="<<kappa<<" cmin="<<cmin<<" good="<<good<<" FAILED="<<bad<<" lemma10_too="<<l10<<" runs="<<runs<<" steps="<<nsteps<<" cpu="<<double(clock()-T0)/CLOCKS_PER_SEC<<" worst(good cells): max cP/n="<<best.cPn<<" min c="<<best.c<<" min Zs-V="<<best.zv<<" min r="<<best.r<<" splits:";
  for(auto&w:wh)cout<<" "<<w.first<<"="<<w.second; cout<<endl; return bad?1:0; }
