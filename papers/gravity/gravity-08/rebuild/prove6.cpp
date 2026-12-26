// Rigorous check of V(C0) with CAPD (interval Taylor + Lohner doubleton sets).
// usage: prove k chart maxdepth order h [shard nshards] ; chart: I A B0 B1 N
#include "capd/capdlib.h"
#include <fstream>
#include <functional>
#include <memory>
using namespace capd; using namespace std;
static inline double mx(double a,double b){return a>b?a:b;}
typedef interval Iv;
static Iv dec(const char*s){ // exact enclosure of a decimal string a.b via integers
  string t(s);bool neg=t[0]=='-';if(neg)t=t.substr(1);size_t p=t.find('.');double den=1;string d=t;if(p!=string::npos){d=t.substr(0,p)+t.substr(p+1);for(size_t i=p+1;i<t.size();i++)den*=10;}
  Iv r=Iv(stod(d))/Iv(den);return neg?-r:r;}
static int KK;static Iv k0,s3,J0,Jv; static vector<Iv> M,c,p,sl; static vector<double> Md;
static Iv Cseg(int s,Iv m){return c[s]+sl[s]*(m-M[s]);}
struct Ini{IVector u;};
struct ChartOut{bool discard;int nmodes;};
// initial state as rational maps of 2 params
static IMap *fld,*Qm; struct IFn{IMap m;IFn(const string&s):m(s,1){} void setParameter(const char*n,Iv v){m.setParameter(n,v);} Iv operator()(const IVector&x)const{return m(x)[0];} IVector gradient(const IVector&x)const{IMatrix D=m.derivative(x);IVector g(D.numberOfColumns());for(int i=0;i<(int)g.dimension();i++)g[i]=D[0][i];return g;}}; static IFn *Pf,*Qf,*G1,*G5;
static string core(){ // from C,rho,z,a,b to state
 return "";}
static string mkmap(const string&C,const string&rho,const string&z,const string&a,const string&b,const string&vars){
 string E="(1/(1-2*("+C+")))",g="(("+C+")*"+E+")",X="(("+rho+")*"+g+")";
 string lv="(("+a+")-("+b+")*("+rho+")*"+E+"*"+E+")",lz="(("+b+")*("+rho+")*(1-("+rho+"))*"+g+")",lx="("+b+")";
 string f0="(("+z+")-("+C+"))",f2="(2-k*"+g+")",f3="(-("+g+"*"+g+"+4*("+C+")*"+E+")+"+X+"*(3-"+g+"-("+z+")*"+E+")+k*"+X+"*("+g+"-"+X+"))";
 string ly="(("+lv+"*"+f0+"+"+lz+"*"+f2+"+"+lx+"*"+f3+")/"+g+")";
 return "par:k,J,c0,c1,s,m0,p0,p1,p2,p3,p4,p5,j0;var:"+vars+";fun:"+C+",0,1,"+X+","+lv+","+ly+","+lz+","+lx+","+z+";";}
static void setp(IMap&m,int seg){const char*n[]={"k","J","c0","s","m0"};m.setParameter("k",k0);m.setParameter("J",J0);m.setParameter("c0",c[seg]);m.setParameter("c1",c[0]);m.setParameter("s",sl[seg]);m.setParameter("m0",M[seg]);m.setParameter("j0",-Jv);
 for(int i=0;i<6;i++){string q="p";q+=char('0'+i);m.setParameter(q,i<(int)p.size()?p[i]:Iv(0.));}}
static int NN=9;static double HH;static int ORD;static const double TMAX=6;
static Iv ival(double a,double b){return Iv(a,b);}
static string why;static bool dbg=false;static double AS=0.0625;
// run a tile; returns true if P>0 on (0,t1] certified with exit
static long nsteps=0; static double maxT=0;
static bool run(IMap&ini,const IVector&box,bool startNonneg){
 const int np=box.dimension(); IVector m(np),dp(np);for(int i=0;i<np;i++){Iv a=box[i];m[i]=a.mid();dp[i]=a-m[i];}
 IVector x=ini(m); IMatrix D=ini.derivative(box); 
 IVector xm(NN),rr(NN),r0(NN);IMatrix Cm(NN,NN),B=IMatrix::Identity(NN);
 for(int i=0;i<NN;i++){xm[i]=x[i].mid();rr[i]=x[i]-xm[i];for(int j=0;j<np;j++){Iv mm=D[i][j].mid();Cm[i][j]=mm;rr[i]+=(D[i][j]-mm)*dp[j];}}
 for(int j=0;j<np;j++)r0[j]=dp[j];
 auto solp=make_unique<IOdeSolver>(*fld,ORD); C0Rect2Set set(xm,Cm,r0,B,rr);
 Iv Ps(0.); double t=0; bool Qnn=startNonneg; // Qnn: P'>=0 proven at the start of the step
 Iv Qs=set.evalAt(*Qf);
 // invariant: P>0 at step start (P=0 exactly at t=0); Ps, Qs enclose P,P' there.
 double h=HH/16; C0Rect2Set prev(set);
 for(int n=0;t<TMAX;n++){ bool ok=false; prev=set; double hh=h;
 for(;;hh*=0.5){ if(hh<HH/200){why=why==""?"small":why;return false;}
  set=prev; IVector U(set); {double big=0;for(int i=0;i<NN;i++)big=mx(big,mx(U[i].rightBound(),-U[i].leftBound()));if(!(big<1e5)){why="big";return false;}}
  why="v";if(!(U[0].rightBound()*(1+2.5*hh)<0.4995))continue; solp->setStep(Iv(hh)); nsteps++; why="";
  try{set.move(*solp);}catch(exception&e){why="exc";solp=make_unique<IOdeSolver>(*fld,ORD);if(dbg)cout<<e.what()<<endl;continue;}
  const IVector&E=set.getLastEnclosure();
  {bool bad=!(E[0].rightBound()<0.4999);for(int i=0;i<NN;i++)if(!(E[i].rightBound()<1e6&&E[i].leftBound()>-1e6))bad=true;if(bad){why="v";continue;}}
  IVector fE=(*fld)(E);
  for(int m=1;m<=8&&!ok;m*=(m==1?4:2)){ // m substeps; u(tau) in U+[tau_j,tau_j+1]*f(E), intersected with E
   ok=true; double de=hh/m; double pl=Ps.leftBound(); bool nn=Qnn; Iv Qc=Qs; bool strict=(n>0);
   for(int l=0;l<m&&ok;l++){ Iv tau(l*de,(l+1)*de); IVector Ej(NN);for(int i=0;i<NN;i++)if(!intersection(E[i],U[i]+tau*fE[i],Ej[i])){ok=false;break;}
    IVector q(1);IMatrix dq(1,NN);q=(*Qm)(Ej,dq);IVector fe=(*fld)(Ej);Iv dd(0.);for(int i=0;i<NN;i++)dd+=dq[0][i]*fe[i];
    double ql=Qc.leftBound(); if(nn&&ql<0)ql=0;
    double dl=mx(q[0].leftBound(),(Iv(ql)+Iv(0,de)*dd).leftBound());
    if(dl>0||(ql>=0&&dd.leftBound()>0)){ strict=true; double p2=(Iv(pl)+Iv(de)*Iv(dl)).leftBound(); if(p2>pl)pl=p2; }
    else { double p2=(Iv(pl)+Iv(0,de)*Iv(dl)).leftBound(); if(!(p2>0)){ok=false;break;} pl=p2; }
    double qe=(Iv(ql)+Iv(de)*dd).leftBound(); if(q[0].leftBound()>qe)qe=q[0].leftBound(); nn=(nn&&dd.leftBound()>=0)||qe>=0; Qc=Iv(qe,mx(qe,1e300)); }
   if(ok&&!strict)ok=false;
   if(ok){ Iv Pn=set.evalAt(*Pf); if(Pn.leftBound()>pl)pl=Pn.leftBound(); Ps=Iv(pl,mx(pl,1e300)); Qs=set.evalAt(*Qf); Qnn=nn||Qs.leftBound()>=0; if(dbg)cout<<t+hh<<" m="<<m<<" P>="<<pl<<" "<<Pn<<" Q="<<Qs<<"\n     "<<IVector(set)<<endl; }
  }
  if(ok)break; why=n==0?"start":"P";
  if(n>0&&Ps.leftBound()<=0&&hh<HH/16){why="Ps";return false;}
 }
 t+=hh; h=mx(-HH,-2*hh)*-1;
  // exit test at time t: some single reachable-set constraint violated on the whole set
  IVector w(set); auto nn=[](Iv a){double l=a.leftBound(),q=a.rightBound();if(l<0)l=0;return Iv(l,mx(l,q));};
  Iv v=w[0],Yy=w[1],Zz=w[2],e,Xx,XmG; Iv den=Iv(1.)-Iv(2.)*v; if(!(den.leftBound()>0))continue;
  if(NN==9)e=nn(w[8]); else e=nn(w[8])*nn(w[9]); // zeta (constant along the flow) is >=0 at every domain point
  Iv y=e*Yy,z=e*Zz,g=(v+y)/den; if(NN==9){Xx=w[3];XmG=Xx-g;}else{XmG=nn(w[8])*w[3];Xx=g+XmG;}
  bool ex=false; const char*wy="";
  if((v-z/Iv(3.)).rightBound()<0)ex=true;
  if((Zz-k0*Yy).rightBound()<0)ex=true; // zeta>0 in the domain: sign z-k0*y = sign Z-k0*Y
  Iv qq=sqrt(den); if(Yy.leftBound()>=0&&v.leftBound()>0&&(y*(Iv(1.)-qq)-v*(Iv(3.)*qq-Iv(1.))).leftBound()>=0)ex=true;
  if(!ex&&NN==10){ if(set.evalAt(*G1).rightBound()<0)ex=true; else { Iv x3=set.evalAt(*G5); if((x3-s3).leftBound()>0&&XmG.leftBound()>0)ex=true; } } // mean-value (correlation-aware) forms of v<z/3 and X>3s
  if(Xx.rightBound()<=0)ex=true;
  if((Xx-s3).leftBound()>0&&XmG.leftBound()>0)ex=true;
  if(ex){maxT=mx(maxT,t);return true;}
 }
 why="noexit";return false;}
int main(int argc,char**argv){ cout.precision(17);
 // prove5 parfile chart maxdepth order h shard nshards leaf ; the cap is the whole interval S=[s,s+1e-9]
 if(getenv("AS"))AS=atof(getenv("AS")); KK=0; string ch=argv[2];int maxd=atoi(argv[3]);ORD=atoi(argv[4]);HH=atof(argv[5]);int sh=argc>6?atoi(argv[6]):0,ns=argc>7?atoi(argv[7]):1; ofstream leaf(argc>8?argv[8]:"/dev/null");leaf.precision(17);
 { ifstream in(argv[1]); vector<string> t; string q; while(in>>q)t.push_back(q); if(t.size()<9)return 2; int n=stoi(t[7]); if((int)t.size()!=8+n||n>6)return 2;
  Iv S=dec(t[0].c_str()); S=Iv(S.leftBound(),(S+dec("0.000000001")).rightBound()); k0=Iv(1.)/S; s3=Iv(3.)*S; J0=dec(t[2].c_str());
  M={Iv(0.),dec(t[3].c_str()),dec(t[4].c_str())}; Md={0,stod(t[3]),stod(t[4])}; c={dec(t[1].c_str()),dec(t[5].c_str()),dec(t[6].c_str())}; for(int i=0;i<n;i++)p.push_back(dec(t[8+i].c_str())); }
 for(int i=0;i<2;i++)sl.push_back((c[i+1]-c[i])/(M[i+1]-M[i])); Jv=J0*M[2]/(Iv(1.)-M[2]);
 string pre="par:k;var:v,Y,Z,X,p,q,r,s,e;fun:";
 string E="(1/(1-2*v))",g="((v+e*Y)*"+E+")",W="(Y+Z)",gv="("+E+"*(1+2*"+g+"))",Hh="("+g+"*"+g+"+(4*v+2*e*Y)*"+E+")",L="(3-"+g+"-e*"+W+"*"+E+")";
 string m30="(-(2*"+g+"*"+gv+"+4*"+E+"+2*(4*v+2*e*Y)*"+E+"*"+E+")-X*("+gv+"+2*e*"+W+"*"+E+"*"+E+")+k*X*"+gv+")";
 string m31="(e*"+E+"*(-2*"+g+"-2-2*X+k*X))",m32="(-e*X*"+E+")",m33="("+L+"+k*("+g+"-2*X))";
 string F=pre+"v-e*Z,-2*Y+"+W+"*"+g+",-2*Z+k*"+W+"*"+g+","+Hh+"-X*"+L+"-k*X*("+g+"-X),"
  "-p-"+W+"*"+gv+"*(q+k*r)+"+m30+"*s,"
  "(2-"+g+"-e*"+W+"*"+E+")*q-k*("+g+"+e*"+W+"*"+E+")*r+"+m31+"*s,"
  "e*p-"+g+"*q+(2-k*"+g+")*r+"+m32+"*s,"+m33+"*s,0;";
 // outward dg/dx
 string gd="("+gv+"*(e*Z-v)+e*"+E+"*(2*Y-"+W+"*"+g+"))";
 string e1x="(e*X*"+E+"*"+W+"*"+g+"+X*X*"+L+"+("+g+"-2*X)*"+Hh+"-X*"+gd+")";
 string Q=pre+"e*"+W+"*"+g+"*p-"+W+"*"+g+"*"+g+"*q-"+W+"*("+gd+"-"+g+"*"+g+")*r-"+e1x+"*s;";
 string Ps=pre+W+"*"+g+"*r-X*("+g+"-X)*s;";
 fld=new IMap(F,1);Qm=new IMap(Q,2);Pf=new IFn(Ps);Qf=new IFn(Q);Qf->setParameter("k",k0); fld->setParameter("k",k0);Qm->setParameter("k",k0);Pf->setParameter("k",k0);
 if(ch!="I"){ NN=10; delete fld;delete Qm;delete Pf;delete Qf; string p2="par:k;var:v,Y,Z,n,p,q,r,s,d,D;fun:"; // X=g+d*n, zeta=d*D
  string e="(d*D)",E="(1/(1-2*v))",g="((v+"+e+"*Y)*"+E+")",W="(Y+Z)",gv="("+E+"*(1+2*"+g+"))",X="("+g+"+d*n)",L="(3-"+g+"-"+e+"*"+W+"*"+E+")";
  string fn="(-D*"+W+"*"+gv+"+n*"+L+"-k*"+X+"*n)";
  string a41="(-4*D*"+W+"*"+E+"*"+gv+"-n*("+gv+"*(1+k)+2*"+e+"*"+W+"*"+E+"*"+E+"))",a42="(-D*("+gv+"+2*"+e+"*"+W+"*"+E+"*"+E+")-n*"+e+"*"+E+"*(2+k))",a43="(-D*"+gv+"-n*"+e+"*"+E+")",a44="("+L+"-k*"+g+"-2*k*d*n)";
  string F2=p2+"v-"+e+"*Z,-2*Y+"+W+"*"+g+",-2*Z+k*"+W+"*"+g+",-"+fn+",-p-"+W+"*"+gv+"*(q+k*r)+"+a41+"*s,(2-"+g+"-"+e+"*"+W+"*"+E+")*q-k*("+g+"+"+e+"*"+W+"*"+E+")*r+"+a42+"*s,"+e+"*p-"+g+"*q+(2-k*"+g+")*r+"+a43+"*s,"+a44+"*s,0,0;";
  string gd="("+gv+"*("+e+"*Z-v)+"+e+"*"+E+"*(2*Y-"+W+"*"+g+"))";
  string e1n="(-"+a43+"*"+W+"*"+g+"-"+a44+"*"+X+"*n+"+X+"*"+fn+"+n*"+gd+"+d*n*"+fn+")";
  string Q2=p2+e+"*"+W+"*"+g+"*p-"+W+"*"+g+"*"+g+"*q-"+W+"*("+gd+"-"+g+"*"+g+")*r-"+e1n+"*s;";
  string P2=p2+W+"*"+g+"*r+"+X+"*n*s;";
  fld=new IMap(F2,1);Qm=new IMap(Q2,2);Pf=new IFn(P2);G1=new IFn(p2+"v-d*D*Z/3;");G5=new IFn(p2+X+";");G1->setParameter("k",k0);G5->setParameter("k",k0);Qf=new IFn(Q2);fld->setParameter("k",k0);Qm->setParameter("k",k0);Pf->setParameter("k",k0);Qf->setParameter("k",k0); }
 // charts
 vector<IMap*> modes; // modes[0] combined; or modes[1..2] separate a-only,b-only
 // strip file: jS w q0..q5 ; chart S: J=-x, theta=Q(x)+y, x in[0,jS], |y|<=w. N tiles inside the strip are delegated to S.
 bool strip=false; double jS=0,wS=0; vector<Iv> qq; if(getenv("STRIP")){ifstream in(getenv("STRIP"));string a,b,q;in>>a>>b;jS=stod(a);wS=stod(b);while(in>>q)qq.push_back(dec(q.c_str()));if(qq.size()!=6)return 3;strip=true;}
 auto Qi=[&](Iv x){Iv r(0.),d(0.),m=x.mid(),rm(0.);for(int i=5;i>=0;i--){d=d*x+r;r=r*x+qq[i];rm=rm*m+qq[i];}Iv o;intersection(r,rm+d*(x-m),o);return o;};
 double lo[2],hi[2]; string C,rho,z,a,b; int seg=0;
 string pj="(x-j0)"; // u=J-Jv=-x+|Jv| -> j0-x
 string uu="(j0-x)";
 if(ch=="I"){C="c1+x";rho="0";z="3*(c1+x)*y";a="0";b="1";lo[0]=0;hi[0]=4./9-c[0].leftBound()+1e-12;lo[1]=0;hi[1]=1;}
 // sheet II: (C,D,delta,eta) and gradient (Pv,Pn,PZ) of C-c(J), J=-X*Z*D/eta
 auto map2=[&](const string&C,const string&Dd,const string&de,const string&n,const string&Pv,const string&Pn,const string&PZ){
  string E="(1/(1-2*"+C+"))",g="("+C+"*"+E+")",z="("+Dd+"*"+de+")",X="("+g+"+"+de+"*"+n+")";
  string f0="("+z+"-"+C+")",f2="(2-k*"+g+")",fn="(-"+Dd+"*"+E+"*(1+2*"+g+")+"+n+"*(3-"+g+"-"+z+"*"+E+")-k*"+X+"*"+n+")";
  string ly="(("+Pv+"*"+f0+"+"+PZ+"*"+f2+"+"+Pn+"*"+fn+")/"+g+")";
  return "par:k,J,c0,c1,s,m0,p0,p1,p2,p3,p4,p5,j0,q0,q1,q2,q3,q4,q5;var:x,y;fun:"+C+",0,1,"+n+","+Pv+","+ly+","+PZ+","+Pn+","+de+","+Dd+";";};
 string init;
 if(ch=="I")init=mkmap(C,rho,z,a,b,"x,y");
 else if(ch!="N"&&ch!="S"){ string Mm,Dd,de; 
  if(ch=="A"){Mm="(x*(1-y)/(J-x*y))";Dd="x";de="y";lo[0]=0;hi[0]=0.0625;lo[1]=0;hi[1]=1;} // x=D,y=delta
  else if(ch=="R"){Mm="x";string zz="(p0+x*(p1+x*p2)+y)";Dd="(J*x+"+zz+"*(1-x))";de="("+zz+"/"+Dd+")";lo[0]=0;hi[0]=0.0625;lo[1]=-1./512;hi[1]=1./512;}
  else {seg=ch=="B0"?0:1;Mm="x";Dd="(J*x+y*(1-x))";de="(y/"+Dd+")";lo[0]=seg?nextafter(Md[1],0):0;hi[0]=nextafter(Md[seg+1],10);lo[1]=0;hi[1]=1.0625;} // x=M,y=zeta
  string C="(c0+s*("+Mm+"-m0))",E="(1/(1-2*"+C+"))",g="("+C+"*"+E+")",n="(-"+g+"*(1-"+Mm+"))",X="("+g+"*(1-"+de+"*(1-"+Mm+")))",ka="((-s)*"+Dd+"/(J*"+g+"))";
  init=map2(C,Dd,de,n,"(1+"+ka+"*(1-"+Mm+")*"+E+"*"+E+")",ka,"("+ka+"*(1-"+Mm+")*"+X+")"); }
 else { string pc="(p0+"+uu+"*(p1+"+uu+"*(p2+"+uu+"*(p3+"+uu+"*(p4+"+uu+"*p5)))))",dc="(p1+"+uu+"*(2*p2+"+uu+"*(3*p3+"+uu+"*(4*p4+"+uu+"*5*p5))))";
  string E="(1/(1-2*"+pc+"))",g="("+pc+"*"+E+")",n="("+g+"/(1-y))"; lo[0]=0;hi[0]=(-Jv).rightBound();lo[1]=0;hi[1]=1;
  string th="y"; if(ch=="S"){if(!strip)return 4; th="(q0+x*(q1+x*(q2+x*(q3+x*(q4+x*q5))))+y)"; hi[0]=jS;lo[1]=-wS;hi[1]=wS; n="("+g+"/(1-"+th+"))";}
  init=map2(pc,"x",th,n,"(1+"+dc+"*"+E+"*"+E+"*x*(1-"+th+")/"+g+")","(-"+dc+"*x*(1-"+th+")*(1-"+th+")/"+g+")","("+dc+"*x)"); }
 IMap comb(init,1);setp(comb,seg); if(ch=="S")for(int i=0;i<6;i++)comb.setParameter(string("q")+char('0'+i),qq[i]); const Iv Z0=dec("0.726514"),Z1=dec("0.1137"),Z2=dec("-0.107"); if(ch=="R"){comb.setParameter("p0",Z0);comb.setParameter("p1",Z1);comb.setParameter("p2",Z2);}
 long good=0,bad=0,disc=0,runs=0,fb=0;std::map<string,long>wh; clock_t T0=clock();
 // discard test: true if whole tile lies outside the boundary domain
 auto cval=[&](Iv x,Iv y)->Iv{ if(ch=="I")return c[0]+x; if(ch=="A")return c[0]+sl[0]*x*(Iv(1.)-y)/(J0-x*y); if(ch[0]=='B'||ch=="R")return Cseg(seg,x); Iv u=-Jv-x,r(0.);Iv um=-Jv-x.mid();Iv pm(0.),pd(0.);for(int i=(int)p.size()-1;i>=0;i--){pd=pd*u+r;r=r*u+p[i];pm=pm*um+p[i];}Iv mv=pm+pd*(-(x-x.mid()));Iv o;intersection(r,mv,o);return o;};
 function<void(double,double,double,double,int)> rec=[&](double x0,double x1,double y0,double y1,int d){
  if(d==6&&ns>1){ // shard by a hash of the subtile index
    long ix=(long)floor((x0-lo[0])/(hi[0]-lo[0])*8+.5)*8+(long)floor((y0-lo[1])/(hi[1]-lo[1])*8+.5); if((ix%ns)!=sh)return; }
  Iv X(x0,x1),Y(y0,y1); bool out=false; Iv Cc,gg; bool have=false; if(d>=6){Cc=cval(X,Y); if(Cc.rightBound()<0.49){gg=Cc/(Iv(1.)-Iv(2.)*Cc);have=true;}}
  if(have){
  if(ch[0]=='B'){ if((Y-Iv(3.)*Cc).leftBound()>0)out=true; Iv Dd=J0*X+Y*(Iv(1.)-X); if(ch=="B0"&&Dd.rightBound()<0.0625&&x1<0.9)out=true; if(x0>=1&&gg.rightBound()<s3.leftBound()&&(J0*X*gg-s3*Dd).leftBound()>0)out=true;}
  if(ch=="S"){ Iv th=Qi(X)+Y; if(gg.rightBound()<s3.leftBound()&&(gg-s3*(Iv(1.)-th)).leftBound()>0)out=true; if((X*th-Iv(3.)*Cc).leftBound()>0)out=true;}
  if(ch=="N"&&strip&&x1<=jS){Iv q=Qi(X); if((Iv(y0)-q).leftBound()>=-wS&&(Iv(y1)-q).rightBound()<=wS)out=true;}
  if(ch=="N"){ if(gg.rightBound()<s3.leftBound()&&(gg-s3*(Iv(1.)-Y)).leftBound()>0)out=true; if((X*Y-Iv(3.)*Cc).leftBound()>0)out=true;}
  if(ch=="I"&&(Cc*Iv(9.)-Iv(4.)).leftBound()>0)out=true;
  if(false){Iv zz=Z0+X*(Z1+X*Z2); if((Iv(y0)-zz).leftBound()>=-1./512&&(Iv(y1)-zz).rightBound()<=1./512)out=true;} }
  if(out&&d>=6){disc++;leaf<<"D "<<x0<<" "<<x1<<" "<<y0<<" "<<y1<<"\n";return;}
  int spl=(x1-x0)/(hi[0]-lo[0])*(ch=="S"?AS:1.)>=(y1-y0)/(hi[1]-lo[1])*0.999?0:1;
  if(d>=6){ bool ok=false;string w0="start"; IVector bx(2);bx[0]=X;bx[1]=Y; char tag='C'; bool sn=false;
   sn=(ch=="I"); // Sheet I: P'(0)=0 analytically
   auto tr=[&](IMap&m,const IVector&bx){runs++;try{return run(m,bx,sn);}catch(exception&e){why="exc";return false;}};
   if(ch=="N"&&y1>=1)w0="y1"; else {ok=tr(comb,bx);w0=why;}
   if(ok){good++;leaf<<tag<<" "<<x0<<" "<<x1<<" "<<y0<<" "<<y1<<"\n";return;}
   wh[w0]++;
   if(d>=maxd){bad++;leaf<<"F "<<x0<<" "<<x1<<" "<<y0<<" "<<y1<<" "<<w0<<"\n";if(bad<30)cout<<"FAIL "<<x0<<" "<<x1<<" "<<y0<<" "<<y1<<" "<<w0<<endl;return;} }
  if(spl==0){double m=.5*(x0+x1);rec(x0,m,y0,y1,d+1);rec(m,x1,y0,y1,d+1);}else{double m=.5*(y0+y1);rec(x0,x1,y0,m,d+1);rec(x0,x1,m,y1,d+1);}
 };
 if(argc>10){dbg=true;IVector b2(2);b2[0]=Iv(atof(argv[10]),atof(argv[11]));b2[1]=Iv(atof(argv[12]),atof(argv[13]));cout<<run(comb,b2,atoi(argv[14]))<<why<<endl;return 0;}
 if(getenv("REFINE")){ifstream in(getenv("REFINE"));double a,b,c,d;long q=0;while(in>>a>>b>>c>>d){if(q++%ns==sh)rec(a,b,c,d,7);}} else rec(lo[0],hi[0],lo[1],hi[1],0);
 cout<<argv[1]<<" chart "<<ch<<" shard "<<sh<<"/"<<ns<<" good="<<good<<" (separate "<<fb<<") discarded="<<disc<<" FAILED="<<bad<<" runs="<<runs<<" steps="<<nsteps<<" maxexit="<<maxT<<" cpu="<<double(clock()-T0)/CLOCKS_PER_SEC<<" splitreasons:";for(auto&q:wh)cout<<" "<<q.first<<"="<<q.second;cout<<endl;
}
