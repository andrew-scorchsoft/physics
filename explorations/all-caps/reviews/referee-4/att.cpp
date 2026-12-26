#include <bits/stdc++.h>
using namespace std; typedef double D; const D PI=M_PI;
mt19937_64 R; D U(D a,D b){return uniform_real_distribution<D>(a,b)(R);}
struct Eos{ vector<D> p,e,k,j; // layers from surface: p[i] lower pressure, e[i] eps just above p[i], k slope
 D eps(D P,int l)const{return e[l]+k[l]*(P-p[l]);} };
typedef array<D,3> S; // v,y,t
struct Aux{D q,a,n,P,N,g;};
Aux aux(D v,D y,D z){Aux o;o.q=sqrt(1-2*v);o.a=(1+y-v)/o.q;o.n=(v+y)/o.q;o.P=2*y-o.n*o.n;o.N=o.P+z-v;o.g=o.n/o.q;return o;}
D T0(D v,D y){Aux o=aux(v,y,0);return PI+atan((o.a*o.a-1-2*o.a*o.n)/(o.n*o.q));}
S rhs(const S&s,D z){Aux o=aux(s[0],s[1],z);D c=cos(s[2]),sn=sin(s[2]);
 D r=(1+2*s[1])*sn*sn+(1-2*o.n*o.n)*sn*c+2*c*c;
 return {z-s[0],2*s[1]-(s[1]+z)*o.g,(r/o.a-o.N/o.n*2*sn*c)/o.q};}
template<class F>S rk(const S&s,D x,D h,F zf){auto f=[&](const S&u,D X){return rhs(u,zf(u[1],X));};
 S a=f(s,x),b,c,d,t;for(int i=0;i<3;i++)t[i]=s[i]+h/2*a[i];b=f(t,x+h/2);for(int i=0;i<3;i++)t[i]=s[i]+h/2*b[i];c=f(t,x+h/2);
 for(int i=0;i<3;i++)t[i]=s[i]+h*c[i];d=f(t,x+h);for(int i=0;i<3;i++)t[i]=s[i]+h/6*(a[i]+2*b[i]+2*c[i]+d[i]);return t;}
struct Pt{D x,v,y,z,t;};
struct Out{D C,dt;bool uns;vector<Pt> pts;};
Out star(const Eos&E,D pc,D h){ int l=E.p.size()-1;while(E.p[l]>=pc)l--; D ec=E.eps(pc,l);
 D rho=1e-7; D x=.5*log(rho/(4*PI*ec)); // 4pi r^2 ec=rho
 S s={rho/3,rho*pc/ec,PI/4};Out o;o.uns=false;
 auto P=[&](D y,D X){return y*exp(-2*X)/(4*PI);};
 while(true){auto zf=[&](D y,D X){return 4*PI*exp(2*X)*E.eps(P(y,X),l);};
  D z=zf(s[1],x);o.pts.push_back({x,s[0],s[1],z,s[2]});
  if(s[2]>=T0(s[0],s[1]))o.uns=true;
  D hh=h; // limit step by density/pressure scale
  D gg=(s[0]+s[1])/(1-2*s[0]); D yp=(s[1]+z)*gg; hh=min(hh,h*4/(1+E.k[l]*gg)); 
  S n=rk(s,x,hh,zf);
  if(P(n[1],x+hh)<=E.p[l]){D lo=0,hi=hh;for(int i=0;i<50;i++){D m=(lo+hi)/2;S u=rk(s,x,m,zf);if(P(u[1],x+m)<=E.p[l])hi=m;else lo=m;}
   s=rk(s,x,hi,zf);x+=hi;
   if(l==0){o.C=s[0];o.dt=s[2]-T0(s[0],s[1]);o.pts.push_back({x,s[0],s[1],zf(s[1],x),s[2]});return o;}
   l--; } else {s=n;x+=hh;}
  if(x>200){o.C=-1;return o;} }}
// linear star: go until v target; return 0 reached,1 surface first,2 A=0 first
int lin(D th,D k0,D vt,D h,D&y,D&z,D&t,D&x){ D e0=1-k0*th; D rho=min(1e-7,vt*1e-3);x=.5*log(rho);
 auto zf=[&](D y,D X){return exp(2*X)*e0+k0*y;}; S s={rho/3,rho*th,PI/4};
 while(true){S n=rk(s,x,h,zf); 
  if(n[0]>=vt||n[1]<=0){ // locate first
   D lo=0,hi=h;for(int i=0;i<45;i++){D m=(lo+hi)/2;S u=rk(s,x,m,zf);if(u[0]>=vt||u[1]<=0)hi=m;else lo=m;}
   S u=rk(s,x,hi,zf);x+=hi;y=u[1];z=zf(y,x);t=u[2];
   if(t>T0(u[0],max(y,0.)))return 2; return u[1]<=1e-15*0+0?1:0;}
  s=n;x+=h; if(s[2]>T0(s[0],s[1]))return 2; }}
Eos rnd(D k0,D&pc){ int L=1+int(U(0,7));Eos E;D p=0,e=(U(0,1)<.15)?0:pow(10,U(-3,0.5)); pc=1; vector<D> c; for(int i=0;i<L-1;i++)c.push_back(U(0,1)<.5?U(0,1):pow(10,U(-3,0)));c.push_back(0);sort(c.begin(),c.end());
 D b=pow(10,U(-1,1.5));
 for(int i=0;i<L;i++){E.p.push_back(c[i]);if(i&&U(0,1)<.5)e+=b*pow(10,U(-2,.5));E.e.push_back(e);D k=U(0,1)<.5?k0:k0*(1+pow(10,U(-2,2)));E.k.push_back(k);D top=i<L-1?c[i+1]:1.;e+=k*(top-c[i]);}
 return E;}
D Cstar(D s,D&ths){D lo=.05*s,hi=.9999*s;for(int i=0;i<60;i++){D m=(lo+hi)/2;Eos E;E.p={0};E.k={1/s};E.e={1-m/s};Out o=star(E,m,2e-3);if(o.dt>0)hi=m;else lo=m;ths=m;}
 Eos E;E.p={0};E.k={1/s};E.e={1-ths/s};return star(E,ths,2e-3).C;}
int main(int c,char**a){ int NS=atoi(a[1]);
 for(D s:{1.,.7,1./3,.1,.02}){R.seed(7+int(1000*s));D ths,Cs=Cstar(s,ths);D k0=1/s;
  printf("s=%.4f th*/s=%.6f C*=%.8f\n",s,ths/s,Cs);
  int nu=0,ns=0,npt=0,out=0,outbad=0;D mD=1e9,mu=1e9,mC=0;D tightD=1e9,tightu=1e9;
  for(int i=0;i<NS;i++){D pc;Eos E=rnd(k0,pc);Out o=star(E,pc,4e-3);if(o.C<0)continue;if(!o.uns&&o.dt<=0){ns++;mC=max(mC,o.C);if(o.C>Cs)printf("COUNTEREX %.8f\n",o.C);}else nu++;
   if(i<NS/20){int n=o.pts.size();for(int q=0;q<8;q++){Pt&p=o.pts[int(U(.2,1)*(n-1))];if(p.y<=0||p.v<1e-5)continue;
     if(p.t>=T0(p.v,p.y))continue; // past instability
     D lo=0,hi=s,y,z,t,x;int ok=-1;D th;for(int b=0;b<48;b++){th=(lo+hi)/2;int r=lin(th,k0,p.v,4e-3,y,z,t,x);ok=r;if(r==1)lo=th;else if(r==2)hi=th;else if(y<p.y)lo=th;else hi=th;}
     if(ok!=0||fabs(y-p.y)>1e-8*(1+p.y)){out++;outbad++;printf("not lifted v=%g y=%g t-T0=%g ok=%d th/s=%g yl=%g\n",p.v,p.y,p.t-T0(p.v,p.y),ok,th/s,y);continue;}
     npt++;D dz=(z-p.z)/z,u=p.t-t;mD=min(mD,dz);mu=min(mu,u);}}}
  printf(" nonunstable %d unstable %d maxC %.6f | pts %d min(Z-z)/Z %.3e min u %.3e unlifted %d\n",ns,nu,mC,npt,mD,mu,outbad);
  // hill climb
  D best=0;for(int rs=0;rs<6;rs++){D pc;Eos E;Out o;int tr=0;do{E=rnd(k0,pc);o=star(E,pc,1e-2);}while((o.uns||o.dt>0||o.C<0||E.p.size()<3));
   D cur=o.C;D sc=.5;for(int it=0;it<4000;it++){ // params: layer p, k, jumps
     Eos F=E;int L=F.p.size();vector<D> J(L);J[0]=E.e[0];for(int i=1;i<L;i++)J[i]=max(0.,E.e[i]-E.eps(E.p[i],i-1));
     int w=int(U(0,3)),i=int(U(0,L));if(w==0)J[i]=max(0.,J[i]*exp(sc*U(-1,1))+(U(0,1)<.1?-1e-3:0));if(w==1)F.k[i]=k0+(F.k[i]-k0)*exp(sc*U(-2,1));if(w==2&&i>0){D lo=F.p[i-1],hi=i<L-1?F.p[i+1]:1;F.p[i]=min(hi,max(lo,F.p[i]+sc*U(-1,1)*(hi-lo)));}
     if(U(0,1)<.1){D f=exp(sc*U(-1,1));for(D&j:J)j*=f;}
     F.e[0]=J[0];for(int q=1;q<L;q++)F.e[q]=F.e[q-1]+F.k[q-1]*(F.p[q]-F.p[q-1])+J[q];
     Out u=star(F,1,1e-2);if(!u.uns&&u.dt<=0&&u.C>cur){cur=u.C;E=F;}if(it%500==499)sc*=.6;}
   best=max(best,cur);}
  printf(" climb best C %.8f  C*-best %.2e\n",best,Cs-best);fflush(stdout);}
}
