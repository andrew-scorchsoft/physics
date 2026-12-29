// Waves with a mass that may switch, on random webs in a 2D expanding universe, between two events at rest.
// usage: web geo(0 flat,1 de Sitter a=e^{Ht},H=1; 2 radiation a=t^{1/2}*sqrt2 i.e. a=eta) t1 t2 m1 m2 ts rho webs seed [table1 table2]
// mass m1 before proper time ts, m2 after. All rules see the same webs.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
using namespace std; typedef vector<double> vd;
int geo; double A2(double e){return geo==0?1:geo==1?1/(e*e):e*e;}
double eta(double t){return geo==0?t:geo==1?-exp(-t):sqrt(2*t);}
double mu1,mu2,es; double mu(double e){return e<es?mu1:mu2;}
// exact wave: Goursat problem on an n x n grid of the diamond; the switch line e=es is a grid line when it falls half way, else averaged
double exact(double e1,double e2,int n){ double T=e2-e1,h=T/n; vd g(n+1,1.),q(n+1); // p=eta-x-e1.., eta=e1+(p+q)/2, dV=dp dq/2
  for(int i=0;i<n;i++){ q[0]=1; for(int j=0;j<n;j++){ double e=e1+(i+j+1)*h/2, w=0; 
      // average mu over the cell when the switch cuts it: fraction by the cell's own triangle law
      double s=(es-e)/(h/2),f=s<=-1?0:s>=1?1:s<0?(1+s)*(1+s)/2:1-(1-s)*(1-s)/2; w=A2(e)*(f*mu1+(1-f)*mu2)*h*h/4; // G_pq=-(mu a^2/4)G
      double av=(g[j]+g[j+1]+q[j])/3; q[j+1]=(g[j+1]+q[j]-g[j]-w*(g[j]+g[j+1]+q[j])/4)/(1+w/4); } swap(g,q);} return g[n]/2; }
struct Bit{int n; vd a; Bit(int n):n(n),a(n+1,0){} void add(int i,double v){for(i++;i<=n;i+=i&-i)a[i]+=v;} double sum(int i){double s=0;for(;i>0;i-=i&-i)s+=a[i];return s;}}; // sum of [0,i)
vd table(const char*f){vd v;FILE*F=fopen(f,"r");double x;while(fscanf(F,"%lf",&x)==1)v.push_back(x);fclose(F);return v;}
struct Stat{double s=0,s2=0,e2=0;long n=0;void add(double x,double G){s+=x;s2+=x*x;e2+=(x-G)*(x-G);n++;}
 void out(const char*nm,double G){double m=s/n,v=s2/n-m*m;printf("  %-34s mean %9.5f +- %.5f   rms %8.5f  sd/|amp| %7.3f\n",nm,m,sqrt(v/n),sqrt(s2/n),sqrt(v)/G);}};
int main(int c,char**v){ geo=atoi(v[1]);double t1=atof(v[2]),t2=atof(v[3]),m1=atof(v[4]),m2=atof(v[5]),ts=atof(v[6]),rho=atof(v[7]);int W=atoi(v[8]);mt19937_64 r(atoi(v[9]));
 mu1=m1*m1;mu2=m2*m2;double e1=eta(t1),e2=eta(t2),T=e2-e1;es=eta(ts);
 double g1=exact(e1,e2,1500),g2=exact(e1,e2,3000),G=g2+(g2-g1)/3, tau=t2-t1;
 double Mx=max(A2(e1),A2(e2)); int NV=20000;double V=0;for(int i=0;i<NV;i++){double e=e1+(i+.5)*T/NV;V+=A2(e)*2*min(e-e1,e2-e)*T/NV;}
 // size of the signal: WKB amplitude at the end, taken from the largest |exact| over the last period is costly; use sqrt(2/(pi m tau))/2
 double amp=.5*sqrt(2/(M_PI*max(m1,m2)*tau)); bool one=m1==m2, tab=c>10;
 printf("geo %d t %g..%g m %g->%g at %g rho %g: N=%.0f tau=%.4g tauV=%.4g  EXACT %.5f (grid change %.1e)  flat-size amp %.4f\n",geo,t1,t2,m1,m2,ts,rho,rho*V,tau,sqrt(2*V),G,g2-g1,amp);
 int nm=int(rho*V+12*sqrt(rho*V)+50);
 auto lag=[&](double s){vd L(nm+2);L[0]=1;L[1]=1-s;for(int n=1;n<=nm;n++)L[n+1]=((2*n+1-s)*L[n]-n*L[n-1])/(n+1);for(auto&x:L)x/=2;return L;};
 vd k1=lag(mu1/2/rho),k2=lag(mu2/2/rho),d1,d2; if(tab){d1=table(v[10]);d2=table(v[11]);}
 auto that=[&](double L){return L<=0?0.:(L+1.4057*cbrt(L))/sqrt(2*rho);};   // elapsed time from the longest chain, with its known mean shortfall
 auto clk=[&](double L,double N,double m,int p){double t=that(L);double x=.5*j0(m*t); if(p&&t>0&&N>30){double q=2*N/rho/(t*t);x*=q*q;}return x;};
 Stat S[6];const char*nm_[6]={"step by step","frozen, counts only","frozen, chain clock","frozen, chain clock + volume","frozen, exact de Sitter kernel","longest-chain time/true time"};
 poisson_distribution<int> PN(rho*Mx*T*T/2);uniform_real_distribution<double>U(0,1);
 for(int w=0;w<W;w++){ int n0=PN(r);vector<pair<double,double>>P;for(int i=0;i<n0;i++){double p=U(r)*T,q=U(r)*T;if(U(r)*Mx<A2(e1+(p+q)/2))P.push_back({p,q});}
  sort(P.begin(),P.end());int n=P.size();vector<int>rk(n),ix(n);for(int i=0;i<n;i++)ix[i]=i;sort(ix.begin(),ix.end(),[&](int a,int b){return P[a].second<P[b].second;});for(int i=0;i<n;i++)rk[ix[i]]=i;
  vd N1(n),N2(n),L1(n),L2(n),E(n);
  Bit b(n),s(n);vector<int>tail; double tot=0;
  for(int i=0;i<n;i++){N1[i]=b.sum(rk[i]);b.add(rk[i],1);double K=.5-s.sum(rk[i])/(2*rho);double e=e1+(P[i].first+P[i].second)/2;E[i]=e;double x=mu(e)*K;s.add(rk[i],x);tot+=x;
   auto it=lower_bound(tail.begin(),tail.end(),rk[i]);L1[i]=it-tail.begin();if(it==tail.end())tail.push_back(rk[i]);else *it=rk[i];}
  double L=tail.size();S[0].add(.5-tot/(2*rho),G);
  Bit b2(n);tail.clear();for(int i=n-1;i>=0;i--){int k=n-1-rk[i];N2[i]=b2.sum(k);b2.add(k,1);auto it=lower_bound(tail.begin(),tail.end(),k);L2[i]=it-tail.begin();if(it==tail.end())tail.push_back(k);else *it=k;}
  double a=k2[n],B=clk(L,n,m2,0),C=clk(L,n,m2,1),D=tab?d2[n]:0; if(ts>=t2){a=k1[n];B=clk(L,n,m1,0);C=clk(L,n,m1,1);D=tab?d1[n]:0;}
  if(!one&&ts<t2){double f=(mu1-mu2)/rho;for(int i=0;i<n;i++)if(E[i]<es){int A=N1[i],Z=N2[i];a-=f*k2[Z]*k1[A];
     // the clock counts one more step for a hop that starts at a web point: L points strictly between = L+1 links
     B-=f*clk(L2[i],Z,m2,0)*clk(L1[i],A,m1,0);C-=f*clk(L2[i],Z,m2,1)*clk(L1[i],A,m1,1);if(tab)D-=f*d2[Z]*d1[A];}}
  S[1].add(a,G);S[2].add(B,G);S[3].add(C,G);S[4].add(D,G);S[5].add(that(L)/tau,G);}
 for(int i=0;i<6;i++)if(i!=4||tab)S[i].out(nm_[i],i==5?1:amp);
}
