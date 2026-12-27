// D77. Poisson pair-of-paths importance sampling. See TILT.md.
#define G21_TILT
#include "angle_sample.cpp"
#include <random>
#include <cstdlib>
using namespace std;
namespace tilt {
constexpr int M=32, N=160;
constexpr double z=.515, h=1./N;
double c1[M+1], c2[M+1], g[M+1], split[M+1][M+1], both[M+1][M+1], w[M+1];
double upper[N][N], mass[3][N], rate[3][N], top[N];
double K(double V) { double y=0;for(int i=M;i>=0;i--)y=y*V+g[i];return y; }
void init(){
 for(int j=0;j<=M;j++){
    w[j]=tgamma(2*j+1.)*tgamma(2*j+2.);
    c1[j]=pow(48*z,j)/w[j];
    for(int i=0;i<=j;i++)both[j][i]=(c2[j]+=c1[i]*c1[j-i]);
    for(int i=0;i<j;i++)split[j][i]=(g[j]+=48*z*z*c2[i]*g[j-i-1]*w[i]*w[j-i-1]/w[j]);
    split[j][j]=(g[j]+=c2[j]);
 }
 for(int i=0;i<N;i++){
   double d=.25-sq(max(i-N/2,N/2-i-1)*h);
   top[i]=exp(-sq(log(d)));
   for(int a=1;a<=2;a++){
     double k=rate[a][i]=-2*a*log(d)/d;
     mass[a][i]=h*pow(top[i],a)*pi*pi/(2*sqrt(2.5)*k);
   }
   for(int j=0;j<N;j++){
     double U=(i+j+2-N)*h;
     upper[i][j]=U<=0?0:K(pi/24*sq(U*(8*sqrt(2.)+1)));
   }
 }
}
struct Cell{int mode,i,j; double bound,prob;};
vector<Cell> cells;
discrete_distribution<int> choose,extra;
double tot;
void setup(){
 init();
 double Z=0;for(double b:mass[1])Z+=b;
 extra=discrete_distribution<int>(mass[1],mass[1]+N);
 vector<double> probs;
 for(int mode=0;mode<=4;mode++){
   int a=mode==4?1:2-(mode&1), b=mode==4?1:2-((mode>>1)&1), m=4-a-b;
   double B=0, factor=pow(4.,m+2)*pow(Z,m)*sq(kappa/4*z)*pow(1+z,mode==4?0:2*m);
   for(int i=0;i<N;i++)for(int j=0;j<N;j++) B+=mass[a][i]*mass[b][j]*upper[i][j]*factor;
   // Mild oversampling of the diagonal. mode 4 is the independent product of means.
   double alloc=mode==0?4:mode==4?.4:1;
   for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(upper[i][j]>0){
     double weight=mass[a][i]*mass[b][j]*upper[i][j]*factor*alloc;
     cells.push_back({mode,i,j,1/alloc,weight});probs.push_back(weight);tot+=weight;
   }
   cerr<<"mode "<<mode<<" proposal mass "<<setprecision(14)<<B<<"\n";
 }
 choose=discrete_distribution<int>(probs.begin(),probs.end());
 cerr<<"total "<<tot<<"\n";
}
struct Endpt {Point p;double env;};
struct APoint {Point p;int mask;};
struct Sample {
 mt19937_64 rng;
 normal_distribution<double> norm;
 vector<APoint> all;
 vector<double> W;
 vector<Point> chain;
 Sample(unsigned long long seed):rng(seed){}
 double u(){return generate_canonical<double,53>(rng);}
 Endpt point(int i,int a,int end){
    double U=(end?1:-1)*((i-N/2+u())*h), k=rate[a][i];
    double V=norm(rng)/sqrt(2*k),s=abs(norm(rng))/sqrt(5*k),theta=2*pi*u();
    double t=(V+U)/sqrt(2.),x=(V-U)/sqrt(2.);
    // Outside the support we may discard the entire sample.
    return {{4*end+t,4*end+x,sqrt(s)*cos(theta),sqrt(s)*sin(theta)},top[i]*exp(-k/a*(V*V+2.5*s*s))};
 }
 Point boost(Point p,Point q,double U,double V){
    Point d=diff(q,p); double tau=sqrt(norm2(d));
    double t=tau*(U+V)/2,r=tau*(U-V)/2,cosine=2*u()-1,phi=2*pi*u();
    double x=r*cosine, rr=r*sqrt(1-cosine*cosine),y=rr*cos(phi), zz=rr*sin(phi);
    double dot=d.x*x+d.y*y+d.z*zz;
    double s=(t+dot/(tau+d.t))/tau;
    return {p.t+(d.t*t+dot)/tau,p.x+x+d.x*s,p.y+y+d.y*s,p.z+zz+d.z*s};
 }
 // End-biased point between tips. Ordered null fractions have joint
 // density (U-V)^2 (UV)^(2i) [(1-U)(1-V)]^(2j).
 Point cut(Point p,Point q,int i,int j){
   if(j==0 || i==0){
     int k=i+j;
     double U=pow(u(),1./(4*k+4)),V=U;
     // Beta(2k+1,3) via product of powers of independent uniforms.
     for(int l=1;l<=3;l++)V*=pow(u(),1./(2*k+l));
     return j==0?boost(p,q,U,V):boost(p,q,1-V,1-U);
   }
   // Reject from two independent beta draws.
   gamma_distribution<double> l(2*i+1.),r(2*j+1.);
   auto beta=[&](){double x=l(rng);return x/(x+r(rng));};
   for(;;){double x=beta(),y=beta();if(u()<sq(x-y))return boost(p,q,max(x,y),min(x,y));}
 }
 void path(Point p,Point q,int k){
   while(k){p=cut(p,q,0,--k);chain.push_back(p);}
 }
 void planted(Point p,Point q,double V,double sum){
   double val=u()*sum,v=1;int n=0;
   while(n<M && val>g[n]*v){val-=g[n]*v;v*=V;n++;}
   while(n){
      double x=u()*g[n];int i=0;while(i<n && x>split[n][i])++i;
      Point y=i==n?q:cut(p,q,i,n-1-i);
      double t=u()*c2[i];int a=0;while(a<i&&t>both[i][a])a++;
      path(p,y,a);path(p,y,i-a);
      if(i==n)break;
      chain.push_back(y);p=y;n-=i+1;
   }
 }
 void rain(Point p,Point q,bool second,Point a,Point b){
   double V=pi/24*sq(norm2(diff(q,p)));
   int k=poisson_distribution<int>(4*V)(rng);
   for(int i=0;i<k;i++){
     Point y=cut(p,q,0,0);
     if(!second || !past(a,y) || !past(y,b))chain.push_back(y);
   }
 }
 pair<double,double> solve(Point p,Point q,Point otherP,Point otherQ,bool independent){
   all.clear();all.push_back({p,0});
   for(auto y:chain)if(past(p,y)&&past(y,q))all.push_back({y,0});
   if(!independent)for(auto y:{otherP,otherQ})if(past(p,y)&&past(y,q))all.push_back({y,1});
   all.push_back({q,0});
   sort(all.begin(),all.end(),[](auto a,auto b){return a.p.t<b.p.t;});
   int n=all.size();
   while((int)W.size()<=n){
     int k=W.size();double a=pow(.75,k),b=0;
     for(int j=0;j<=min(k,5);j++){b+=a*c[j];a*=(k-j)/(3.*(j+1));}
     W.push_back(b/(4*79403));
   }
   vector<double> F(n),C(n);
   F[0]=C[0]=1;
   int stride=(n+63)/64; vector<uint64_t> left(n*stride),right(n*stride);
   for(int j=1;j<n;j++){
     auto l=&left[j*stride];
     for(int i=j-1;i>=0;i--){
       if(!past(all[i].p,all[j].p))continue;
       auto rr=&right[i*stride];int cnt=0;
       for(int k=i/64;k<=j/64;k++)cnt+=__builtin_popcountll(rr[k]&l[k]);
       rr[j/64]|=uint64_t(1)<<(j%64); l[i/64]|=uint64_t(1)<<(i%64);
       F[j]+=F[i]*W[cnt];
       C[j]+=C[i];
     }
     if(j<n-1)C[j]*=all[j].mask?0:z;
   }
   return {F.back(),C.back()};
 }
 array<double,4> draw(){
   const Cell& cl=cells[choose(rng)];int m=cl.mode;
   int a=m==4?1:2-(m&1), b=m==4?1:2-((m>>1)&1);
   auto p=point(cl.i,a,0),q=point(cl.j,b,1);
   auto P=a==2?p:point(extra(rng),1,0),Q=b==2?q:point(extra(rng),1,1);
   if(!past(p.p,q.p)||!past(P.p,Q.p))return {};
   auto vec=[](Endpt x,Endpt y){
     auto l=grid.pulse<8>(x.p,0),r=grid.pulse<8>(y.p,4);
     for(int i=0;i<8;i++)l[i]=(l[i]/x.env)*(r[i]/y.env);
     return l;
   };
   if(p.env*q.env*P.env*Q.env==0)throw runtime_error("underflow");
   auto L=vec(p,q),R=vec(P,Q);
   double l=0,r=0,xy=0,s2=0;
   for(int i=0;i<8;i++){
      l+=L[i]/8;r+=R[i]/8;xy+=L[i]*R[i]/8;
      s2+=L[i]*(R[i]+R[(i+4)%8])/16;
      if(!(L[i]<=1.0000001 && R[i]<=1.0000001))throw runtime_error("envelope");
   }
   if(l*r==0)return {};
   double V=pi/24*sq(norm2(diff(q.p,p.p))),k=K(V);
   chain.clear();
   // Tilt by squared count, with probability 1/2. The other half is plain Poisson.
   if(u()<.5)planted(p.p,q.p,V,k);
   rain(p.p,q.p,false,p.p,q.p);
   if(m!=4 && m!=0)rain(P.p,Q.p,true,p.p,q.p);
   auto f=solve(p.p,q.p,P.p,Q.p,m==4);
   if(m==4){chain.clear();rain(P.p,Q.p,false,p.p,q.p);}
   auto g2=m?solve(P.p,Q.p,p.p,q.p,m==4):f;
   double kp=K(pi/24*sq(norm2(diff(Q.p,P.p))));
   double den=(sq(f.second)+sq(g2.second)+k+kp)*.25;
   double A=tot*cl.bound*(k/upper[cl.i][cl.j])*f.first*g2.first/
     (den*sq(z)*pow(1+z,m==4?0:2*(4-a-b)));
   if(abs(A)*(*max_element(L.begin(),L.end()))*(*max_element(R.begin(),R.end()))>2.00001*tot*cl.bound)throw runtime_error("bound");
   if(m==4)return {-A*xy,0,0,0};
   return {A*xy,A*(xy-l*r),A*(xy-s2),A*(s2-l*r)};
 }
};
}
int main(int argc,char**argv){
 using namespace tilt;
 if(argc!=4)return 2;
 setup();
 uint64_t seed=stoull(argv[1]);long long draws=stoll(argv[2]);
 Sample s(seed);ofstream file(argv[3],ios::binary);
 for(long long i=0;i<draws;i++){
    auto v=s.draw();
    file.write((char*)v.data(),sizeof v);
 }
 return file?0:1;
}

