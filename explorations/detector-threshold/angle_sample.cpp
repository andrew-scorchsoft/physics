// Finite co-rotation on ONE Poisson process per draw. See ANGLE_SAMPLES.md.
// Adapts the diamond and order algorithms of finite_sample.cpp.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>
using namespace std;

constexpr double pi=3.14159265358979323846;
const double kappa=170737*sqrt(6.)/(8*79403);
constexpr double c[6]={80000.,-893010.,2729690.,-4341160.,3760800.,-1336320.};
double sq(double a){return a*a;}
struct Point { double t,x,y,z; };
Point diff(Point p, Point q){return {p.t-q.t,p.x-q.x,p.y-q.y,p.z-q.z};}
double norm2(Point a){return sq(a.t)-sq(a.x)-sq(a.y)-sq(a.z);}
bool past(Point a, Point b){return a.t<b.t && norm2(diff(b,a))>0;}
bool inside(Point p,double a,double r){
    return abs(p.t-a)<.5 && abs(p.x-a)<.5 && abs(p.y)<r && abs(p.z)<r;
}
struct Angles {
    array<double,16> co,si;
    Angles(){for(int j=0;j<16;j++){co[j]=cos(pi*j/16); si[j]=sin(pi*j/16);}}
    double depth(Point p,double base,int j)const{
        return base-sq(co[j]*p.y+si[j]*p.z)-4*sq(sq(co[j]*p.z-si[j]*p.y));
    }
    unsigned mask(Point p,double a,int step)const{
        double base=.25-sq(p.t-a)-sq(p.x-a);
        unsigned m=0;
        if(base>0)for(int j=0;j<16;j+=step)if(depth(p,base,j)>0)m|=1u<<j;
        return m;
    }
    template<int N> array<double,N> pulse(Point p,double a)const{
        array<double,N> val{};
        double base=.25-sq(p.t-a)-sq(p.x-a);
        if(base>0)for(int j=0;j<N;j++){
            double d=depth(p,base,j*(16/N));
            if(d>0)val[j]=exp(-sq(log(d)));
        }
        return val;
    }
};
const Angles grid;
struct End { Point p; unsigned mask; };
struct Pair { Point a,b; };
struct Poisson {
    mt19937_64 rng;
    int rho,route,step;
    double radius;
    vector<End> src,det;
    vector<Point> pts,raw;
    vector<Pair> links;
    unsigned active;
    // 0: matched domain. 1: independent full box. 2: domain for chosen N.
    Poisson(int L,uint64_t seed,int method,int N):rng(seed),rho(L*L),route(method),
        step(route==2?16/N:1),radius(step>=8?.5:.6){}
    double u(){return generate_canonical<double,53>(rng);}
    int number(double mean){return poisson_distribution<int>(mean)(rng);}
    bool empty()const{
        auto first=[](End e){return (e.mask&1)!=0;};
        return none_of(src.begin(),src.end(),first)||none_of(det.begin(),det.end(),first);
    }
    void endpoint(Point p,double a){
        pts.push_back(p);  // retain also inactive points for interval counts
        unsigned m=grid.mask(p,a,step);
        if(m)(a==0?src:det).push_back({p,m});
    }
    void endpoints(double a){
        for(int i=number(4*sq(radius)*rho);i>0;--i)
            endpoint({a+u()-.5,a+u()-.5,radius*(2*u()-1),radius*(2*u()-1)},a);
    }
    void diamond(size_t j){
        auto [a,b]=links[j];
        Point d=diff(b,a);
        double tau2=norm2(d),tau=sqrt(tau2);
        for(int i=number(rho*pi*sq(tau2)/24);i>0;--i){
            double l=.5*tau*sqrt(sqrt(u())),t=u()<.5?l:tau-l;
            double x,y,z;
            do{x=2*u()-1;y=2*u()-1;z=2*u()-1;}while(sq(x)+sq(y)+sq(z)>1);
            x*=l;y*=l;z*=l;
            double dot=d.x*x+d.y*y+d.z*z;
            double s=(t+dot/(tau+d.t))/tau;
            Point p={a.t+(d.t*t+dot)/tau,a.x+x+d.x*s,a.y+y+d.y*s,a.z+z+d.z*s};
            if(inside(p,0,radius)||inside(p,4,radius))continue;
            bool used=false;
            for(size_t k=0;k<j;k++){
                if(past(links[k].a,p)&&past(p,links[k].b)){used=true;break;}
            }
            if(!used)pts.push_back(p);
        }
    }
    void box(){
        raw.clear();
        for(int i=number(10*sq(5.2)*rho);i>0;--i){
            double plus=10*u()-1,minus=2*u()-1;
            Point p={.5*(plus+minus),.5*(plus-minus),5.2*u()-2.6,5.2*u()-2.6};
            if(inside(p,0,radius)){if(route==1)endpoint(p,0);}
            else if(inside(p,4,radius)){if(route==1)endpoint(p,4);}
            else raw.push_back(p);
        }
    }
    void draw(){
        src.clear();det.clear();pts.clear();links.clear();active=0;
        if(route==1)box();
        else {endpoints(0);endpoints(4);}
        for(auto a:src)for(auto b:det)if((a.mask&b.mask)&&past(a.p,b.p)){
            links.push_back({a.p,b.p});active|=a.mask&b.mask;
        }
        if(!active){pts.clear();return;}
        if(route!=1 && links.size()<=32){
            for(size_t j=0;j<links.size();j++)diamond(j);
        }else{
            if(route!=1)box();
            for(auto p:raw)
                if(any_of(src.begin(),src.end(),[&](End a){return past(a.p,p);}) &&
                   any_of(det.begin(),det.end(),[&](End b){return past(p,b.p);}))pts.push_back(p);
        }
    }
};

template<int N> struct Solve {
    double eps;
    vector<double> weight;
    vector<array<double,N>> field;
    vector<uint64_t> left,right;
    explicit Solve(int L):eps(1./sq(L)){}
    void ensure(size_t n){
        while(weight.size()<n){
            int k=int(weight.size());
            if(eps==1){weight.push_back(k<6?c[k]/79403.:0.);continue;}
            double w=pow(1-eps,k),h=0;
            for(int j=0;j<=min(k,5);j++){
                h+=w*c[j];
                w*=(k-j)*eps/((j+1)*(1-eps));
            }
            weight.push_back(eps*h/79403.);
        }
    }
    array<double,N> operator()(vector<Point>& p){
        sort(p.begin(),p.end(),[](Point a,Point b){return a.t<b.t;});
        const size_t n=p.size(),stride=(n+63)/64;
        left.assign(n*stride,0);right.assign(n*stride,0);field.resize(n);
        ensure(n);
        array<double,N> sum{};
        for(size_t j=0;j<n;++j){
            auto a=grid.pulse<N>(p[j],0);
            size_t end=j/64;
            for(size_t i=j;i-->0;){
                if(norm2(diff(p[j],p[i]))<=0)continue;
                uint64_t *r=&right[stride*i], *l=&left[stride*j];
                int k=0;
                for(size_t m=i/64;m<=end;++m)k+=__builtin_popcountll(r[m]&l[m]);
                r[end]|=uint64_t(1)<<(j%64); l[i/64]|=uint64_t(1)<<(i%64);
                for(int v=0;v<N;v++)a[v]+=field[i][v]*weight[k];
            }
            auto b=grid.pulse<N>(p[j],4);
            field[j]=a;
            for(int v=0;v<N;v++)sum[v]+=a[v]*b[v];
        }
        for(double& s:sum)s*=kappa*eps;
        return sum;
    }
};

using Real=long double;
struct Stats {
    int connected=0,nonzero=0,above=0;
    Real f1=0,f2=0,m1=0,m2=0,q=0,gap=0,m4=0,q2=0,peakm=0,peakq=0;
    Real extra=0;
    // After the main runs: isolate the gain from doubling by pairing the
    // disjoint N-grids in each 2N-grid, averaging over all starting phases.
    void doubling(const array<double,16>& s,int n){
        int step=16/n;
        for(int v=0;v<step/2;v++){
            Real delta=0;
            for(int j=v;j<16;j+=step)delta+=Real(s[j])-s[j+step/2];
            extra+=(delta/n)*(delta/n)/(2*step);
        }
    }
    bool add(const array<double,16>& s,int n,unsigned active){
        Real total=0,sum2=0,within=0;
        unsigned mask=0;
        for(int j=0;j<16;j+=16/n){
            if(!isfinite(s[j]))throw runtime_error("overflow");
            mask|=1u<<j;
            total+=s[j];sum2+=Real(s[j])*s[j];
        }
        connected+=(mask&active)!=0;
        if(sum2==0)return false;
        ++nonzero;
        Real x=total/n,y=sum2/n;
        for(int j=0;j<16;j+=16/n)within+=(s[j]-x)*(s[j]-x);
        Real f=within/sum2;
        if(abs(f-(1-total*total/(n*sum2)))>1e-13L)throw runtime_error("dispersion");
        f1+=f;f2+=f*f;above+=f>=.1L;
        m1+=x;m2+=x*x;q+=y;gap+=within/n;m4+=x*x*x*x;q2+=y*y;
        peakm=max(peakm,x*x);peakq=max(peakq,y);
        return abs(f-.1L)<1e-10L;
    }
    void print(int L,uint64_t seed,int n,int N,int empty){
        cout<<L<<' '<<seed<<' '<<n<<' '<<N<<' '<<empty<<' '<<connected<<' '
            <<nonzero<<' '<<above<<' '<<f1<<' '<<f2<<' '<<m1<<' '<<m2<<' '
            <<q<<' '<<gap<<' '<<m4<<' '<<q2<<' '<<peakm<<' '<<peakq<<' '<<extra<<'\n';
    }
};

template<int N> void run(int L,uint64_t base,int blocks,int n,int route,ofstream& out){
    Solve<N> solve(L);
    for(int block=0;block<blocks;block++){
        uint64_t seed=base+block;
        Poisson gen(L,seed,route,N);
        array<Stats,5> stats{};
        int empty=0;
        Real check=0;
        auto start=chrono::steady_clock::now();
        auto cpu=clock();
        for(int i=0;i<n;i++){
            gen.draw();
            auto s=solve(gen.pts);
            if constexpr(N==16){
                if(out.is_open()){
                    empty+=gen.empty();
                    bool close=false;
                    for(int k=0;k<5;k++)close|=stats[k].add(s,1<<k,gen.active);
                    if(gen.active)for(int k=0;k<4;k++)stats[k].doubling(s,1<<k);
                    bool first=gen.active && stats[4].connected==1 && seed%100<6;
                    if(first||close){
                        out<<L<<' '<<gen.pts.size();
                        for(double a:s)out<<' '<<a;
                        out<<'\n';
                        for(auto p:gen.pts)out<<p.t<<' '<<p.x<<' '<<p.y<<' '<<p.z<<'\n';
                    }
                    continue;
                }
            }
            for(double a:s)check+=Real(a)/N;
        }
        if(out.is_open()){
            for(int k=0;k<5;k++)stats[k].print(L,seed,n,1<<k,empty);
        }else{
            double seconds=double(clock()-cpu)/CLOCKS_PER_SEC;
            double wall=chrono::duration<double>(chrono::steady_clock::now()-start).count();
            cout<<L<<' '<<seed<<' '<<n<<' '<<N<<' '<<route<<' '<<check<<' '
                <<seconds<<' '<<wall<<'\n';
        }
    }
}

#ifndef G21_TILT
int main(int argc,char** argv){
    if(argc!=8){
        cerr<<"Arguments: L first_seed blocks samples_per_block route N check_file_or_dash_for_timing\n";
        return 1;
    }
    int L=stoi(argv[1]),blocks=stoi(argv[3]),n=stoi(argv[4]),route=stoi(argv[5]),N=stoi(argv[6]);
    uint64_t base=stoull(argv[2]);
    if(L<1||L>4||blocks<1||n<1||route<0||route>2)return 2;
    cout<<setprecision(18);
    ofstream out;
    if(string(argv[7])!="-"){
        if(N!=16)return 3;
        out.open(argv[7]);if(!out)return 4;out<<setprecision(17);
    }
    switch(N){
    case 1: run<1>(L,base,blocks,n,route,out);break;
    case 2: run<2>(L,base,blocks,n,route,out);break;
    case 4: run<4>(L,base,blocks,n,route,out);break;
    case 8: run<8>(L,base,blocks,n,route,out);break;
    case 16: run<16>(L,base,blocks,n,route,out);break;
    default:return 5;
    }
}
#endif
