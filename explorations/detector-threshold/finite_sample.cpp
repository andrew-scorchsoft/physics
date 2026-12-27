// Matched finite G21 detector, R=4, h=1. Compile and reproduce as in SAMPLES.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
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
bool in_cube(Point p,double shift){
    return abs(p.t-shift)<.5 && abs(p.x-shift)<.5 && abs(p.y)<.5 && abs(p.z)<.5;
}
double pulse(Point p,double shift){
    if(!in_cube(p,shift))return 0;
    return exp(-sq(log(.25-sq(p.t-shift)))-sq(log(.25-sq(p.x-shift)))
               -sq(log(.25-sq(p.y)))-sq(log(.25-sq(p.z))));
}
double volume(double tau2){return pi*sq(tau2)/24;}
struct EdgeWeights {
    double eps;
    vector<double> count;
    explicit EdgeWeights(int L):eps(1./sq(L)){}
    void ensure(size_t n){
        while(count.size()<n){
            int k=int(count.size());
            if(eps==1){ count.push_back(k<6?c[k]/79403.:0.); continue; }
            double w=pow(1-eps,k), h=0;
            for(int j=0;j<=min(k,5);j++){
                h+=w*c[j];
                w*=(k-j)*eps/((j+1)*(1-eps));
            }
            count.push_back(eps*h/79403.);
        }
    }
    double vol(double s)const{
        double v=volume(s),w=c[5];
        for(int j=4;j>=0;j--)w=c[j]+v*w/(j+1);
        return eps*exp(-v)*w/79403.;
    }
};

struct Pair { Point a,b; };
struct Poisson {
    mt19937_64 rng;
    int rho;
    bool box;
    vector<Point> src,det,pts;
    vector<Pair> links;
    Poisson(int L, uint64_t seed, bool use_box):rng(seed),rho(L*L),box(use_box){}
    double u(){return generate_canonical<double,53>(rng);}
    int number(double mean){return poisson_distribution<int>(mean)(rng);}
    void endpoints(vector<Point>& v,double a){
        v.clear();
        for(int i=number(rho);i>0;--i)v.push_back({a+u()-.5,a+u()-.5,u()-.5,u()-.5});
    }
    void diamond(size_t j){
        auto [a,b]=links[j];
        Point d=diff(b,a);
        double tau2=norm2(d),tau=sqrt(tau2),h=.5*tau;
        for(int i=number(rho*volume(tau2));i>0;--i){
            double l=h*sqrt(sqrt(u())),t=u()<.5?l:tau-l;
            double x,y,z;
            do{x=2*u()-1;y=2*u()-1;z=2*u()-1;}while(sq(x)+sq(y)+sq(z)>1);
            x*=l;y*=l;z*=l;
            double dot=d.x*x+d.y*y+d.z*z;
            double s=(t+dot/(tau+d.t))/tau;
            Point p={a.t+(d.t*t+dot)/tau,a.x+x+d.x*s,a.y+y+d.y*s,a.z+z+d.z*s};
            if(in_cube(p,0)||in_cube(p,4))continue;
            bool used=false;
            for(size_t k=0;k<j;k++){
                if(past(links[k].a,p)&&past(p,links[k].b)){used=true;break;}
            }
            if(!used)pts.push_back(p);
        }
    }
    void large_box(){
        for(int i=number(250.*rho);i>0;--i){
            double plus=10*u()-1,minus=2*u()-1;
            Point p={.5*(plus+minus),.5*(plus-minus),5*u()-2.5,5*u()-2.5};
            if(in_cube(p,0)||in_cube(p,4))continue;
            if(any_of(src.begin(),src.end(),[&](Point a){return past(a,p);}) &&
               any_of(det.begin(),det.end(),[&](Point b){return past(p,b);}))pts.push_back(p);
        }
    }
    void draw(){
        endpoints(src,0);endpoints(det,4);pts.clear();links.clear();
        for(auto a:src)for(auto b:det)if(past(a,b))links.push_back({a,b});
        if(links.empty())return;
        pts.insert(pts.end(),src.begin(),src.end());pts.insert(pts.end(),det.begin(),det.end());
        if(box || links.size()>32)large_box();
        else for(size_t j=0;j<links.size();j++)diamond(j);
    }
};

struct Solve {
    EdgeWeights weight;
    vector<double> fc,fv;
    vector<uint64_t> left,right;
    explicit Solve(int L):weight(L){}
    pair<double,double> operator()(vector<Point>& p){
        sort(p.begin(),p.end(),[](Point a,Point b){return a.t<b.t;});
        const size_t n=p.size(),stride=(n+63)/64;
        left.assign(n*stride,0);right.assign(n*stride,0);fc.resize(n);fv.resize(n);
        weight.ensure(n);
        double sc=0,sv=0;
        for(size_t j=0;j<n;++j){
            double ac=pulse(p[j],0),av=ac;
            size_t end=j/64;
            // Populate the entire past of j as the origin i advances backwards.
            for(size_t i=j;i-->0;){
                double d=norm2(diff(p[j],p[i]));
                if(d<=0)continue;
                uint64_t *a=&right[stride*i], *b=&left[stride*j];
                int k=0;
                for(size_t m=i/64;m<=end;++m)k+=__builtin_popcountll(a[m]&b[m]);
                a[end]|=uint64_t(1)<<(j%64); b[i/64]|=uint64_t(1)<<(i%64);
                ac+=fc[i]*weight.count[k];av+=fv[i]*weight.vol(d);
            }
            double w=pulse(p[j],4);
            fc[j]=ac;fv[j]=av;
            sc+=w*ac;sv+=w*av;
        }
        return {sc*kappa*weight.eps,sv*kappa*weight.eps};
    }
};

struct Stats {
    uint64_t linked=0,wins=0,near=0,single=0,single_wins=0,empty=0;
    long double c1=0,v1=0,c2=0,v2=0,cv=0,c4=0,v4=0,cm=0,vm=0;
    void add(double a,double b,Poisson& gen,EdgeWeights& weight){
        if(gen.src.empty()||gen.det.empty())++empty;
        if(gen.links.empty())return;
        if(!isfinite(a)||!isfinite(b))throw runtime_error("overflow");
        ++linked;wins+=abs(a)>abs(b);
        near+=abs(abs(a)-abs(b))<=1e-10*max(abs(a),abs(b));
        if(gen.pts.size()==2){
            ++single;single_wins+=abs(a)>abs(b);
            auto [p,q]=gen.links[0];
            double z=pulse(p,0)*pulse(q,4)*kappa*weight.eps;
            double sa=z*weight.eps*c[0]/79403.,sb=z*weight.vol(norm2(diff(q,p)));
            if(abs(a-sa)>1e-12*abs(sa)+1e-300 || abs(b-sb)>1e-12*abs(sb)+1e-300)
                throw runtime_error("empty interval mismatch");
        }
        long double x=a,y=b;
        c1+=x;v1+=y;c2+=x*x;v2+=y*y;cv+=x*y;c4+=x*x*x*x;v4+=y*y*y*y;
        cm=max(cm,x*x);vm=max(vm,y*y);
    }
    void print(int L,uint64_t seed,int n){
        cout<<L<<' '<<seed<<' '<<n<<' '<<empty<<' '<<linked<<' '<<wins<<' '<<near<<' '
            <<single<<' '<<single_wins<<' '<<c1<<' '<<v1<<' '<<c2<<' '<<v2<<' '
            <<cv<<' '<<c4<<' '<<v4<<' '<<cm<<' '<<vm<<endl;
    }
};

#ifndef D61_NO_MAIN
int main(int argc,char** argv){
    if(argc!=7){
        cerr<<"Arguments: L first_seed blocks samples_per_block force_box verification_file\n";
        return 1;
    }
    int L=stoi(argv[1]),blocks=stoi(argv[3]),n=stoi(argv[4]);
    uint64_t base=stoull(argv[2]);
    bool box=stoi(argv[5])!=0;
    if(L<1||L>4||blocks<1||n<1)return 2;
    cout<<setprecision(18);
    ofstream out(argv[6]);if(!out)return 3;out<<setprecision(17);
    Solve solve(L);
    for(int block=0;block<blocks;++block){
        uint64_t seed=base+block;
        Poisson gen(L,seed,box);
        Stats stats;
        for(int i=0;i<n;++i){
            gen.draw();
            auto [a,b]=solve(gen.pts);
            stats.add(a,b,gen,solve.weight);
            bool close=abs(abs(a)-abs(b))<=1e-10*max(abs(a),abs(b));
            if(!gen.links.empty() && ((stats.linked==1&&block<6)||close)){
                out<<L<<' '<<a<<' '<<b<<' '<<gen.pts.size()<<'\n';
                for(auto p:gen.pts)out<<p.t<<' '<<p.x<<' '<<p.y<<' '<<p.z<<'\n';
            }
        }
        stats.print(L,seed,n);
    }
}
#endif
