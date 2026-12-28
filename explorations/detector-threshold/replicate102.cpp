// D102 replication. Retain the alternative box and forward solver from replicate90.cpp.
// See REPLICA102.md for the sample plan and file format.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <limits>
#include <string>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
namespace {
using Real = long double;
using Word = uint64_t;
using Mask = unsigned;
constexpr Mask all = (1u<<6)-1;
constexpr int rho=64,draws=128;
constexpr int contrast[3]={50,75,90};
constexpr Real noise[3]={.0001L,.01L,1.L};
using Fields = array<Real,6>;
constexpr Real layer[6]={80000.L,-893010.L,2729690.L,-4341160.L,3760800.L,-1336320.L};
double gate(double u) {
    if(u<=0)return 0;
    if(u>=1)return 1;
    double x=1/u-1/(1-u);
    return x>710?0:1/(1+exp(x));
}
struct Event {
    double t,x,y,z;
    double u()const{return t-x;}
    double v()const{return t+x;}
    bool window(double c)const{
        return abs(t-c)<.5 && abs(x-c)<.5 && abs(y)<.5 && abs(z)<.5;
    }
    Real pulse(double c)const {
        Real logp=0;
        for(Real coord:{t-c,x-c,y,z}){
            Real v=log((.5L+coord)*(.5L-coord));
            logp-=v*v;
        }
        return exp(logp);
    }
    bool precedes(const Event& b)const{
        double a=b.u()-u(),d=b.v()-v(),e=b.y-y,f=b.z-z;
        return a>0 && d>0 && a*d>e*e+f*f;
    }
    double q()const{return 4*(z-y)*(z+y);}
};
struct Vertex {
    Event e;
    Mask mask;
    int type; // 0 interior, 1 source, 2 receiver
};
struct Result {
    int sum=0,squares=0,ties=0;
    void put(int plus,int minus){
        int d=plus-minus;
        sum+=d;
        squares+=d*d;
        ties+=(plus==0)+(minus==0);
    }
};
struct Block {
    mt19937 prng;
    normal_distribution<double> gaussian;
    double u(){return generate_canonical<double,53>(prng);}
    const Real prefactor=170737.L*sqrt(6.L/rho)/(8*79403.L*rho);
    const Real reference;
    vector<Event> source,receiver;
    vector<Vertex> vertices;
    vector<Fields> fields;
    vector<Word> before,after;
    array<Fields,256> pixels;
    Result table[3][3][3][3]{}; // N, alpha, contrast, decision
    Block(unsigned seed,Real S):prng(seed),reference(S){}
    void window(double c,vector<Event>& pts,int type){
        pts.clear();
        int n=poisson_distribution<int>(rho)(prng);
        for(int i=0;i<n;++i) {
            Event a{u()-.5+c,u()-.5+c,u()-.5,u()-.5};
            pts.push_back(a);
            vertices.push_back({a,all,type});
        }
    }
    void sample(){
        vertices.clear();
        window(0,source,1);
        window(4,receiver,2);
        if(source.empty() || receiver.empty())return;
        // Conditional on endpoints, the union lies inside a rectangular
        // box in (t,t-x,y,z), Jacobian one. Reject points in both cubes.
        double tlo=.5,thi=3.5,ulo=1,uhi=-1,vlo=1,vhi=7;
        for(auto &s:source){ulo=min(ulo,s.u());tlo=min(tlo,s.t);vlo=min(vlo,s.v());}
        for(auto &r:receiver){uhi=max(uhi,r.u());thi=max(thi,r.t);vhi=max(vhi,r.v());}
        if(uhi<=ulo)return;
        int n=poisson_distribution<int>(1.9*rho*(thi-tlo)*(uhi-ulo)*25)(prng);
        for(int i=0;i<n;++i){
            double t=tlo+(thi-tlo)*u();
            Event p{t,t-(ulo+(uhi-ulo)*u()),5*u()-2.5,5*u()-2.5};
            if(p.window(0)||p.window(4))continue;
            // Lower bound on squared distance to the transverse square.
            // Drop a proposal only if the largest null-coordinate product cannot cover it.
            const double y=max(0.,abs(p.y)-.5),z=max(0.,abs(p.z)-.5);
            if(p.v()<=vlo || p.v()>=vhi ||
               y*y+z*z>min((p.u()-ulo)*(p.v()-vlo),(uhi-p.u())*(vhi-p.v()))+1e-13)continue;
            if(none_of(source.begin(),source.end(),[&](auto &a){return a.precedes(p);}))continue;
            if(none_of(receiver.begin(),receiver.end(),[&](auto &a){return p.precedes(a);}))continue;
            double f=gate((t-.55)*5)*gate((3.45-t)*5)*tanh(12*p.q());
            double coin=1.9*u()-1;
            Mask m=0;
            for(int k=0;k<3;k++){
                double h=.01*contrast[k]*f;
                if(coin<h)m|=1u<<(2*k);
                if(coin< -h)m|=2u<<(2*k);
            }
            if(m)vertices.push_back({p,m,0});
        }
    }
    void solve(){
        sort(vertices.begin(),vertices.end(),[](auto &a,auto &b){return a.e.v()<b.e.v();});
        int n=vertices.size(),stride=(n+63)/64;
        before.assign(n*stride,0);after.assign(n*stride,0);
        fields.assign(n,Fields{});
        vector<array<Word,6>> retained(stride);
        for(int i=0;i<n;++i){
            Word mark=Word(1)<<(i%64);
            const Vertex& a=vertices[i];
            for(int c=0;c<6;c++)if(a.mask>>c&1)retained[i/64][c]|=mark;
            if(a.type==1)fields[i].fill(a.e.pulse(0));
            for(int j=i+1;j<n;++j)if(a.e.precedes(vertices[j].e)){
                before[j*stride+i/64]|=mark;
                after[i*stride+j/64]|=Word(1)<<(j%64);
            }
        }
        pixels={};
        for(int i=0;i<n;i++){
            // Push the completed field forward to each strict successor.
            auto tail=&after[i*stride];
            for(int block=i/64;block<stride;++block){
                for(Word list=tail[block];list;list&=list-1){
                    int j=64*block+__builtin_ctzll(list);
                    auto head=&before[j*stride];
                    Mask joint=vertices[i].mask&vertices[j].mask;
                    for(;joint;joint&=joint-1){
                        int c=__builtin_ctz(joint),k=0;
                        for(int m=i/64;m<=block && k<6;m++)
                            k+=__builtin_popcountll(tail[m]&head[m]&retained[m][c]);
                        if(k<6)fields[j][c]+=fields[i][c]*layer[k]/79403.L;
                    }
                }
            }
            if(vertices[i].type==2){
                const auto& a=vertices[i].e;
                int row=int((a.z+.5)*16),col=int((a.y+.5)*16);
                if(row<0 || row>=16 || col<0 || col>=16)throw runtime_error("pixel index");
                Real weight=a.pulse(4)*prefactor;
                for(int c=0;c<6;c++)pixels[16*row+col][c]+=fields[i][c]*weight;
            }
        }
    }
    static int sign(int64_t x){return (x>0)-(x<0);}
    void trial(){
        sample();
        solve();
        for(int grid=2;grid>=0;grid--){
            int N=4<<grid;
            if(N<16){
                // Sum raw pixels before read noise. Increasing index order is safe in place.
                for(int i=0;i<N;i++)for(int j=0;j<N;j++){
                    int p=4*N*i+2*j;
                    for(int c=0;c<6;c++){
                        pixels[N*i+j][c]=(pixels[p][c]+pixels[p+1][c])
                            +(pixels[p+2*N][c]+pixels[p+2*N+1][c]);
                    }
                }
            }
            int64_t score[3][6][3]{};
            for(int i=0;i<N;i++)for(int j=0;j<N;j++){
                int weight=sign(abs(2*i+1-N)-abs(2*j+1-N));
                Real standard_error=gaussian(prng);
                for(int a=0;a<3;a++){
                    Real tau=noise[a]*reference/N;
                    for(int c=0;c<6;c++){
                        Real x=abs(pixels[N*i+j][c]/tau+standard_error);
                        if(!isfinite(x))throw runtime_error("nonfinite magnitude");
                        int k=static_cast<int>(min(x+.5L,2047.L));
                        int octave=0;
                        for(int v=k;v>=4;v/=2)++octave;
                        score[a][c][0]+=weight*octave;
                        score[a][c][1]+=weight*(k>=4);
                        score[a][c][2]+=weight*k*k;
                    }
                }
            }
            for(int a=0;a<3;a++)for(int k=0;k<3;k++)for(int r=0;r<3;r++)
                table[grid][a][k][r].put(sign(score[a][2*k][r]),sign(score[a][2*k+1][r]));
        }
    }
};
}
int main(int argc,char**argv){
    if(argc!=4)throw runtime_error("usage: S first_seed number_of_blocks");
    Real S=stold(argv[1]);
    int start=stoi(argv[2]),blocks=stoi(argv[3]);
    if(!isfinite(S) || S<=0 || start<1021000 || start>=1021064 ||
       blocks<1 || blocks>1021064-start)throw runtime_error("bad parameters");
    for(int i=start;i<start+blocks;++i){
        Block b(i,S);
        for(int j=0;j<draws;j++)b.trial();
        cout<<i<<' '<<draws<<' '<<argv[1];
        for(auto &grid:b.table)for(auto &alpha:grid)for(auto &c:alpha)
            for(auto &v:c)cout<<' '<<v.sum<<' '<<v.squares<<' '<<v.ties;
        cout<<endl;
    }
}
