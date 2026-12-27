// Independent finite G21 check at R=4, L=1. See REPLICATE90.md.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
namespace {
using Real = long double;
using Word = uint64_t;
using Mask = unsigned;
constexpr unsigned all = 255;
constexpr int channels = 51;  // scalar, wide mirrored, narrow mirrored, broad, equal Q
using Signal = array<Real,channels>;
using Fields = array<Real,8>;
constexpr Real layer[6]={80000.L,-893010.L,2729690.L,-4341160.L,3760800.L,-1336320.L};
constexpr double edges[2][9]={{0,.025,.05,.09,.14,.21,.30,.45,1},
  {.2156,.2350,.2498,.2640,.2792,.2966,.3188,.3524,1}};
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
    Signal aperture()const {
        Signal h{};
        h[0]=1;
        double w=abs(q());
        if(w==0)return h;
        int side=q()<0;
        double axial=side?y:z;
        h[33+side]=2*axial*exp(.05*(1-1/w));
        for(int b=0;b<2;b++)for(int i=0;i<8;i++){
            double a=edges[b][i],z1=edges[b][i+1],taper=.05*(z1-a);
            if(a<w && w<z1)h[1+16*b+8*side+i]=copysign(gate((w-a)/taper)*gate((z1-w)/taper),axial);
        }
        for(int i=0;i<8;i++){
            double t=8*w-i;
            if(t>0 && t<1)h[35+8*side+i]=copysign(gate(20*t)*gate(20*(1-t)),axial);
        }
        return h;
    }
};
struct Vertex {
    Event e;
    Mask mask;
    int type; // 0 interior, 1 source, 2 receiver
};
struct Result {
    int64_t sum=0,squares=0;
    void put(int a){sum+=a;squares+=a*a;}
};
struct Block {
    mt19937 prng;
    normal_distribution<double> gaussian;
    double u(){return generate_canonical<double,53>(prng);}
    int rho;
    Real scale;
    vector<Event> source,receiver;
    vector<Vertex> vertices;
    vector<Fields> fields;
    vector<Word> before,after;
    array<Signal,8> signal;
    Result table[4][2][5][2]{};
    Block(int density,unsigned seed):prng(seed),rho(density),
        scale(170737.L*sqrt(6.L/rho)/(8*79403.L*rho)){}
    void window(double c,vector<Event>& pts,int type){
        pts.clear();
        int n=poisson_distribution<int>(rho)(prng);
        for(int i=0;i<n;++i) {
            Event a{u()-.5+c,u()-.5+c,u()-.5,u()-.5};
            pts.push_back(a);
            vertices.push_back({a,rho==64?48u:all,type});
        }
    }
    void sample(){
        vertices.clear();
        window(0,source,1);
        window(4,receiver,2);
        if(source.empty() || receiver.empty())return;
        // Conditional on endpoints, the union lies inside a rectangular
        // box in (t,t-x,y,z), Jacobian one. Reject points in both cubes.
        double tlo=.5,thi=3.5,ulo=1,uhi=-1;
        for(auto &s:source){ulo=min(ulo,s.u());tlo=min(tlo,s.t);}
        for(auto &r:receiver){uhi=max(uhi,r.u());thi=max(thi,r.t);}
        if(uhi<=ulo)return;
        int n=poisson_distribution<int>(1.9*rho*(thi-tlo)*(uhi-ulo)*25)(prng);
        for(int i=0;i<n;++i){
            double t=tlo+(thi-tlo)*u();
            Event p{t,t-(ulo+(uhi-ulo)*u()),5*u()-2.5,5*u()-2.5};
            if(p.window(0)||p.window(4))continue;
            if(none_of(source.begin(),source.end(),[&](auto &a){return a.precedes(p);}))continue;
            if(none_of(receiver.begin(),receiver.end(),[&](auto &a){return p.precedes(a);}))continue;
            double w=gate((t-.55)*5)*gate((3.45-t)*5),f=.9*w*tanh(12*p.q());
            const double h[4]={.90*w,.25*w,f,f*tanh(4*(t-2))};
            double coin=1.9*u()-1;
            Mask m=0;
            for(int k=0;k<4;k++){
                if(coin<h[k])m|=1u<<(2*k);
                if(coin< -h[k])m|=2u<<(2*k);
            }
            if(rho==64)m&=48u;
            if(m)vertices.push_back({p,m,0});
        }
    }
    void solve(){
        sort(vertices.begin(),vertices.end(),[](auto &a,auto &b){return a.e.v()<b.e.v();});
        int n=vertices.size(),stride=(n+63)/64;
        before.assign(n*stride,0);after.assign(n*stride,0);
        fields.assign(n,Fields{});
        vector<array<Word,8>> retained(stride);
        for(int i=0;i<n;++i){
            Word mark=Word(1)<<(i%64);
            const Vertex& a=vertices[i];
            for(int c=0;c<8;c++)if(a.mask>>c&1)retained[i/64][c]|=mark;
            if(a.type==1)fields[i].fill(a.e.pulse(0));
            for(int j=i+1;j<n;++j)if(a.e.precedes(vertices[j].e)){
                before[j*stride+i/64]|=mark;
                after[i*stride+j/64]|=Word(1)<<(j%64);
            }
        }
        signal={};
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
                auto g=vertices[i].e.aperture();
                Real receive=vertices[i].e.pulse(4)*scale;
                for(int a=0;a<channels;++a)if(g[a]!=0)
                    for(int c=0;c<8;c++)signal[c][a]+=fields[i][c]*(receive*g[a]);
            }
        }
    }
    static int sign(Real a){return (a>0)-(a<0);}
    Real threshold(int p,int l,int g)const{
        if(p<2)return rho==12?1e-8L:1e-7L;
        if(rho==12)return 1e-9L;
        if(p==3 || g==3)return 1e-8L;
        return l==1 && g==1?1e-10L:1e-9L;
    }
    void trial(){
        sample();
        solve();
        Signal z{};
        for(int j=0;j<(rho==64?51:35);j++)z[j]=gaussian(prng);
        if(rho==64){
            for(int g=1;g<=4;g++){
                int start=g==4?35:16*(g-1)+1,width=g==3?1:8;
                int energy=0,logs=0;
                for(int s=0;s<2;s++){
                    Real diff=0,logsDiff=0;
                    for(int i=start;i<start+width;i++){
                        Real a=abs(signal[4+s][i]+1e-10L*z[i]);
                        Real b=abs(signal[4+s][i+width]+1e-10L*z[i+width]);
                        if(!isfinite(a+b))throw runtime_error("overflow");
                        diff+=(a-b)*(a+b);
                        logsDiff+=log1p(a*1e10L)-log1p(b*1e10L);
                    }
                    energy+=(1-2*s)*sign(diff);
                    logs+=(1-2*s)*sign(logsDiff);
                }
                table[2][0][g][0].put(logs);
                table[2][0][g][1].put(energy);
            }
            return;
        }
        for(int l=0;l<2;l++){
            Real sd=l?1e-14L:1e-10L;
            for(int p=0;p<4;p++){
                Signal read[2];
                for(int s=0;s<2;s++)for(int a=0;a<channels;++a){
                    read[s][a]=abs(signal[2*p+s][a]+sd*z[a]);
                    if(!isfinite(read[s][a]))throw runtime_error("overflow");
                }
                if(p<2){
                    Real t=threshold(p,l,0);
                    table[p][l][0][0].put(sign(read[0][0]-t)-sign(read[1][0]-t));
                    continue;
                }
                for(int g=1;g<=3;g++){
                    int start=16*(g-1)+1,width=g==3?1:8;
                    Real t=threshold(p,l,g);
                    int count=0,energy=0;
                    for(int s=0;s<2;s++){
                        int delta=0;
                        Real diff=0;
                        for(int i=start;i<start+width;i++){
                            Real a=read[s][i],b=read[s][i+width];
                            delta+=(a>t)-(b>t);
                            diff+=(a-b)*(a+b);
                        }
                        count+=(1-2*s)*sign(delta);
                        energy+=(1-2*s)*sign(diff);
                    }
                    table[p][l][g][0].put(count);
                    table[p][l][g][1].put(energy);
                }
            }
        }
    }
};
}
int main(int argc,char**argv){
    if(argc!=5)throw runtime_error("density first_seed blocks draws_per_block");
    int rho=stoi(argv[1]),seed=stoi(argv[2]),nb=stoi(argv[3]),n=stoi(argv[4]);
    if((rho!=12 && rho!=24 && rho!=64)||nb<1||n<1)throw runtime_error("invalid design");
    for(int i=0;i<nb;i++){
        Block b(rho,seed+i);
        for(int j=0;j<n;j++)b.trial();
        if(rho==64){
            for(int g=1;g<=4;g++)for(int a=0;a<2;a++){
                const auto &q=b.table[2][0][g][a];
                cout<<rho<<" "<<seed+i<<" "<<n<<" 2 -10 "<<g<<" "<<(a?0:-1)<<" "
                    <<q.sum<<" "<<q.squares<<"\n";
            }
            cout.flush();
            continue;
        }
        for(int p=0;p<4;p++)for(int l=0;l<2;l++)
            for(int g=p<2?0:1;g<=(p<2?0:3);g++)for(int a=0;a<=(p>=2);a++){
                const auto &q=b.table[p][l][g][a];
                cout<<rho<<" "<<seed+i<<" "<<n<<" "<<p<<" "<<(l?-14:-10)<<" "<<g<<" "
                    <<(a?0:b.threshold(p,l,g))<<" "<<q.sum<<" "<<q.squares<<"\n";
            }
        cout.flush();
    }
}
