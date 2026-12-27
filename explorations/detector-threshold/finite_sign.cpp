// D87, see TESTS.md. Reuse the D61 causal geometry and edge tables.
#define D61_NO_MAIN
#include "finite_sample.cpp"
#undef D61_NO_MAIN
#include <string>

double Q(Point p){ return 4*(sq(p.z)-sq(p.y)); }
static const double peak[]={.11616810950213338,.09265228958608131,
        .09265228958608131,.11616810950213338,1,.7975561310192802,.7975561310192802,1};
double disc_radius2(double y,double z,int j){
    const double cy=(j%4-1.5)*.07, cz=j<4?.31:.365;
    return sq((y-cy)/.02)+sq((z-cz)/.02);
}
double smooth(double y,double z,int j){
    double a=disc_radius2(y,z,j);
    return a<1?peak[j]*exp(-a/(1-a)):0;
}
using Vec=array<double,18>;
Vec gains(Point p){
    Vec v{};
    for(int a=0;a<2;++a){
        for(int j=0;j<8;++j)v[8*a+j]=smooth(p.y,p.z,j)-smooth(-p.y,-p.z,j);
        if(Q(p)>0)v[16+a]=2*p.z*exp(.05*(1-1/Q(p)));
        swap(p.y,p.z);
    }
    return v;
}
// Keep the ordinary solver and random stream for both runs. In the optional
// check only, evaluate the receiver pulse and gains as logs, then accumulate
// each signed reading and the difference of squared norms on that scale.
// This avoids losing a decision solely because a nonzero bump, product or
// square is smaller than the binary64 range. The propagated field is unchanged.
struct SignedLog {
    int s=0;
    long double x=0;
    void add(int sign,long double val){
        if(!s){s=sign;x=val;return;}
        if(val>x){swap(s,sign);swap(x,val);}
        if(s==sign)x+=log1p(exp(val-x));
        else if(x==val)s=0;
        else x+=log(-expm1(val-x));
    }
};
struct StableReading {
    array<SignedLog,18> sum{};
    void add(Point p,double field){
        if(!field)return;
        long double base=log(abs((long double)field))
            -sq(log(.25-sq(p.t-4)))-sq(log(.25-sq(p.x-4)))
            -sq(log(.25-sq(p.y)))-sq(log(.25-sq(p.z)));
        for(int a=0;a<2;++a){
            int orientation=p.z>0?1:-1;
            int s=orientation*(field>0?1:-1);
            for(int j=0;j<8;++j){
                double r=disc_radius2(orientation*p.y,orientation*p.z,j);
                if(r<1)sum[8*a+j].add(s,base+log(peak[j])-r/(1.L-r));
            }
            if(Q(p)>0)
                sum[16+a].add(s,base+log(2*abs(p.z))+.05L*(1-1.L/Q(p)));
            swap(p.y,p.z);
        }
    }
    int decide(bool broad)const{
        SignedLog diff;
        for(int i=broad?16:0;i<(broad?18:16);++i)
            if(sum[i].s)diff.add(i<(broad?17:8)?1:-1,2*sum[i].x);
        return diff.s;
    }
};
using StablePair=array<StableReading,2>;
struct Tagged {Point p; int mask;};
struct Sim {
    mt19937_64 rng;
    int rho;
    normal_distribution<double> gaussian;
    vector<Point> src,det;
    vector<Tagged> pts;
    vector<Pair> links;
    double llr[2];
    bool hit[4];
    Sim(int rho,uint64_t seed):rng(seed),rho(rho){}
    int number(double mean){return poisson_distribution<int>(mean)(rng);}
    double u(){return generate_canonical<double,53>(rng);}
    void windows(vector<Point>& a,int shift){
        a.clear();
        for(int i=number(rho*1.04);i;--i){
            Point p={shift+u()-.5,shift+u()-.5,u()-.5,u()-.5};
            double s=.04*Q(p),r=1.04*u();
            int mask=(r<1+s?1:0)|(r<1-s?2:0)|(r<1?12:0);
            if(!mask)continue;
            a.push_back(p);pts.push_back({p,mask});
            if(shift){
                auto g=gains(p);
                for(int k=0;k<4;++k)if(mask&(1<<k)){
                    if(k<2) llr[k]+=log1p(s)-log1p(-s);
                    for(int j=0;j<16;++j)hit[k]|=(g[j]!=0);
                }
            }
        }
    }
    void outside(Point p){
        double s=.04*Q(p),r=2*u();
        if(abs(s)>1+1e-12)throw runtime_error("intensity");
        int mask=(r<1+s?5:0)|(r<1-s?10:0);
        if(mask)pts.push_back({p,mask});
    }
    void draw(bool force_box){
        pts.clear();links.clear();fill_n(llr,2,0.);fill_n(hit,4,false);
        windows(src,0);windows(det,4);
        for(auto a:src)for(auto b:det)if(past(a,b))links.push_back({a,b});
        if(links.empty())return;
        if(force_box||links.size()>28){
            for(int i=number(500.*rho);i;--i){
                double plus=10*u()-1,minus=2*u()-1;
                Point p={.5*(plus+minus),.5*(plus-minus),5*u()-2.5,5*u()-2.5};
                if(in_cube(p,0)||in_cube(p,4))continue;
                if(any_of(src.begin(),src.end(),[&](Point a){return past(a,p);}) &&
                   any_of(det.begin(),det.end(),[&](Point b){return past(p,b);}))outside(p);
            }
        }else for(size_t j=0;j<links.size();++j){
            auto [a,b]=links[j];Point d=diff(b,a);
            double tau2=norm2(d),tau=sqrt(tau2),h=.5*tau;
            for(int i=number(2*rho*volume(tau2));i;--i){
                double l=h*sqrt(sqrt(u())),t=u()<.5?l:tau-l;
                double x,y,z;
                do{x=2*u()-1;y=2*u()-1;z=2*u()-1;}while(sq(x)+sq(y)+sq(z)>1);
                x*=l;y*=l;z*=l;
                double s=(t+(d.x*x+d.y*y+d.z*z)/(tau+d.t))/tau;
                Point p={a.t+(d.t*t+x*d.x+y*d.y+z*d.z)/tau,a.x+x+d.x*s,a.y+y+d.y*s,a.z+z+d.z*s};
                if(in_cube(p,0)||in_cube(p,4))continue;
                bool used=false;
                for(size_t k=0;k<j;++k)if(past(links[k].a,p)&&past(p,links[k].b)){used=true;break;}
                if(!used)outside(p);
            }
        }
        sort(pts.begin(),pts.end(),[](auto& a,auto& b){return a.p.t<b.p.t;});
    }
    EdgeWeights one{1},two{2};
    vector<array<double,2>> field;
    vector<uint64_t> before,after;
    vector<Point> p;
    using Both=array<Vec,2>;
    Both solve(int k,StablePair *stable){
        Both out{};
        if(links.empty())return out;
        // The union may contain extra irrelevant points for a given mask.
        p.clear();
        for(auto &v:pts)if(v.mask&(1<<k))p.push_back(v.p);
        bool connected=false;
        for(auto a:p)if(in_cube(a,0))for(auto b:p)if(in_cube(b,4)&&past(a,b))connected=true;
        if(!connected)return out;
        size_t n=p.size(),w=(n+63)/64;
        one.ensure(n);two.ensure(n);
        before.assign(n*w,0);after.assign(n*w,0);field.resize(n);
        for(size_t j=0;j<n;++j){
            double r=pulse(p[j],0);
            field[j]={r,r};
            for(size_t i=j;i-->0;){
                if(!past(p[i],p[j]))continue;
                auto a=&after[w*i],b=&before[w*j];
                int count=0;
                for(size_t l=i/64;l<=j/64;++l)count+=__builtin_popcountll(a[l]&b[l]);
                a[j/64]|=uint64_t(1)<<(j%64);
                b[i/64]|=uint64_t(1)<<(i%64);
                field[j][0]+=one.count[count]*field[i][0];
                field[j][1]+=two.count[count]*field[i][1];
            }
            double W=pulse(p[j],4);
            if(stable&&in_cube(p[j],4))
                for(int l=0;l<2;++l)(*stable)[l].add(p[j],field[j][l]);
            if(W>0){
                auto g=gains(p[j]);
                for(int l=0;l<2;++l)for(int i=0;i<18;++i)
                    out[l][i]+=field[j][l]*W*g[i];
            }
        }
        for(int l=0;l<2;++l)for(auto &a:out[l]){
            a*=kappa*(l+1)/(rho*sqrt(double(rho)));
            if(!isfinite(a))throw runtime_error("nonfinite");
        }
        return out;
    }
};
double sign(double x){return (x>0)-(x<0);}
double decision(Vec v,int broad){
    double a=0,b=0;
    if(broad)return sign(abs(v[16])-abs(v[17]));
    for(int j=0;j<8;++j){a+=sq(v[j]);b+=sq(v[j+8]);}
    return sign(a-b);
}
void trace(ostream& o,Sim &s,Vec v,int L){
    o<<"{\"rho\":"<<s.rho<<",\"L\":"<<L<<",\"points\":[";
    bool first=true;
    for(auto a:s.p){if(!first)o<<",";first=false;o<<"["<<a.t<<","<<a.x<<","<<a.y<<","<<a.z<<"]";}
    o<<"],\"fig\":[";for(int i=0;i<16;++i)o<<(i?",":"")<<v[i];
    o<<"],\"broad\":["<<v[16]<<","<<v[17]<<"]}\n";
}
struct Moment{
    double t=0,t2=0;
    void add(double a){t+=a;t2+=a*a;}
};
int main(int argc,char**argv){
    bool stable=argc==7&&string(argv[6])=="stable";
    if(argc!=6&&!stable){cerr<<"rho seed draws force_box trace.jsonl [stable]\n";return 1;}
    int rho=stoi(argv[1]),n=stoi(argv[3]);uint64_t seed=stoull(argv[2]);
    if(!(rho==1||rho==4||rho==16)||n<=0)return 2;
    Sim sim(rho,seed);
    ofstream tr(argv[5]);if(!tr)return 3;tr<<setprecision(17);
    int traced=0; Moment stats[35];
    for(int sample=0;sample<n;++sample){
        sim.draw(stoi(argv[4])!=0);
        Vec noise;for(double &x:noise)x=1e-10*sim.gaussian(sim.rng);
        array<Sim::Both,4> results{};
        array<StablePair,4> logs{};
        for(int k=0;k<4;++k){
            if(k>=2&&all_of(sim.pts.begin(),sim.pts.end(),[k](auto v){
                    return ((v.mask>>k)&1)==((v.mask>>(k-2))&1);})){
                results[k]=results[k-2];
                if(stable)logs[k]=logs[k-2];
            }else results[k]=sim.solve(k,stable?&logs[k]:nullptr);
            if(k==0 && traced<2 && sim.hit[0] && decision(results[0][0],0)!=0 && sim.p.size()<=220){
                for(int i=0;i<(rho==1?1:2);++i)trace(tr,sim,results[0][i],i+1);
                ++traced;
            }
        }
        stats[0].add((sign(sim.llr[0])-sign(sim.llr[1]))/4);
        stats[1].add((sim.hit[0]+sim.hit[1])/2.);
        stats[2].add(!sim.links.empty());
        for(int l=0;l<(rho==1?1:2);++l)
        for(int broad=0;broad<2;++broad)for(int noisy=0;noisy<2;++noisy){
            double a[4];
            for(int k=0;k<4;++k){
                Vec v=results[k][l];
                if(noisy)for(int j=0;j<18;++j)v[j]+=noise[j];
                a[k]=stable&&!noisy?logs[k][l].decide(broad):decision(v,broad);
            }
            int i=3+4*(4*l+2*broad+noisy);
            double full=(a[0]-a[1])/4,interior=(a[2]-a[3])/4;
            stats[i].add(full);
            stats[i+1].add(interior);
            stats[i+2].add(full-interior);
            stats[i+3].add((abs(a[0])+abs(a[1]))/2);
        }
    }
    cout<<rho<<" "<<seed<<" "<<n<<setprecision(17);
    for(auto v:stats)cout<<" "<<v.t<<" "<<v.t2;
    cout<<endl;
    return 0;
}
