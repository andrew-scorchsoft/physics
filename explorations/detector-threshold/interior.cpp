// G21: predeclared experiment in PLAN90.md. Compile with C++17.
#define D61_NO_MAIN
#include "finite_sample.cpp"
#include <string>
double gate(double x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    return 1/(1+exp(1/x-1/(1-x)));
}
double quad(Point p) { return 4*(sq(p.z)-sq(p.y)); }
using Signals = array<double,35>;
Signals gains90(Point p) {
    const double edges[2][9]={{.2156,.2350,.2498,.2640,.2792,.2966,.3188,.3524,1},
                               {0,.025,.05,.09,.14,.21,.30,.45,1}};
    Signals g{}; g[0]=1;
    for(int side=0;side<2;++side) {
        double q=quad(p);
        if(q>0){
            g[1+side]=2*p.z*exp(.05*(1-1/q));
            for(int b=0;b<2;b++) for(int j=0;j<8;j++){
                double x=(q-edges[b][j])/(edges[b][j+1]-edges[b][j]);
                g[3+16*b+8*side+j]=(p.z>0?1:-1)*gate(20*x)*gate(20*(1-x));
            }
        }
        swap(p.y,p.z);
    }
    return g;
}
int decision(double a) {return (a>0)-(a<0);}
struct Moment90 {
    double sum=0, ss=0;
    void add(double x) {sum+=x;ss+=x*x;}
};
struct Site {Point p; unsigned mask;};
using Fields=array<double,8>;
struct Trial {
    int rho;
    mt19937_64 rng;
    normal_distribution<double> normal;
    vector<Point> source,receiver;
    vector<Site> sites;
    vector<Fields> field;
    vector<uint64_t> before,after,active;
    Moment90 accuracy[16][25],bound[4][3];
    double powers[24];
    Trial(int r,uint64_t seed):rho(r),rng(seed){
        for(int i=0;i<24;i++) powers[i]=pow(10.,i-15);
    }
    double u(){return generate_canonical<double,53>(rng);}
    int count(double mean){return poisson_distribution<int>(mean)(rng);}
    void endpoints(vector<Point>& pts,int s){
        pts.clear();
        for(int i=count(rho);i;i--){
            Point p{s+u()-.5,s+u()-.5,u()-.5,u()-.5};
            pts.push_back(p);sites.push_back({p,255});
        }
    }
    void draw(){
        sites.clear();
        endpoints(source,0);endpoints(receiver,4);
        double um=10,up=-1,vm=1,vp=-1;
        for(auto a:source){um=min(um,a.t+a.x);vm=min(vm,a.t-a.x);}
        for(auto b:receiver){up=max(up,b.t+b.x);vp=max(vp,b.t-b.x);}
        if(um<up && vm<vp){
            double rad=.5+.5*sqrt((up-um)*(vp-vm));
            double volume=.5*(up-um)*(vp-vm)*sq(2*rad);
            for(int i=count(2*rho*volume);i;i--){
                double l=um+u()*(up-um),d=vm+u()*(vp-vm);
                Point p{.5*(l+d),.5*(l-d),rad*(2*u()-1),rad*(2*u()-1)};
                if(in_cube(p,0)||in_cube(p,4))continue;
                if(!any_of(source.begin(),source.end(),[&](Point a){return past(a,p);})||
                   !any_of(receiver.begin(),receiver.end(),[&](Point b){return past(p,b);}))continue;
                double w=gate((p.t-.55)/.2)*gate((3.45-p.t)/.2),a=.9*w*tanh(12*quad(p));
                double h[]={a,a*tanh(4*(p.t-2)),.9*w,.25*w},r=2*u();
                unsigned mask=0;
                for(int j=0;j<4;j++){
                    if(r<1+h[j])mask|=1u<<(2*j);
                    if(r<1-h[j])mask|=2u<<(2*j);
                }
                if(mask)sites.push_back({p,mask});
            }
        }
        sort(sites.begin(),sites.end(),[](auto a,auto b){return a.p.t<b.p.t;});
    }
    void solve(bool check, unsigned selected=255) {
        size_t n=sites.size(),stride=(n+63)/64;
        before.assign(n*stride,0);after.assign(n*stride,0);active.assign(8*stride,0);
        field.resize(n);
        for(size_t j=0;j<n;++j){
            auto [p,m]=sites[j];
            field[j].fill(pulse(p,0));
            for(int k=0;k<8;k++)if(m&(1u<<k))active[k*stride+j/64]|=uint64_t(1)<<(j%64);
            for(size_t i=j;i-->0;){
                if(!past(sites[i].p,p))continue;
                auto left=&after[i*stride],right=&before[j*stride];
                // Intersect the open interval in the union order with each mask.
                unsigned joint=sites[i].mask&m&selected;
                while(joint){
                    int k=__builtin_ctz(joint);joint&=joint-1;
                    int z=0;
                    for(size_t h=i/64;h<=j/64 && z<6;h++)
                        z+=__builtin_popcountll(left[h]&right[h]&active[k*stride+h]);
                    if(z<6)field[j][k]+=field[i][k]*(c[z]/79403.);
                }
                left[j/64]|=uint64_t(1)<<(j%64);
                right[i/64]|=uint64_t(1)<<(i%64);
            }
        }
        if(check)for(int k=0;k<8;k++)if(selected&(1u<<k)){
            vector<Point> p;
            for(auto s:sites)if(s.mask&(1u<<k))p.push_back(s.p);
            Solve old(1); old(p);
            size_t t=0;
            for(size_t i=0;i<n;i++)if(sites[i].mask&(1u<<k)){
                double v=old.fc[t++];
                if(abs(field[i][k]-v)>1e-11*(1+abs(v)))throw runtime_error("solve mismatch");
            }
        }
    }
    void score(){
        const double tau[]={1e-10,1e-14,.0096};
        Signals out[8]{},noise;
        for(double &z:noise)z=normal(rng);
        double diff[4]{},factor=kappa/(rho*sqrt(double(rho)));
        for(size_t i=0;i<sites.size();i++){
            Point p=sites[i].p;
            if(!in_cube(p,4))continue;
            double wt=pulse(p,4)*factor;
            Signals g=gains90(p);
            for(int k=0;k<8;k++){
                double v=wt*field[i][k];
                if(!isfinite(v))throw runtime_error("overflow");
                for(int j=0;j<35;++j)out[k][j]+=v*g[j];
            }
            for(int k=0;k<4;k++)diff[k]+=wt*abs(field[i][2*k]-field[i][2*k+1]);
        }
        for(int h=0;h<4;h++){
            for(int t=0;t<3;t++)bound[h][t].add(.5+.5*erf(diff[h]/(sqrt(8.)*tau[t])));
            for(int t=0;t<2;t++){
                int counts[3][25]{};
                for(int side=0;side<2;side++){
                    int sign=1-2*side;
                    Signals v=out[2*h+side];
                    for(int j=0;j<35;j++)v[j]=abs(v[j]+tau[t]*noise[j]);
                    if(h>=2){
                        for(int m=0;m<24;m++)counts[0][m]+=sign*decision(v[0]-powers[m]);
                        continue;
                    }
                    for(int b=0;b<3;b++){
                        int a=b==0?1:b==1?3:19,n=b==0?1:8;
                        double left=0,right=0;
                        int votes[24]{};
                        for(int j=0;j<n;j++){
                            double l=v[a+j],r=v[a+n+j];
                            left+=l*l;right+=r*r;
                            for(int m=0;m<24;m++)votes[m]+=(l>powers[m])-(r>powers[m]);
                        }
                        for(int m=0;m<24;m++)counts[b][m]+=sign*decision(votes[m]);
                        counts[b][24]+=sign*decision(left-right);
                    }
                }
                for(int b=0;b<(h<2?3:1);b++){
                    int row=h<2?6*h+3*t+b:12+2*(h-2)+t;
                    for(int m=0;m<(h<2?25:24);m++)
                        accuracy[row][m].add(.5+.25*counts[b][m]);
                }
            }
        }
    }
};
#ifndef INTERIOR_NO_DRIVER
int main(int argc,char**argv){
    if(argc!=4)return 1;
    int r=stoi(argv[1]),seed=stoi(argv[2]),n=stoi(argv[3]);
    Trial tr(r,seed);
    for(int i=0;i<n;i++){tr.draw();tr.solve(i==0);tr.score();}
    cout<<setprecision(17)<<r<<" "<<seed<<" "<<n<<"\n";
    for(auto &a:tr.accuracy){
        for(auto m:a)cout<<m.sum<<" "<<m.ss<<" ";
        cout<<"\n";
    }
    for(auto &a:tr.bound){
        for(auto m:a)cout<<m.sum<<" "<<m.ss<<" ";
        cout<<"\n";
    }
    return 0;
}
#endif
