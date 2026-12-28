// D102. Execute one fixed seed block. See PLAN102.md.
#define INTERIOR_NO_DRIVER
#include "interior.cpp"

constexpr double contrast[]={.50,.75,.90},fraction[]={.0001,.01,1};
constexpr int width[]={4,8,16};
struct Pixels: Trial {
    bool calibration;
    double ref;
    Moment90 results[3][3][3][4],ceiling[3];
    Pixels(int seed,double scale): Trial(64,seed),calibration(scale==0),ref(scale){}
    // Same conditional proposal as D90. Marginals now use the three
    // directional contrasts, or one homogeneous sample for calibration.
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
                double q=gate((p.t-.55)/.2)*gate((3.45-p.t)/.2)*tanh(12*quad(p));
                double coin=2*u()-1;
                unsigned mask=0;
                if(calibration)mask=coin<0;
                else for(int j=0;j<3;j++){
                    if(coin<contrast[j]*q)mask|=1u<<(2*j);
                    if(coin< -contrast[j]*q)mask|=2u<<(2*j);
                }
                if(mask)sites.push_back({p,mask});
            }
        }
        sort(sites.begin(),sites.end(),[](auto a,auto b){return a.p.t<b.p.t;});
    }
    void measure(bool check){
        draw();
        solve(check,calibration?1:63);
        double grid[3][6][256]{},delta[3]{};
        int fields=calibration?1:6;
        for(size_t i=0;i<sites.size();i++){
            auto p=sites[i].p;
            if(!in_cube(p,4))continue;
            double w=pulse(p,4)*kappa/(rho*sqrt(double(rho)));
            for(int g=0;g<3;g++){
                int n=width[g],y=int((p.y+.5)*n),z=int((p.z+.5)*n);
                if(y<0||y>=n||z<0||z>=n)throw runtime_error("pixel index");
                for(int k=0;k<fields;k++)grid[g][k][n*y+z]+=w*field[i][k];
            }
            if(!calibration)for(int h=0;h<3;h++)
                delta[h]+=w*abs(field[i][2*h]-field[i][2*h+1]);
        }
        if(calibration){
            double energy=0;
            for(double x:grid[1][0])energy+=x*x;
            if(!isfinite(energy))throw runtime_error("calibration");
            cout<<" "<<sqrt(energy);
            return;
        }
        for(int h=0;h<3;h++)ceiling[h].add(.5+.5*erf(delta[h]/(sqrt(8.)*.0096)));
        for(int g=0;g<3;g++){
            int n=width[g];
            double noise[256];
            for(int j=0;j<n*n;j++)noise[j]=normal(rng);
            for(int h=0;h<3;h++)for(int l=0;l<3;l++){
                double tau=ref*fraction[l]/n;
                double dist=0;
                long long score[2][3]{};
                for(int j=0;j<n*n;j++){
                    double a=grid[g][2*h][j],b=grid[g][2*h+1][j];
                    dist+=sq(a-b);
                    int y=2*(j/n)+1-n,z=2*(j%n)+1-n;
                    int side=decision(z*z-y*y);
                    for(int t=0;t<2;t++){
                        double x=abs((t?b:a)/tau+noise[j]);
                        if(!isfinite(x))throw runtime_error("pixel overflow");
                        unsigned k=unsigned(min(2047.,x+.5));
                        if(k>=4){
                            score[t][0]+=side*(int(logb(k))-1);
                            score[t][1]+=side;
                        }
                        score[t][2]+=side*int(k*k);
                    }
                }
                auto &r=results[h][g][l];
                for(int m=0;m<3;m++)
                    r[m].add(.5+.25*(decision(score[0][m])-decision(score[1][m])));
                r[3].add(.5+.5*erf(sqrt(dist/8)/tau));
            }
        }
    }
};
int main(int argc,char**argv){
    if(argc!=3)return 1;
    int seed=stoi(argv[1]);
    double ref=stod(argv[2]);
    if(!isfinite(ref)||ref<0)throw runtime_error("scale");
    Pixels p(seed,ref);
    cout<<setprecision(17)<<seed;
    for(int i=0;i<128;i++)p.measure(i==0);
    if(ref>0){
        for(auto &a:p.results)for(auto &b:a)for(auto &c:b)
            for(auto m:c)cout<<" "<<m.sum<<" "<<m.ss;
        for(auto m:p.ceiling)cout<<" "<<m.sum<<" "<<m.ss;
    }
    cout<<endl;
}
