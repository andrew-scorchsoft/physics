// Higher-density held-out experiment in HIGH90.md.
#define INTERIOR_NO_DRIVER
#include "interior.cpp"

struct High: Trial {
    using Trial::Trial;
    Moment90 stats[9];
    void perform(bool check){
        draw();
        sites.erase(remove_if(sites.begin(),sites.end(),[](auto p){return !(p.mask&3);}),sites.end());
        solve(check,3);
        array<array<double,51>,2> out{};
        double total=0;
        for(size_t i=0;i<sites.size();i++){
            Point pt=sites[i].p;
            if(!in_cube(pt,4))continue;
            double scale=pulse(pt,4)*kappa/(rho*sqrt(double(rho)));
            total+=scale*abs(field[i][0]-field[i][1]);
            Signals g=gains90(pt);
            for(int k=0;k<2;k++){
                double v=scale*field[i][k];
                if(!isfinite(v))throw runtime_error("overflow");
                for(size_t z=1;z<g.size();z++)out[k][z]+=v*g[z];
                double q=quad(pt),x=8*abs(q);
                if(x<8){
                    int j=int(x);x-=j;
                    out[k][35+8*(q<0)+j]+=v*decision(q>0?pt.z:pt.y)*gate(20*x)*gate(20*(1-x));
                }
            }
        }
        for(int j=1;j<51;j++){
            double e=normal(rng)*1e-10;
            for(auto &v:out)v[j]=abs(v[j]+e);
        }
        for(int b=0;b<4;b++){
            int start=b?3+(b-1)*16:1,len=b?8:1;
            double a=.5,d=.5;
            for(int k=0;k<2;k++){
                double energy[2]{},logmag[2]{};
                for(int side=0;side<2;side++)for(int j=0;j<len;j++){
                    double z=out[k][start+side*len+j];
                    energy[side]+=z*z;logmag[side]+=log1p(z/1e-10);
                }
                a+=.25*(1-2*k)*decision(energy[0]-energy[1]);
                d+=.25*(1-2*k)*decision(logmag[0]-logmag[1]);
            }
            stats[2*b].add(a);stats[2*b+1].add(d);
        }
        stats[8].add(.5+.5*erf(total/(sqrt(8.)*.0096)));
    }
};
int main(int argc,char**argv){
    if(argc!=2)return 1;
    int seed=stoi(argv[1]);
    High trial(64,seed);
    for(int i=0;i<256;i++)trial.perform(i==0);
    cout<<setprecision(17)<<seed;
    for(auto m:trial.stats)cout<<" "<<m.sum<<" "<<m.ss;
    cout<<endl;
}
