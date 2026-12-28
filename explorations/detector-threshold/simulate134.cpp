// Numerical stress test only. See TRIAL134.md. Compile with C++17.
#define D61_NO_MAIN
#include "finite_sample.cpp"
using Row = array<double,5>;
constexpr double u134=.36, B134=3-u134, e134=1-u134/2;
constexpr double t134=.7947471752546816;
const Row shifts={0,sqrt(.5),1,0,sqrt(t134)};
array<double,3> contrast(Row v) {
    return {v[0], (2*(v[1]-v[0])-(v[2]-v[0]))/(B134*.5),
            ((v[4]-v[3])/t134-e134*(v[2]-v[0]))/(2*B134*u134)};
}
struct Trial {
    Poisson rng;
    Solve solve{1};
    ofstream& trace;
    int left=4;
    Trial(uint64_t seed, ofstream& file):rng(1,seed,true),trace(file){}
    Row draw(int power, bool score, Row& weights){
        auto& a=rng.src; auto& b=rng.det;
        rng.endpoints(a,0); rng.endpoints(b,4);
        weights.fill(1);
        bool linked=false;
        for(auto p:a)for(auto q:b)if(past(p,q))linked=true;
        if(!linked&&!score)return {};
        vector<Point> pts[5];
        for(auto& v:pts){v=a; v.insert(v.end(),b.begin(),b.end());}
        double poly[5][21]={};
        for(auto& row:poly)row[0]=1;
        int n=rng.number(score?250:500);
        for(int j=0;j<n;j++){
            double t=5*rng.u()-.5;
            Point p{t,t+2*rng.u()-1,5*rng.u()-2.5,5*rng.u()-2.5};
            if(in_cube(p,0)||in_cube(p,4))continue;
            double s=t-2;
            bool inside=linked && any_of(a.begin(),a.end(),[&](Point x){return past(x,p);})
                           && any_of(b.begin(),b.end(),[&](Point x){return past(p,x);});
            if(!score&&!inside)continue;
            double f=abs(s)<1?.25*s*pow(1-s*s,power):0;
            double threshold=score?0:2*rng.u();
            if(score&&inside)pts[0].push_back(p);
            if(score&&f==0)continue;
            for(int i=0;i<5;i++){
                double delta=4*f*(sq(p.z+shifts[i])-sq(i<3?p.y:p.x-2));
                if(abs(delta)>=1)throw runtime_error("invalid thinning envelope");
                if(score){
                    for(int k=20;k>0;k--)poly[i][k]+=delta*poly[i][k-1];
                }else if(threshold<1+delta)pts[i].push_back(p);
            }
        }
        Row values{};
        for(int i=0;i<5;i++){
            if(score)for(int k=2;k<=20;k+=2)weights[i]+=poly[i][k];
            if(!linked)continue;
            if(score&&i){values[i]=values[0];continue;}
            values[i]=solve(pts[i]).first;
            if(left>0&&values[i]!=0){
                --left;
                trace<<values[i]<<" "<<pts[i].size()<<"\n";
                for(auto p:pts[i])trace<<p.t<<" "<<p.x<<" "<<p.y<<" "<<p.z<<"\n";
            }
        }
        return values;
    }
};
int main(int argc,char** argv){
    if(argc!=6)return 1;
    int power=stoi(argv[1]),n=stoi(argv[3]); bool score=stoi(argv[2])!=0;
    if((power!=37&&power!=50)||n<2)return 2;
    ofstream out(argv[4]);if(!out)return 3;out<<setprecision(17);
    Trial trial(uint64_t(stoull(argv[5]))+power*2+score,out);
    long double sum[3]={},sum2[3]={};
    for(int j=0;j<n;j++){
        Row l,r,v;
        auto a=trial.draw(power,score,l);
        auto b=trial.draw(power,score,r);
        for(int i=0;i<5;i++)v[i]=2*sq(sin(ldexp(a[i]-b[i],27)))*l[i]*r[i];
        auto q=contrast(v);
        for(int k=0;k<3;k++){sum[k]+=q[k];sum2[k]+=sq(q[k]);}
    }
    cout<<setprecision(9)<<power<<" "<<(score?"score":"direct")<<" "<<n;
    for(int k=0;k<3;k++)cout<<" "<<sum[k]/n<<" "<<sqrt((sum2[k]-sum[k]*sum[k]/n)/(n*(n-1.L)));
    cout<<endl;
}
