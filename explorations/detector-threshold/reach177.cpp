// Outward-rounded spatial sums for REACH177.md, driven by check_reach177.py.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
using I = std::int64_t;
using Wide = __int128_t;
constexpr int N=64, R=5*N/2, K=R+N, J=8;
constexpr I scale=1000000;
using Grid=std::array<std::array<I,R>,R>;
using Prefix=std::array<std::array<I,K+1>,K+1>;
I up(I a,I b){return (a+b-1)/b;}
I sq(I x){return x*x;}
I pos(I x){return sq(std::max<I>(x,0));}

// Upper polynomial for 1-exp(-x), 0 <= x <= 1.
std::vector<I> hit_table(){
    std::vector<I> h(scale+1);
    const Wide s=scale, den=120*s*s*s*s;
    for(Wide i=0;i<=scale;i++){
        Wide num=i*(den-i*(60*s*s*s-i*(20*s*s-i*(5*s-i))));
        h[i]=(num+den-1)/den;
    }
    return h;
}

// time is the upper time gap and axial the lower signed offset, in grid units.
void hits(int time, int axial, Grid& out, const std::vector<I>& table){
    std::array<I,2*K*K+1> vol{};
    const int limit=4*N*time;
    for(int j=0;j<J;j++){
        I t=time-j*(N/J), den=2*N*t, q=2*t*(N-axial-j*(N/J));
        for(int r=0;r<=limit && r<q;r++){
            I a=q-r;
            I num=pos(a)-pos(a-den)-pos(a-den/J)+pos(a-den-den/J);
            vol[r]+=up(num*scale,2*den*den);
        }
    }
    // Integrate over a translated unit square using prefix sums.
    Prefix sum{};
    for(int i=0;i<K;i++){
        I row=0, x=i-N/2;
        for(int j=0;j<K;j++){
            I y=j-N/2;
            row+=vol[std::min(sq(x),sq(x+1))+std::min(sq(y),sq(y+1))];
            sum[i+1][j+1]=sum[i][j+1]+row;
        }
    }
    for(int i=0;i<R;i++)for(int j=0;j<R;j++){
        I cells=sum[i+N][j+N]-sum[i][j+N]-sum[i+N][j]+sum[i][j];
        out[i][j]=table[std::min(scale,up(cells,N*N))];
    }
}
int main(){
    const auto table=hit_table();
    for(int i=0;i<N;i++){
        std::array<Wide,7> sums{};
        for(int j=-N;j<N;j++){
            Grid left,right;
            hits(5*N/2+i+1,j,left,table);
            hits(5*N/2-i,-j-1,right,table);
            const I a2=std::max(sq(i+j),sq(i+j+2));
            for(int b=0;b<R;b++)for(int c=0;c<R;c++){
                I p=up(left[b][c]*right[b][c],scale);
                if(!p) continue;
                I b2=sq(b+1), c2=sq(c+1);
                sums[0]+=p;
                sums[1]+=p*a2;
                sums[2]+=p*a2*a2;
                sums[3]+=p*b2;
                sums[4]+=p*b2*b2;
                sums[5]+=p*b2*c2;
                sums[6]+=p*a2*b2;
            }
        }
        std::cout<<i;
        for(Wide t:sums){
            if(t<0 || t>INT64_MAX) return 1;
            std::cout<<" "<<I(t);
        }
        std::cout<<"\n";
    }
}
