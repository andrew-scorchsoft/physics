// Forward substitution. One future bitset per point, blocks of past rows.
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <omp.h>
using std::vector;
using Word=uint64_t;
struct Edge {int y,n;};
static inline double interval(const double* p,const double* q){
    double t=p[0]-q[0],x=p[1]-q[1],y=p[2]-q[2],z=p[3]-q[3];
    return t*t-(x*x+y*y+z*z);
}
extern "C" void solve(int n,const double *p,const double *cw,const double *grid,
                       const double *poly,double *out,int threads){
    int w=(n+63)/64, batch=512;
    vector<Word> fut(size_t(w)*n),past(size_t(batch)*w);
    vector<vector<Edge>> row(batch);
    vector<double> col[4];
    for(int k=0;k<4;k++){
        col[k].resize(64*w);
        for(int i=0;i<n;i++) col[k][i]=p[4*i+k];
    }
    auto mask=[&](int i,int m){
        Word a=0;
        const double *q=p+4*i;
        #pragma omp simd reduction(|:a)
        for(int j=0;j<64;j++){
            double t=col[0][64*m+j]-q[0],x=col[1][64*m+j]-q[1];
            double y=col[2][64*m+j]-q[2],z=col[3][64*m+j]-q[3];
            a|=Word(t*t>x*x+y*y+z*z)<<j;
        }
        return a;
    };
    #pragma omp parallel for num_threads(threads) schedule(dynamic,32)
    for(int i=0;i<n;i++){
        auto *f=fut.data()+size_t(i)*w;
        for(int m=i/64;m<w;m++) f[m]=mask(i,m);
        f[i/64]&=~((Word(1)<<(i%64))-1);
    }
    for(int lo=0;lo<n;lo+=batch){
        int b=std::min(n-lo,batch);
        #pragma omp parallel num_threads(threads)
        {
            #pragma omp for schedule(static)
            for(int a=0;a<b;a++){
                int i=lo+a;
                Word *r=past.data()+size_t(a)*w;
                row[a].clear();
                for(int m=0;m<=i/64;m++)r[m]=mask(i,m);
                r[i/64]&=(Word(1)<<(i%64))-1;
            }
            for(int first=0;first<=(lo+b-1)/64;first+=2){
                #pragma omp for schedule(static) nowait
                for(int a=0;a<b;a++){
                    int last=(lo+a)/64;
                    const Word *r=past.data()+size_t(a)*w;
                    for(int m=first;m<=std::min(last,first+1);m++){
                        for(Word z=r[m];z;z&=z-1){
                            int y=64*m+__builtin_ctzll(z);
                            const Word *f=fut.data()+size_t(y)*w;
                            int c=0;
                            #pragma omp simd reduction(+:c)
                            for(int j=m;j<=last;j++) c+=__builtin_popcountll(r[j]&f[j]);
                            row[a].push_back({y,c});
                        }
                    }
                }
            }
        }
        for(int a=0;a<b;a++){
            int i=a+lo;
            double *v=out+18*i;
            double tip[18]={};
            for(int k=0;k<6;k++)tip[k*3+2]=1;
            const double zero[4]={};
            for(int h=-1;h<int(row[a].size());h++){
                int y=h<0?-1:row[a][h].y;
                int c=h<0?int(row[a].size()):row[a][h].n;
                double u=interval(p+4*i,y<0?zero:p+4*y);
                double V=(M_PI/24)*u*u;
                int j=std::min(6000,int(V/.01));
                double e=std::exp(-V);
                const double *s=y<0?tip:out+18*y;
                for(int k=0;k<2;k++){
                    double val=0;
                    for(int l=7;l>=0;l--)val=val*V+poly[2*l+k];
                    double weights[3]={cw[2*c+k],grid[2*j+k],e*val};
                    for(int m=0;m<3;m++){
                        int base=(2*m+k)*3;
                        for(int r=0;r<3;r++)v[base+r]+=weights[m]*s[base+r];
                    }
                }
            }
            for(int k=0;k<6;k++){
                if(p[4*i]<1)v[3*k]=1;
                if(p[4*i]<.7)v[3*k+1]=1;
            }
        }
    }
}
