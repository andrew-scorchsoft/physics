// Forward solve on a time-sorted sample. Compile with -ffp-contract=off,
// no fast-math, for reproducible predicate, Horner and summation order.
// Keep only the upper triangle of future bits (rounded out to chunks of
// 512 points). Intersect with past rows built for a moving batch. The
// bit indices are always the original time ranks. Padding beyond n never
// contributes because past rows are masked and unused bits remain zero.
#include <vector>
#if defined(__AVX512F__)
#include <immintrin.h>
#endif
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <omp.h>
using std::vector;
using Word=uint64_t;
static inline double interval(const double* p,const double* q){
    double t=p[0]-q[0],x=p[1]-q[1],y=p[2]-q[2],z=p[3]-q[3];
    return t*t-(x*x+y*y+z*z);
}
extern "C" void solve(int n,const double *p,const double *cw,const double *grid,
                       const double *poly,double *out,int threads){
    constexpr int batch=2048, tile=64; // batch divisible by 512
    int w=(n+511)/512*8;
    vector<size_t> offset(n+1);
    vector<int> begin(n),end(n);
    for(int i=0;i<n;i++) offset[i+1]=offset[i]+w-i/512*8;
    vector<Word> data(offset[n]+size_t(batch)*w+8);
    auto *fut=data.data()+((-uintptr_t(data.data()))&63)/8;
    auto *past=fut+offset[n];
    vector<double> col[4];
    for(int k=0;k<4;k++){
        col[k].resize(64*w);
        for(int i=0;i<n;i++) col[k][i]=p[4*i+k];
    }
    auto mask=[&](int i,int m){
        Word a=0;
        const double *q=p+4*i;
#if defined(__AVX512F__)
        auto t0=_mm512_set1_pd(q[0]),x0=_mm512_set1_pd(q[1]);
        auto y0=_mm512_set1_pd(q[2]),z0=_mm512_set1_pd(q[3]);
        for(int j=0;j<64;j+=8){
            auto t=_mm512_loadu_pd(col[0].data()+64*m+j)-t0;
            auto x=_mm512_loadu_pd(col[1].data()+64*m+j)-x0;
            auto y=_mm512_loadu_pd(col[2].data()+64*m+j)-y0;
            auto z=_mm512_loadu_pd(col[3].data()+64*m+j)-z0;
            a|=Word(_mm512_cmp_pd_mask(t*t,x*x+y*y+z*z,_CMP_GT_OQ))<<j;
        }
#else
        #pragma omp simd reduction(|:a)
        for(int j=0;j<64;j++){
            double t=col[0][64*m+j]-q[0],x=col[1][64*m+j]-q[1];
            double y=col[2][64*m+j]-q[2],z=col[3][64*m+j]-q[3];
            a|=Word(t*t>x*x+y*y+z*z)<<j;
        }
#endif
        return a;
    };
    double tip[18]={};
    for(int k=0;k<6;k++)tip[k*3+2]=1;
    const double zero[4]={};
    auto add=[&](int i,int y,int c){
        double *v=out+18*i;
        double u=interval(p+4*i,y<0?zero:p+4*y);
        double V=(M_PI/24)*u*u;
        int j=std::min(6000,int(V/.01));
        #ifdef BENCHMARK_BD
        j=c; // table8.py supplies two copies of the BD count weights here
        #endif
        double e=std::exp(-V);
        const double *s=y<0?tip:out+18*y;
#if defined(__AVX512F__)
        __m128d v2=_mm_set1_pd(V),val=_mm_loadu_pd(poly+14);
        for(int l=6;l>=0;l--)val=val*v2+_mm_loadu_pd(poly+2*l);
        const __m128d weights[]={_mm_loadu_pd(cw+2*c),_mm_loadu_pd(grid+2*j),val*_mm_set1_pd(e)};
        for(int m=0;m<3;m++){
            auto wt=_mm512_permutexvar_pd(_mm512_setr_epi64(0,0,0,1,1,1,0,0),_mm512_castpd128_pd512(weights[m]));
            auto src=_mm512_maskz_loadu_pd(63,s+6*m);
            auto dst=_mm512_maskz_loadu_pd(63,v+6*m);
            _mm512_mask_storeu_pd(v+6*m,63,dst+wt*src);
        }
#else
        for(int k=0;k<2;k++){
            double val=0;
            for(int l=7;l>=0;l--) val=val*V+poly[2*l+k];
            double weights[3]={cw[2*c+k],grid[2*j+k],e*val};
            for(int m=0;m<3;m++){
                int base=(2*m+k)*3;
                for(int r=0;r<3;r++)v[base+r]+=weights[m]*s[base+r];
            }
        }
#endif
    };
    // Skip only empty outer chunks. The previous batch used lower
    // time ranks, so recycling past buffers cannot leave stale high bits.
    auto between=[&](int i,int y,const Word *r){
        const int last=end[i];
        const int from=begin[y];
        const Word *f=fut+offset[y]+(from-y/512*8);
#if defined(__AVX512VPOPCNTDQ__)
        __m512i sums=_mm512_setzero_si512();
        for(int j=from;j<last;j+=8){
            const auto a=_mm512_load_si512(r+j),b=_mm512_load_si512(f+j-from);
            sums=_mm512_add_epi64(sums,_mm512_popcnt_epi64(a&b));
        }
        return int(_mm512_reduce_add_epi64(sums));
#else
        Word c=0;
        #pragma omp simd reduction(+:c)
        for(int j=from;j<last;j++) c+=__builtin_popcountll(r[j]&f[j-from]);
        return int(c);
#endif
    };
    auto edges=[&](int i,const Word *r,int first,int end){
        for(int m=first;m<end;m++){
            for(Word z=r[m];z;z&=z-1){
                int y=64*m+__builtin_ctzll(z);
                add(i,y,between(i,y,r));
            }
        }
    };
    #pragma omp parallel num_threads(threads)
    {
        #pragma omp for schedule(dynamic,32)
        for(int i=0;i<n;i++){
            auto *f=fut+offset[i];
            int from=i/512*8;
            for(int m=i/64;m<w;m++) f[m-from]=mask(i,m);
            f[i/64-from]&=~((Word(1)<<(i%64))-1);
            int first=0;
            while(first<w-from && !f[first])first++;
            begin[i]=from+first/8*8;
        }
        for(int lo=0;lo<n;lo+=batch){
            int b=std::min(n-lo,batch);
            #pragma omp for schedule(dynamic,1)
            for(int t=0;t<b;t+=tile){
                int top=std::min(b,t+tile);
                for(int a=t;a<top;a++){
                    int i=lo+a;
                    Word *r=past+size_t(a)*w;
                    for(int m=0;m<=i/64;m++) r[m]=mask(i,m);
                    r[i/64]&=(Word(1)<<(i%64))-1;
                    int count=0;
                    for(int m=0;m<=i/64;m++) count+=__builtin_popcountll(r[m]);
                    int last=i/64+1;
                    while(last>0 && !r[last-1])last--;
                    end[i]=(last+7)/8*8;
                    add(i,-1,count);
                }
                // 64 receivers can share a source's future bits. Their
                // past values outside the batch are already final. Visit
                // these earlier sources in increasing order for each row.
                Word active=top-t==64?~Word(0):((Word(1)<<(top-t))-1);
                for(int y=0;y<lo;y++){
                    Word work=fut[offset[y]+(t+lo)/64-y/512*8]&active;
                    for(Word z=work;z;z&=z-1){
                        int a=t+__builtin_ctzll(z),i=lo+a;
                        add(i,y,between(i,y,past+size_t(a)*w));
                    }
                }
            }
            // Within a batch, only very short delays remain. Preserve causal order.
            #pragma omp single
            for(int a=0;a<b;a++){
                int i=lo+a;
                edges(i,past+size_t(a)*w,lo/64,i/64+1);
                for(int k=0;k<6;k++){
                    if(p[4*i]<1)out[18*i+3*k]=1;
                    if(p[4*i]<.7)out[18*i+3*k+1]=1;
                }
            }
        }
    }
}
