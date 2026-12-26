// Exhaustive, unordered, distinct Nside-64 pixel-centre pairs. Stream binary input from Python.
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <vector>

template <typename T, typename Sum> int count_pairs(int n,int nfields) {
    std::vector<std::array<double,3>> pos(n);
    std::vector<T> values((size_t)n*nfields);
    std::cin.read(reinterpret_cast<char*>(pos.data()),n*sizeof(pos[0]));
    std::cin.read(reinterpret_cast<char*>(values.data()),values.size()*sizeof(T));
    if(!std::cin) return 3;
    std::array<double,4> edge;
    for(int k=0;k<4;k++) edge[k]=std::cos((48.-2*k)*std::acos(-1.)/180.);
    // Folding angles around 90 degrees maps the two triplets of bins onto one.
    std::vector<Sum> sums((size_t)nfields*6,0);
    for(int i=0;i<n;i++) {
        const double x=pos[i][0], y=pos[i][1], z=pos[i][2];
        const T *v=&values[i*nfields];
        for(int j=i+1;j<n;j++) {
            const double dot=x*pos[j][0]+y*pos[j][1]+z*pos[j][2];
            const double c=std::abs(dot);
            if(c < edge[0] || c >= edge[3]) continue;
            // The folded bins are half-open in absolute dot product.
            int band=c<edge[1] ? 2 : (c <edge[2] ? 1 : 0);
            if(dot < 0.) band=5-band;
            const T *u=&values[j*nfields];
            Sum *out=&sums[band*nfields];
            for(int k=0;k<nfields;k++)out[k]+=v[k]*u[k];
        }
    }
    std::cout.write(reinterpret_cast<const char*>(sums.data()),sums.size()*sizeof(sums[0]));
    return 0;
}

int main() {
    std::int32_t n, nfields;
    std::cin.read(reinterpret_cast<char*>(&n),sizeof(n));
    std::cin.read(reinterpret_cast<char*>(&nfields),sizeof(nfields));
    if(n < 2 || n > 100000 || nfields == 0 || nfields > 128 || nfields < -128) return 2;
    if(nfields > 0) return count_pairs<std::int8_t,std::int64_t>(n,nfields);
    return count_pairs<double,double>(n,-nfields);
}
