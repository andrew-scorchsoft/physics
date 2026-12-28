// Link finding for points of a 4D sprinkling in a causally convex region, sorted by time.
// gcc -O3 -march=native -fopenmp -shared -fPIC links.c -o links.so
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>
typedef long long ll;
// For each x, future links y>x. X: n*4 (t,x,y,z) sorted by t. vcut: skip pairs with rho*V>vcut (prob e^-vcut); vcut<=0: exact.
// returns malloc'd CSR (indices), fills indptr[n+1]
int* links4(const double*X,int n,double rho,double vcut,ll*indptr){
  int**L=malloc(n*sizeof(int*)); int*cnt=malloc(n*sizeof(int));
  double t2cut = vcut>0? sqrt(24*vcut/(M_PI*rho)) : 1e300;
  double*T=malloc(4*(size_t)n*sizeof(double)); double*A=T,*B=T+n,*C=T+2*(size_t)n,*D=T+3*(size_t)n;
  for(int i=0;i<n;i++){A[i]=X[4*i];B[i]=X[4*i+1];C[i]=X[4*i+2];D[i]=X[4*i+3];}
  #pragma omp parallel
  {
    int cap=1<<14; double*la=malloc(4*cap*sizeof(double)); int*li=malloc(cap*sizeof(int));
    double*s2=malloc(n*sizeof(double));
    #pragma omp for schedule(dynamic,16)
    for(int i=0;i<n;i++){
      int k=0; double a=A[i],b=B[i],c=C[i],d=D[i];
      for(int j=i+1;j<n;j++){double dt=A[j]-a,dx=B[j]-b,dy=C[j]-c,dz=D[j]-d; s2[j]=dt*dt-dx*dx-dy*dy-dz*dz;}
      for(int j=i+1;j<n;j++){
        if(s2[j]<=0||s2[j]>t2cut) continue;
        double t=A[j],x=B[j],y=C[j],z=D[j]; int ok=1;
        for(int m=0;m<k;m++){double dt=t-la[4*m],dx=x-la[4*m+1],dy=y-la[4*m+2],dz=z-la[4*m+3];
          if(dt*dt>dx*dx+dy*dy+dz*dz){ok=0;
             // move-to-front by swap keeps set; order irrelevant for test
             if(m>8){int h=m/2; double tmp[4]; memcpy(tmp,la+4*m,32);memcpy(la+4*m,la+4*h,32);memcpy(la+4*h,tmp,32);int q=li[m];li[m]=li[h];li[h]=q;}
             break;}}
        if(ok){ if(k==cap){cap*=2;la=realloc(la,4*cap*sizeof(double));li=realloc(li,cap*sizeof(int));}
          la[4*k]=t;la[4*k+1]=x;la[4*k+2]=y;la[4*k+3]=z;li[k++]=j;}
      }
      cnt[i]=k; L[i]=malloc((k+1)*sizeof(int)); memcpy(L[i],li,k*sizeof(int));
    }
    free(la);free(li);free(s2);
  }
  indptr[0]=0; for(int i=0;i<n;i++) indptr[i+1]=indptr[i]+cnt[i];
  int*ind=malloc((indptr[n]+1)*sizeof(int));
  for(int i=0;i<n;i++){memcpy(ind+indptr[i],L[i],cnt[i]*sizeof(int));free(L[i]);}
  free(L);free(cnt);free(T); return ind;
}
void freeint(int*p){free(p);}
// y = (L - L^T) x for upper-triangular CSR L of ones. nt threads.
void antimul(const int*ind,const ll*ptr,int n,const double*x,double*y,int nt){
  double*buf=calloc((size_t)n*nt,sizeof(double));
  #pragma omp parallel num_threads(nt)
  { int id=omp_get_thread_num(); double*b=buf+(size_t)id*n;
    #pragma omp for schedule(static,256)
    for(int i=0;i<n;i++){double s=0,xi=x[i]; for(ll k=ptr[i];k<ptr[i+1];k++){s+=x[ind[k]]; b[ind[k]]-=xi;} b[i]+=s;}
    #pragma omp for schedule(static)
    for(int i=0;i<n;i++){double s=0;for(int t=0;t<nt;t++)s+=buf[(size_t)t*n+i];y[i]=s;}
  }
  free(buf);
}
// massive K_R f and K_R^T f, K_R = G(1+m2 G)^-1, G=a*U^T (row x, col y<x). Online substitution: g=K f solves g_x = a*sum_{y<x}(f_y - m2 g_y)
void Kmul(const int*ind,const ll*ptr,int n,double a,double m2,const double*f,double*g,int transpose){
  if(!transpose){ memset(g,0,n*sizeof(double));            // push forward
    for(int i=0;i<n;i++){double c=a*(f[i]-m2*g[i]); for(ll k=ptr[i];k<ptr[i+1];k++) g[ind[k]]+=c;} }
  else for(int i=n-1;i>=0;i--){double s=0; for(ll k=ptr[i];k<ptr[i+1];k++) s+=f[ind[k]]-m2*g[ind[k]]; g[i]=a*s;}
}
// 2D: points sorted by u; rank r of v in 1..n. same recursion with full causal relation via Fenwick tree
void Kmul2(const int*r,int n,double a,double m2,const double*f,double*g,int transpose){
  double*b=calloc(n+2,sizeof(double));
  if(!transpose) for(int i=0;i<n;i++){double s=0;for(int j=r[i]-1;j>0;j&=j-1)s+=b[j]; g[i]=a*s; double c=f[i]-m2*g[i]; for(int j=r[i];j<=n;j+=j&-j)b[j]+=c;}
  else for(int i=n-1;i>=0;i--){int q=n+1-r[i];double s=0;for(int j=q-1;j>0;j&=j-1)s+=b[j]; g[i]=a*s; double c=f[i]-m2*g[i]; for(int j=q;j<=n;j+=j&-j)b[j]+=c;}
  free(b);
}
