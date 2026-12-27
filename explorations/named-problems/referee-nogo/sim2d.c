// Referee's own code. 2D sprinkling in a causal diamond with 0 and x added; phi by forward recursion.
// mode 0: U=-k (constant). mode 1: smeared 2D operator, U=2 e (1-e)^n[1-2en/(1-e)+e^2 n(n-1)/(2(1-e)^2)]
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned long long s[2];
static double rnd(){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b)>>11)*0x1p-53;}
static int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return (x>y)-(x<y);}
int main(int c,char**v){int mode=atoi(v[1]);double k=atof(v[2]),V=atof(v[3]);int R=atoi(v[4]);s[0]=atoi(v[5])*7919+1;s[1]=88172645463325252ULL;
 for(int i=0;i<99;i++)rnd();
 int M=(int)(V+10*sqrt(V)+20);double*u=malloc(M*8),*w=malloc(M*8),*ph=malloc((M+2)*8),*U=malloc((M+2)*8);
 for(int n=0;n<M+2;n++)U[n]=mode?2*k*pow(1-k,n)*(1-2*k*n/(1-k)+k*k*n*(double)(n-1)/2/(1-k)/(1-k)):-k;
 int*col=malloc((M+2)*sizeof(int));
 for(int r=0;r<R;r++){ // Poisson(V)
  double L=0;int n=-1;while(L<V){L-=log(1-rnd());n++;} if(n>=M)n=M-1;
  for(int i=0;i<n;i++)u[i]=rnd(); // order in u is index order; v iid
  for(int i=0;i<n;i++)w[i]=rnd();
  // points indexed 1..n in u order; 0 bottom, n+1 top
  // ph[j]=U[n(0,j)]+sum_{i<j,w_i<w_j}U[n(i,j)]ph[i]; walk i downward from j, count with Fenwick-free insertion list
  // n(i,j)= # m in(i,j) with w_i<w_m<w_j
  int m=n+2;double*W=malloc(m*8);W[0]=-1;W[m-1]=2;for(int i=0;i<n;i++)W[i+1]=w[i];
  // ranks
  double*srt=malloc(n*8);for(int i=0;i<n;i++)srt[i]=w[i];qsort(srt,n,8,cmp);
  int*rk=malloc(m*sizeof(int));rk[0]=0;rk[m-1]=n+1;for(int i=0;i<n;i++){int a=0,b=n-1;while(a<b){int q=(a+b)/2;if(srt[q]<w[i])a=q+1;else b=q;}rk[i+1]=a+1;}
  ph[0]=1;for(int j=1;j<m;j++)ph[j]=0;
  if(!mode){double*F=calloc(m+2,8);for(int q=1;q<=m;q+=q&-q)F[q]+=1; /*rank0 at pos1*/
   for(int j=1;j<m;j++){double t=0;for(int q=rk[j];q>0;q-=q&-q)t+=F[q];ph[j]=-k*t;for(int q=rk[j]+1;q<=m;q+=q&-q)F[q]+=ph[j];}free(F);}
  else for(int i=0;i<m-1;i++){ // push from i: ph[i] final. cnt of m>i with rk>rk_i below rk_j, processed in order j
    int B=m+1;static int*fw=0;static int cap=0;if(cap<B+2){fw=realloc(fw,(B+2)*sizeof(int));cap=B+2;}
    for(int q=0;q<=B;q++)fw[q]=0;
    for(int j=i+1;j<m;j++)if(rk[j]>rk[i]){int t=0;for(int q=rk[j];q>0;q-=q&-q)t+=fw[q];ph[j]+=U[t]*ph[i];for(int q=rk[j]+1;q<=B;q+=q&-q)fw[q]++;}}
  printf("%.10g\n",ph[m-1]);free(W);free(srt);free(rk);}
}
