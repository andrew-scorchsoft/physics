// W(a,b,c;z) = sum over all link patterns A (bottom-middle), B (middle-top) of
//   z^(|A|+|B|) prod_{x,y} f(t_xy),  t_xy = middle elements between x and y.
// Usage: three beta/pi f0mode b c amax    -> prints a, Re W, Im W (long double, W/2^k scaling none)
// f0mode: 0 -> f(0)=1+z (free poset), 1 -> f(0)=z (Promel layers: bottom always below top), 2 -> f(0)=1; link=+10 -> link action only
#include <cstdio>
#include <cstdlib>
#include <complex>
#include <vector>
#include <cmath>
using namespace std; typedef long double R; typedef complex<R> C;
int b,c,amax,T; C z,f[64]; vector<C> W; vector<int> cnt; R absmax=0,absH=0; vector<R> Wabs;
R fac(int n){R r=1;for(int i=2;i<=n;i++)r*=i;return r;} R ch[40][40]; C zp[4000];
vector<int> ty,mu;
C hrec(size_t i,unsigned long key,C w){ // key packs per-top counts, 6 bits each
  if(i==ty.size()){for(int y=0;y<c;y++)w*=f[(key>>(6*y))&63];return w;}
  C s=0;unsigned long inc=0;for(int y=0;y<c;y++)if(ty[i]>>y&1)inc|=1ul<<(6*y);
  for(int k=0;k<=mu[i];k++)s+=hrec(i+1,key+k*inc,w*ch[mu[i]][k]*zp[k]);
  return s;}
void rec(int t,int left,R mult,int e){
  if(t==T-1||left==0){ size_t n0=ty.size(); if(left){ty.push_back(t);mu.push_back(left);mult/=fac(left);e+=left*__builtin_popcount(t);}
    C H=hrec(0,0,1); C p=zp[e]*mult; absH=max(absH,abs(H));
    for(int a=0;a<=amax;a++){W[a]+=p;Wabs[a]+=abs(p);p*=H;}
    ty.resize(n0);mu.resize(n0);return;}
  rec(t+1,left,mult,e);
  for(int k=1;k<=left;k++){ty.push_back(t);mu.push_back(k);rec(t+1,left-k,mult/fac(k),e+k*__builtin_popcount(t));ty.pop_back();mu.pop_back();}
}
int main(int n,char**v){ R be=strtold(v[1],0);int m=atoi(v[2]);b=atoi(v[3]);c=atoi(v[4]);amax=atoi(v[5]);
  const R pi=acosl(-1.L);z=polar((R)1,-2*be*pi);T=1<<c;for(int i=0;i<4000;i++)zp[i]=polar((R)1,-2*be*pi*i);
  for(int i=0;i<40;i++){ch[i][0]=1;for(int j=1;j<=i;j++)ch[i][j]=ch[i-1][j-1]+(j<i?ch[i-1][j]:0);}
  for(int t=0;t<64;t++)f[t]=1; int q=m%10; f[0]=q==0?(R)1+z:q==1?z:C(1);
  if(m<10){f[1]=polar((R)1,2*be*pi*9);f[2]=polar((R)1,-2*be*pi*16);f[3]=polar((R)1,2*be*pi*8);}
  W.assign(amax+1,0);Wabs.assign(amax+1,0); rec(0,b,fac(b),0);
  printf("# maxH %.12Lg\n",absH);
  for(int a=0;a<=amax;a++)printf("%d %.18Lg %.18Lg %.6Lg\n",a,W[a].real(),W[a].imag(),Wabs[a]);
}
