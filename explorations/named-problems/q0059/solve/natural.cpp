// All naturally labelled posets on n elements (each new element is maximal, past = a down-set).
// Histogram of K = N0-9N1+16N2-8N3 by height; prints log2|sum z^K| for heights 1..4+ and all.
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
#include <complex>
#include <cmath>
using namespace std; int n; const int OFF=2000; vector<vector<double>> hist(20,vector<double>(2*OFF)); unsigned past[16]; int lev[16]; const int cw[4]={1,-9,16,-8};
void go(int m,int K,int H){ if(m==n){hist[H][K+OFF]++;return;}
  // enumerate down-sets D of first m elements
  for(unsigned D=0;D<(1u<<m);D++){ bool ok=true;int L=0,k=K;
    for(int i=0;i<m;i++)if(D>>i&1){ if(past[i]&~D){ok=false;break;} if(lev[i]+1>L)L=lev[i]+1;}
    if(!ok)continue;
    unsigned fut=0; for(int i=0;i<m;i++)if(D>>i&1){ int t=0;for(int j=i+1;j<m;j++)if((D>>j&1)&&(past[j]>>i&1))t++; if(t<4)k+=cw[t]; }
    past[m]=D;lev[m]=L; go(m+1,k,max(H,L+1)); }
}
int main(int c,char**v){ n=atoi(v[1]); go(0,0,0); double tot=0; vector<double> cnt(20);
  for(int h=1;h<=n;h++)for(double x:hist[h])cnt[h]+=x; for(double x:cnt)tot+=x;
  printf("n=%d naturally labelled posets %.0f; log2 count height2 %.1f height3 %.1f all %.1f\n",n,tot,log2(cnt[2]),log2(cnt[3]),log2(tot));
  for(double be:{0.34,0.36,0.40,0.44,0.48,0.50,0.54,0.58,0.62,0.66}){ printf("  beta/pi %.2f  log2|Z| h=2: ",be); complex<double> all=0;
    for(int h=1;h<=n;h++){complex<double>s=0;for(int k=0;k<2*OFF;k++)if(hist[h][k])s+=hist[h][k]*polar(1.,-2*M_PI*be*(k-OFF));all+=s;if(h==2||h==3||h==4)printf("%6.2f %s",log2(abs(s)),h==2?" h=3: ":h==3?" h=4: ":"");}
    printf("  all: %6.2f\n",log2(abs(all)));}
}
