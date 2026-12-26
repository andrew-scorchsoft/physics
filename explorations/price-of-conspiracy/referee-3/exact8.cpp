// Exact classical value of Q(8): is there a strategy with >= TARGET good pairs?
// Fix each row's alpha; row u then gives, for each column w, a line {beta: beta.u = R(u,w)+alpha_u.w} in F_8^2.
// A column's score is the greatest number of its lines through one point beta.
// PGammaL(2,8) is transitive on chains ({r8,r9} unordered, r7, r6), checked in orbits.py, so rows sorted by score can
// be put in one fixed order (first five in any order). Prefix of the j best rows must score >= ceil(TARGET*j/9).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <vector>
typedef unsigned char u8; int K,Q,POLY;
int mul(int a,int b){int r=0;while(b){if(b&1)r^=a;a<<=1;if(a&Q)a^=POLY;b>>=1;}return r;}
int M[16][16],sq[16]; int U[17][2]; int N;
typedef u8 V __attribute__((vector_size(64)));
V L[9][8]; // L[row][c]: indicator of beta.u=c
int T; int need[10]; int rhs[9][9];
long cnt[10]; int best=0;
static inline int mx(const V&v){u8 m=0; const u8*p=(const u8*)&v; for(int i=0;i<64;i++) m=p[i]>m?p[i]:m; return m;}
int al[9];
void rec(int j,const V*c){
  if(j==9){int s=0;for(int w=0;w<9;w++)s+=mx(c[w]); if(s>best){best=s;printf("found %d\n",s);fflush(stdout);} return;}
  int lim=j<2?1:64; // gauge: alpha of rows 0,1 is zero
  for(int a=0;a<lim;a++){
    V n[9]; int s=0; al[j]=a;
    for(int w=0;w<9;w++){ int r=rhs[j][w]^M[a&7][U[w][0]]^M[a>>3][U[w][1]]; n[w]=c[w]+L[j][r]; s+=mx(n[w]); }
    if(s>=need[j+1]){cnt[j+1]++; rec(j+1,n);} }
}
int main(int c,char**v){ T=atoi(v[1]); Q=8;POLY=11;N=9;
 for(int a=0;a<8;a++)for(int b=0;b<8;b++)M[a][b]=mul(a,b); for(int a=0;a<8;a++)sq[M[a][a]]=a;
 for(int i=0;i<8;i++){U[i][0]=1;U[i][1]=i;} U[8][0]=0;U[8][1]=1;
 // row order: checked separately (orbits.py) that ({r7,r8},r6,r5) is a single orbit
 for(int i=0;i<9;i++)for(int j=0;j<9;j++) rhs[i][j]=sq[M[M[U[i][0]][U[i][1]]][M[U[j][0]][U[j][1]]]];
 for(int i=0;i<9;i++)for(int r=0;r<8;r++){u8*p=(u8*)&L[i][r];for(int b=0;b<64;b++)p[b]=(M[b&7][U[i][0]]^M[b>>3][U[i][1]])==r;}
 for(int j=0;j<=9;j++) need[j]=j<5?0:j==8?T-T/8:(T*j+8)/9; // j==8: the two worst rows are unordered
 if(c>2) need[5]=need[6]=0; // second run: prune only on the best 7 rows, which needs only 2-transitivity
 V z[9]; memset(z,0,sizeof z); rec(0,z);
 printf("target %d: best reached %d; nodes",T,best); for(int j=1;j<=9;j++)printf(" %ld",cnt[j]); puts("");
}
