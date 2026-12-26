/* Cold-read referee's own local search for Lemma 4 / Cor 5 and the half-overlap game.
   usage: ./search N restarts seed   (N<=5 stores all bases; N=6 also fits, ~1.3 GB)
   A Lagrangian L is stored by its 2^N symplectic vectors (x|z) in span order, generators in fixed reduced form.
   Signs are relative to fixed Hermitian Paulis i^{x.z} X^x Z^z, so products carry a phase we track exactly. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
int N,d; typedef uint16_t u16;
static inline int sp(int a,int b){return __builtin_parity(((a>>N)&(b&(d-1)))^((b>>N)&(a&(d-1))));}
/* H(v)=i^{x.z}X^xZ^z. H(a)H(b)=sgn*H(a^b) when they commute */
static inline int phase(int a,int b){int ax=a>>N,az=a&(d-1),bx=b>>N,bz=b&(d-1);
 int c=a^b; int e=__builtin_popcount(ax&az)+__builtin_popcount(bx&bz)-__builtin_popcount((c>>N)&(c&(d-1)))+2*__builtin_popcount(az&bx);
 e&=3; if(e&1){fprintf(stderr,"phase\n");exit(1);} return e==2;}
long nL=0,cap=0; u16*V;  uint8_t*Sg; /* V[l*d+i]: vector for index i ; Sg: sign relative to product of generators */
int gen[8];
static void rec(int k,int maxpiv){ /* reduced echelon generators with decreasing pivots */
 if(k==N){ if(nL==cap){printf("cap\n");exit(1);} u16*v=V+nL*d; uint8_t*s=Sg+nL*d; v[0]=0;s[0]=0;
  for(int i=0;i<N;i++)for(int j=0;j<(1<<i);j++){v[j|(1<<i)]=v[j]^gen[i]; s[j|(1<<i)]=s[j]^phase(v[j],gen[i]);} nL++;return;}
 for(int p=maxpiv-1;p>=N-k-1;p--){ int bad=0; for(int i=0;i<k;i++) bad|=(gen[i]>>p)&1; if(bad) continue;
   /* solve parity(J(gen_i) & g)=0 with bit p of g set and higher bits clear */
   int eq[8],rh[8],pv[8],r=0; for(int i=0;i<k;i++){ int J=((gen[i]>>N)|((gen[i]&(d-1))<<N)); int e=J&((1<<p)-1),b=(J>>p)&1;
     for(int q=0;q<r;q++) if((e>>pv[q])&1){e^=eq[q];b^=rh[q];}
     if(!e){ if(b) {bad=1;break;} continue; } int t=31-__builtin_clz(e); for(int q=0;q<r;q++) if((eq[q]>>t)&1){eq[q]^=e;rh[q]^=b;} eq[r]=e;rh[r]=b;pv[r++]=t; }
   if(bad) continue; int pm=0; for(int q=0;q<r;q++) pm|=1<<pv[q]; int fr=((1<<p)-1)&~pm; int x=0;
   do{ int g=x; for(int q=0;q<r;q++) if(rh[q]^__builtin_parity(eq[q]&x)) g|=1<<pv[q]; gen[k]=g|(1<<p); rec(k+1,p); x=(x-fr)&fr; }while(x); } }
static uint64_t rs; static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int c,char**a){N=atoi(a[1]);int R=atoi(a[2]);rs=88172645463325252ULL^(atoi(a[3])*0x9E3779B97F4A7C15ULL);d=1<<N;
 cap=1;for(int i=1;i<=N;i++)cap*=(1<<i)+1; V=malloc(cap*d*2);Sg=malloc(cap*d); rec(0,2*N); printf("listed %ld bases\n",nL); fflush(stdout); if(nL!=cap){printf("count %ld vs %ld\n",nL,cap);return 1;}
 double per=(double)nL/(d+1); int*S=malloc(sizeof(int)<<(2*N)); u16*st=malloc(nL*2); double best=0; u16*bs=malloc(nL*2);
 for(int r=0;r<R;r++){ memset(S,0,sizeof(int)<<(2*N)); int mode=r%3; int*T=malloc(sizeof(int)<<(2*N));for(int i=0;i<(1<<2*N);i++)T[i]=(int)(rnd()%2001)-1000;
  double pdf=mode==2?0.05:1; for(int i=0;i<(1<<2*N);i++) if((rnd()%1000)>pdf*1000) T[i]=0;
  #define FFT int f[256];
  double prev=-1;
  for(int sweep=0;sweep<80;sweep++){ long off=rnd()%nL;
   for(long q=0;q<nL;q++){ long l=sweep?((q*1000003L+off)%nL):q; u16*v=V+l*d;uint8_t*s=Sg+l*d; int f[256]; int o=st[l];
    if(sweep) for(int i=1;i<d;i++) S[v[i]]-= (s[i]^__builtin_parity(i&o))?-1:1;
    f[0]=0; int*src=(sweep==0&&mode)?T:S; for(int i=1;i<d;i++) f[i]=s[i]?-src[v[i]]:src[v[i]];
    for(int h=1;h<d;h*=2)for(int i=0;i<d;i+=2*h)for(int j=i;j<i+h;j++){int x=f[j],y=f[j+h];f[j]=x+y;f[j+h]=x-y;}
    int b=rnd()%d; if(!(sweep==0&&mode==0&&q<nL/20)) for(int i=0;i<d;i++) if(f[i]>f[b]) b=i;
    st[l]=b; for(int i=1;i<d;i++) S[v[i]]+= (s[i]^__builtin_parity(i&b))?-1:1; }
   double e=0; for(int i=1;i<(1<<2*N);i++) e+=(double)S[i]*S[i]; e/=per*per*((1<<2*N)-1); if(N==6){printf("  sweep %d: %.4f\n",sweep,e);fflush(stdout);} if(e<prev+(N==6?1e-4:1e-9)){prev=fmax(e,prev);break;} prev=e; }
  free(T); if(prev>best){best=prev;memcpy(bs,st,nL*2);} if(R<=6)printf("  restart %d: %.4f\n",r,prev),fflush(stdout); }
 double D=d; printf("N=%d bases=%ld  best average psi^2 found %.4f  mu=%.5f  mu/(sqrt15 d^-1.5)=%.3f  eps_N(closed)=%.4f\n",N,nL,best,best*(D-1)/(D*(D+1)),best*(D-1)/(D*(D+1))/(sqrt(15)*pow(D,-1.5)),fmin(1,sqrt(15/D)*(D+1)/(D-1)));
 /* half-overlap game at n=N even: sample or enumerate pairs, synchronous rule bs, then (small N) alternate best responses */
 if(N%2==0){ int m=N/2; 
  /* exact synchronous value for N<=4, sampled for N=6 */
  double w=0,t=0; uint8_t*in=calloc(1<<2*N,1); signed char*sg=calloc(1<<2*N,1);
  if(N<=4){ u16*A=malloc(nL*2),*B=malloc(nL*2); memcpy(A,bs,nL*2);memcpy(B,bs,nL*2); double bestv=0;
   for(int tr=0;tr<(N==2?200:12);tr++){ if(tr){for(long l=0;l<nL;l++){A[l]=(tr%2||rnd()%4==0)?rnd()%d:bs[l];}} double pv=0;
    for(int it=0;it<60;it++){ /* best response of B to A, then swap */ double tot=0,win=0;
     for(long y=0;y<nL;y++){ u16*vy=V+y*d;uint8_t*sy=Sg+y*d; for(int i=0;i<d;i++){in[vy[i]]=i+1;} int sc[256]={0}; 
      for(long x=0;x<nL;x++){ u16*vx=V+x*d;uint8_t*sx=Sg+x*d; int k=0,idx[256],sn[256]; for(int i=0;i<d;i++) if(in[vx[i]]){idx[k]=in[vx[i]]-1; sn[k]=sx[i]^__builtin_parity(i&A[x]); k++;}
       if(k!=(1<<m)) continue; tot++; for(int o=0;o<d;o++){int ok=1; for(int j=0;j<k&&ok;j++) if((sy[idx[j]]^__builtin_parity(idx[j]&o))!=sn[j]) ok=0; sc[o]+=ok;} }
      int b=B[y]; for(int o=0;o<d;o++) if(sc[o]>sc[b]) b=o; 
      B[y]=b; win+=sc[b]; for(int i=0;i<d;i++)in[vy[i]]=0; }
     u16*tmp=A;A=B;B=tmp; win/=tot; if(win<=pv+1e-12){break;} pv=win; }
    if(pv>bestv)bestv=pv; }
   printf("half-overlap game n=%d: best classical value found %.4f\n",N,bestv);
  } else { long T=0,W=0; time_t t0=time(0); while(time(0)-t0<40&&T<20000){ long x=rnd()%nL,y=rnd()%nL; u16*vx=V+x*d,*vy=V+y*d; 
     /* force dim m overlap: rebuild y above a random m-dim subspace M of x by isotropic completion */
     int g[8],k=0; int sub[256],ns=1;sub[0]=0; while(k<m){int v=vx[rnd()%d];int in2=0;for(int i=0;i<ns;i++)in2|=sub[i]==v; if(in2)continue; for(int i=0;i<ns;i++)sub[ns+i]=sub[i]^v; ns*=2;g[k++]=v;}
     while(k<N){int v=rnd()&((1<<2*N)-1);int ok=1;for(int i=0;i<k&&ok;i++)ok=!sp(g[i],v); for(int i=0;i<ns&&ok;i++)ok=sub[i]!=v; if(!ok)continue; for(int i=0;i<ns;i++)sub[ns+i]=sub[i]^v; ns*=2;g[k++]=v;}
     for(int i=0;i<d;i++)in[vx[i]]=1; int cnt=0;for(int i=0;i<d;i++)cnt+=in[sub[i]]; for(int i=0;i<d;i++)in[vx[i]]=0; if(cnt!=1<<m)continue;
     /* locate y in table: linear scan is slow, so compare smallest-N signature via hash built once */
     static long*ht=0; static uint64_t hm=(1<<24)-1; 
     #define KEY(vv,h) {h=0;uint64_t z=0;for(int i=0;i<d;i++){uint64_t q=(uint64_t)(vv)[i]*0x9E3779B97F4A7C15ULL;q^=q>>29;q*=0xBF58476D1CE4E5B9ULL;q^=q>>32;z+=q;}h=z;}
     if(!ht){ht=malloc(sizeof(long)<<24);memset(ht,-1,sizeof(long)<<24);for(long l=0;l<nL;l++){uint64_t h;KEY(V+l*d,h);h&=hm;while(ht[h]>=0)h=(h+1)&hm;ht[h]=l;}t0=time(0);}
     uint64_t h;KEY(sub,h);h&=hm;long f=-1;while(ht[h]>=0){u16*q=V+ht[h]*d;int e=0;for(int i=0;i<d;i++)in[sub[i]]=1;for(int i=0;i<d;i++)e+=in[q[i]];for(int i=0;i<d;i++)in[sub[i]]=0;if(e==d){f=ht[h];break;}h=(h+1)&hm;}
     if(f<0){printf("lookup\n");return 1;} y=f;vy=V+y*d; for(int i=0;i<d;i++)sg[vx[i]]=1+(Sg[x*d+i]^__builtin_parity(i&bs[x])); int ok=1; for(int i=0;i<d;i++) if(sg[vy[i]]&&sg[vy[i]]-1!=(Sg[y*d+i]^__builtin_parity(i&bs[y])))ok=0; for(int i=0;i<d;i++)sg[vx[i]]=0; T++;W+=ok; }
   printf("half-overlap game n=%d: synchronous rule found above wins %ld/%ld = %.4f of sampled pairs\n",N,W,T,(double)W/T); }
 }
 return 0;}
