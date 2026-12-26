// Exact tensor calculus mod p. A field is a Laurent series in y=r-r_h (L terms), a Taylor jet in c=cos(theta) (K terms),
// and is multilinear in three bookkeeping parameters s,t,e (masks 1,2,4) that square to zero.
// Masks containing s (t) carry an extra factor y^es (y^et).
#include <cstdint>
#include <cstring>
#include <vector>
#include <cstdlib>
#include <cstdio>
typedef uint64_t u64; typedef int64_t i64;
static u64 P; static int L,K; static i64 ES,ET;
static const int ML=16,MK=5;
static u64 pw(u64 a,u64 e){u64 r=1;a%=P;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
static u64 inv(u64 a){return pw(a,P-2);}
struct S{int v; bool z; u64 a[8][ML][MK]; S():v(0),z(true){memset(a,0,sizeof a);} };
static void norm(S&x){ if(x.z)return; while(true){bool lead=false;for(int m=0;m<8&&!lead;m++)for(int k=0;k<K;k++)if(x.a[m][0][k]){lead=true;break;}
  if(lead)return; bool any=false; for(int m=0;m<8;m++)for(int i=0;i<L;i++)for(int k=0;k<K;k++)any|=x.a[m][i][k]!=0; (void)any; return;} }
static S add(const S&x,const S&y,u64 cy=1){ if(y.z||cy==0)return x; S r; r.z=false;
  if(x.z){r.v=y.v;for(int m=0;m<8;m++)for(int i=0;i<L;i++)for(int k=0;k<K;k++)r.a[m][i][k]=y.a[m][i][k]*cy%P;return r;}
  r.v=x.v<y.v?x.v:y.v; int dx=x.v-r.v,dy=y.v-r.v;
  for(int m=0;m<8;m++){for(int i=0;i+dx<L;i++)for(int k=0;k<K;k++)r.a[m][i+dx][k]=x.a[m][i][k];
    for(int i=0;i+dy<L;i++)for(int k=0;k<K;k++)r.a[m][i+dy][k]=(r.a[m][i+dy][k]+y.a[m][i][k]*cy)%P;} return r;}
static S mul(const S&x,const S&y){ S r; if(x.z||y.z)return r; r.z=false;r.v=x.v+y.v;
  for(int m=0;m<8;m++)for(int n=0;n<8;n++){ if(m&n)continue; int q=m|n;
    for(int i=0;i<L;i++)for(int k=0;k<K;k++){u64 c=x.a[m][i][k]; if(!c)continue;
      for(int j=0;i+j<L;j++)for(int l=0;k+l<K;l++) r.a[q][i+j][k+l]=(r.a[q][i+j][k+l]+c*y.a[n][j][l])%P;}} return r;}
static S sc(const S&x,i64 c){S r;u64 u=((c%(i64)P)+P)%P;return add(r,x,u);}
static S con(u64 c){S r;if(c==0)return r;r.z=false;r.a[0][0][0]=c;return r;}
static S dy(const S&x){S r;if(x.z)return r;r.z=false;r.v=x.v-1;for(int m=0;m<8;m++){i64 e=((m&1)?ES:0)+((m&2)?ET:0)+x.v;
  for(int i=0;i<L;i++){u64 f=(((e+i)%(i64)P)+P)%P;for(int k=0;k<K;k++)r.a[m][i][k]=x.a[m][i][k]*f%P;}}return r;}
static S dc(const S&x){S r;if(x.z)return r;r.z=false;r.v=x.v;for(int m=0;m<8;m++)for(int i=0;i<L;i++)for(int k=0;k+1<K;k++)r.a[m][i][k]=x.a[m][i][k+1]*(k+1)%P;return r;}
static S nil(const S&x){S r=x;memset(r.a[0],0,sizeof r.a[0]);return r;}
static S body(const S&x){S r=x;for(int m=1;m<8;m++)memset(r.a[m],0,sizeof r.a[m]);return r;}
static S powq(const S&x,int half){ // half=-2: 1/x ; half=1: sqrt(x) with body leading coefficient a known square root 'sq'
  // Newton-free: solve on series. Strip leading y power.
  S b=body(x); int sh=0; while(sh<L&&b.a[0][sh][0]==0)sh++; if(sh==L){fprintf(stderr,"non-invertible\n");exit(3);}
  if(sh){S x2=x; x2.v+=sh; for(int m=0;m<8;m++)for(int i=0;i<L;i++)for(int k=0;k<K;k++){ if(i<sh&&x.a[m][i][k]){fprintf(stderr,"bad lead\n");exit(3);} x2.a[m][i][k]=i+sh<L?x.a[m][i+sh][k]:0;} 
    fprintf(stderr,"precision loss\n");exit(3);} 
  // body = b0*(1+u), u nilpotent-ish of total degree>=1 in (y,dc,masks)
  u64 b0=b.a[0][0][0]; u64 lead; if(half==-2)lead=inv(b0); else { if(b0!=1){fprintf(stderr,"sqrt lead\n");exit(3);} lead=1; }
  S u=sc(x,(i64)inv(b0)); int v=u.v; u.v=0; u=add(u,con(1),P-1); u.v=0; u.z=false;
  S r=con(1),t=con(1); u64 half_=half==-2?P-1:inv(2); u64 coef=1; int N=L+K+4; for(int n=1;n<=N;n++){ t=mul(t,u); coef=coef*((half_+P-(u64)(n-1))%P)%P*inv(n)%P; r=add(r,t,coef);} 
  r=sc(r,(i64)lead); if(half==-2)r.v=-v; else { if(v&1){fprintf(stderr,"odd sqrt\n");exit(3);} r.v=v/2;} return r;}
static S D(const S&x,int a){ if(a==1)return dy(x); if(a==2)return dc(x); return S();}
static int eps4(int a,int b,int c,int d){int p[4]={a,b,c,d},s=1;for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){if(p[i]==p[j])return 0;if(p[i]>p[j])s=-s;}return s;}
typedef S T2[4][4]; 
struct T4{S x[4][4][4][4];};
static u64 NN=2;
// (x)^n for x with leading body coefficient 1 at y=0, any n in F_p; valuation of x must be 0
static S pown(const S&x,u64 n){ if(x.v!=0||x.a[0][0][0]!=1)return S(); /* rotated background: tower not evaluated */ S u=add(x,con(1),P-1),r=con(1),t=con(1);u64 c=1; for(int k=1;k<=L+K+4;k++){t=mul(t,u);c=c*((n+P-(u64)(k-1))%P)%P*inv(k)%P;r=add(r,t,c);} return r;}
extern "C" {
void set_n(u64 n){NN=n;}
// g: 16 blocks, A: 4 blocks each [8][L][K]; gv,Av valuations (999 = zero). mode bit0: full operator list, else only S0 and field equations.
// out: nops blocks [8][L] (jet order 0) ; outv
int run(u64 p,int L_,int K_,i64 es,i64 et,u64 im,const u64*g_,const int*gv,const u64*A_,const int*Av,int mode,u64*out,int*outv){
  P=p;L=L_;K=K_;ES=es;ET=et; int bs=8*L*K;
  static T2 g,gi; static S A[4]; auto load=[&](S&s,const u64*q,int v){s=S();if(v==999)return;s.z=false;s.v=v;for(int m=0;m<8;m++)for(int i=0;i<L;i++)for(int k=0;k<K;k++)s.a[m][i][k]=q[(m*L+i)*K+k];};
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)load(g[a][b],g_+(a*4+b)*bs,gv[a*4+b]); for(int a=0;a<4;a++)load(A[a],A_+a*bs,Av[a]);
  // inverse: g = D(1+N), D background diagonal, N nilpotent (order<=3)
  static T2 Di,N,pwr; for(int a=0;a<4;a++){Di[a][a]=powq(body(g[a][a]),-2);} 
  for(int a=0;a<4;a++)for(int b=0;b<4;b++){N[a][b]=S(); if(!g[a][b].z)N[a][b]=mul(Di[a][a],nil(g[a][b])); }
  static T2 M,M2; for(int a=0;a<4;a++)for(int b=0;b<4;b++){M[a][b]=a==b?con(1):S();pwr[a][b]=M[a][b];}
  for(int n=1;n<=3;n++){ for(int a=0;a<4;a++)for(int b=0;b<4;b++){S t;for(int c=0;c<4;c++)t=add(t,mul(pwr[a][c],N[c][b]));M2[a][b]=sc(t,-1);} 
    for(int a=0;a<4;a++)for(int b=0;b<4;b++){pwr[a][b]=M2[a][b];M[a][b]=add(M[a][b],M2[a][b]);}}
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)gi[a][b]=mul(M[a][b],Di[b][b]);
  // determinant by Leibniz
  S det; int q[4]; for(q[0]=0;q[0]<4;q[0]++)for(q[1]=0;q[1]<4;q[1]++)for(q[2]=0;q[2]<4;q[2]++)for(q[3]=0;q[3]<4;q[3]++){int e=eps4(q[0],q[1],q[2],q[3]);if(!e)continue;
    if(g[0][q[0]].z||g[1][q[1]].z||g[2][q[2]].z||g[3][q[3]].z)continue; det=add(det,sc(mul(mul(g[0][q[0]],g[1][q[1]]),mul(g[2][q[2]],g[3][q[3]])),-e));}
  S sg=powq(det,1); S sgi=powq(sg,-2);
  static S dg[4][4][4],G1[4][4][4],G[4][4][4]; u64 h=inv(2);
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)dg[a][b][c]=D(g[a][b],c);
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++){S t=add(dg[a][b][c],dg[a][c][b]);t=add(t,dg[b][c][a],P-1);G1[a][b][c]=sc(t,(i64)h);} 
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<=b;c++){S t;for(int d=0;d<4;d++)t=add(t,mul(gi[a][d],G1[d][b][c]));G[a][b][c]=t;G[a][c][b]=t;}
  static T4 R,Rm,W,Wd; // R^a_{bcd}
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<c;d++){S t=add(D(G[a][d][b],c),D(G[a][c][b],d),P-1);
    for(int e=0;e<4;e++){t=add(t,mul(G[a][c][e],G[e][d][b]));t=add(t,mul(G[a][d][e],G[e][c][b]),P-1);} R.x[a][b][c][d]=t;R.x[a][b][d][c]=sc(t,-1);} 
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)R.x[a][b][c][c]=S();
  static T2 Ric,RicM; for(int b=0;b<4;b++)for(int d=0;d<4;d++){S t;for(int a=0;a<4;a++)t=add(t,R.x[a][b][a][d]);Ric[b][d]=t;}
  S Rs; for(int a=0;a<4;a++)for(int b=0;b<4;b++){S t;for(int d=0;d<4;d++)t=add(t,mul(gi[a][d],Ric[d][b]));RicM[a][b]=t;} for(int a=0;a<4;a++)Rs=add(Rs,RicM[a][a]);
  static T2 F,FM,FU; // F_ab, F^a_b, F^ab
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)F[a][b]=add(D(A[b],a),D(A[a],b),P-1);
  auto raise=[&](T2&X,T2&XM,T2&XU){for(int a=0;a<4;a++)for(int b=0;b<4;b++){S t;for(int d=0;d<4;d++)t=add(t,mul(gi[a][d],X[d][b]));XM[a][b]=t;}
    for(int a=0;a<4;a++)for(int b=0;b<4;b++){S t;for(int d=0;d<4;d++)t=add(t,mul(XM[a][d],gi[d][b]));XU[a][b]=t;}};
  raise(F,FM,FU);
  auto dot=[&](T2&X,T2&YU){S t;for(int a=0;a<4;a++)for(int b=0;b<4;b++)t=add(t,mul(X[a][b],YU[a][b]));return t;};
  S F2=dot(F,FU); int no=0; auto emit=[&](const S&x){ outv[no]=x.z?999:x.v; for(int m=0;m<8;m++)for(int i=0;i<L;i++)out[(no*8+m)*L+i]=x.a[m][i][0]; no++; };
  static T2 FF; for(int a=0;a<4;a++)for(int b=0;b<4;b++){S t;for(int d=0;d<4;d++)t=add(t,mul(F[a][d],FM[d][b]));FF[a][b]=sc(t,-1);} // F_ad F_b^d
  emit(mul(sg,add(Rs,F2,P-1))); // 0: S0
  for(int a=0;a<4;a++)for(int b=a;b<4;b++){S t=add(Ric[a][b],FF[a][b],P-2);t=add(t,mul(g[a][b],F2),h);emit(t);} // 1..10
  for(int a=0;a<4;a++){S t;for(int b=0;b<4;b++)t=add(t,D(mul(sg,FU[a][b]),b));emit(t);} // 11..14
  if(!(mode&1))return no;
  // R^{ab}_{cd}
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t;if(c!=d)for(int e=0;e<4;e++)t=add(t,mul(gi[b][e],R.x[a][e][c][d]));Rm.x[a][b][c][d]=t;}
  auto dl=[&](int a,int b){return a==b;}; u64 s6=inv(6);
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t=Rm.x[a][b][c][d];
    if(dl(a,c))t=add(t,RicM[b][d],P-h); if(dl(a,d))t=add(t,RicM[b][c],h); if(dl(b,c))t=add(t,RicM[a][d],h); if(dl(b,d))t=add(t,RicM[a][c],P-h);
    int q=(dl(a,c)&&dl(b,d))-(dl(a,d)&&dl(b,c)); if(q)t=add(t,Rs,q>0?s6:P-s6); W.x[a][b][c][d]=t;}
  // *W^{ab}_{cd} = 1/2 eps^{abef}W_{efcd}: use dual on lower pair: 1/2 W^{ab}_{ef} g^{em}g^{fn} eps_{mncd}
  // eps_{ab}^{cd}: lower eps sqrt(g)[mncd]
  static T4 Eps; // eps^{ef}_{cd} = eps^{efmn}g_mc g_nd , eps^{efmn} = -[efmn]/sqrt(-g)
  for(int e=0;e<4;e++)for(int f=0;f<4;f++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t;if(e!=f&&c!=d)for(int m=0;m<4;m++)for(int n=0;n<4;n++){int s=eps4(e,f,m,n);if(!s||g[m][c].z||g[n][d].z)continue;t=add(t,mul(g[m][c],g[n][d]),s>0?P-1:1);} Eps.x[e][f][c][d]=t.z?t:mul(t,sgi);}
  static T4 Wp,Wm; static T2 Fd,Fp,Fm,FpM,FpU,FmM,FmU; u64 ih=im*h%P;
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t;if(a!=b&&c!=d)for(int e=0;e<4;e++)for(int f=0;f<e;f++)t=add(t,mul(W.x[a][b][e][f],Eps.x[e][f][c][d]));
    S w=sc(W.x[a][b][c][d],(i64)h); Wp.x[a][b][c][d]=add(w,t,P-ih);Wm.x[a][b][c][d]=add(w,t,ih);} 
  for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t;if(c!=d)for(int e=0;e<4;e++)for(int f=0;f<e;f++)t=add(t,mul(FU[e][f],/*lower eps_{efcd}*/con(eps4(e,f,c,d)==0?0:(eps4(e,f,c,d)>0?1:P-1))));
    t=mul(t,sg); S w=sc(F[c][d],(i64)h);Fp[c][d]=add(w,t,P-ih);Fm[c][d]=add(w,t,ih);} 
  raise(Fp,FpM,FpU);raise(Fm,FmM,FmU); S Sp=dot(Fp,FpU),Sm=dot(Fm,FmU);
  auto lin=[&](T4&w,T2&f,T2&o){for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t;if(c!=d)for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b)t=add(t,mul(f[a][b],w.x[a][b][c][d]));o[c][d]=t;}};
  static T4 WW; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++){S t;if(a!=b&&c!=d)for(int e=0;e<4;e++)for(int f=0;f<e;f++)t=add(t,mul(Wp.x[a][b][e][f],Wp.x[e][f][c][d]),2);WW.x[a][b][c][d]=t;}
  S tr2,tr3,tr2m; for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)if(a!=b&&c!=d)tr2m=add(tr2m,mul(Wm.x[a][b][c][d],Wm.x[c][d][a][b])); for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(a!=b)tr2=add(tr2,WW.x[a][b][a][b]);
  for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int c=0;c<4;c++)for(int d=0;d<4;d++)if(a!=b&&c!=d)tr3=add(tr3,mul(WW.x[a][b][c][d],Wp.x[c][d][a][b]));
  static T2 wf,wwf; lin(Wp,Fp,wf); S A1=dot(wf,FpU); lin(Wp,wf,wwf); S B3=dot(wwf,FpU);
  S gSS,gSSb; {S d1=dy(Sp),d2=dc(Sp),e1=dy(Sm),e2=dc(Sm); S u1=add(mul(gi[1][1],d1),mul(gi[1][2],d2)),u2=add(mul(gi[2][1],d1),mul(gi[2][2],d2)); gSS=add(mul(u1,d1),mul(u2,d2)); gSSb=add(mul(u1,e1),mul(u2,e2));}
  // B11 = Fm^{ab} F+^c_d (D_a F+)^d_e (D_b F+)^e_c
  static S DF[4][4][4]; for(int a=0;a<4;a++)for(int d=0;d<4;d++)for(int e=0;e<4;e++){S t=D(FpM[d][e],a);for(int m=0;m<4;m++){t=add(t,mul(G[d][a][m],FpM[m][e]));t=add(t,mul(G[m][a][e],FpM[d][m]),P-1);}DF[a][d][e]=t;}
  S B11; for(int a=0;a<4;a++)for(int b=0;b<4;b++){if(a==b)continue; S t;for(int c=0;c<4;c++)for(int e=0;e<4;e++){S u;for(int d=0;d<4;d++)u=add(u,mul(FpM[c][d],DF[a][d][e]));t=add(t,mul(u,DF[b][e][c]));}B11=add(B11,mul(FmU[a][b],t));}
  S Sp2=mul(Sp,Sp);
  emit(mul(sg,A1)); emit(mul(sg,Sp2)); emit(mul(sg,mul(Sp,Sm))); // 15,16,17
  emit(mul(sg,tr3)); emit(mul(sg,mul(tr2,Sp))); emit(mul(sg,B3)); emit(mul(sg,mul(tr2,Sm))); // 18..21 (tr2,tr3: self-dual Weyl traces; tr2m: anti-self-dual)
  emit(mul(sg,mul(A1,Sp))); emit(mul(sg,mul(A1,Sm))); emit(mul(sg,mul(Sp2,Sp))); emit(mul(sg,mul(Sp2,Sm))); // 22..25
  emit(mul(sg,gSS)); emit(mul(sg,gSSb)); emit(mul(sg,B11)); // 26..28
  // checks: R^2, Ric^2, Riem^2, R F^2, Ric.FF, Riem FF, (F2)^2, F^4   (29..36)
  S rr,ri,rf,wff; for(int a=0;a<4;a++)for(int b=0;b<4;b++){rr=add(rr,mul(RicM[a][b],RicM[b][a])); for(int c=0;c<4;c++)for(int d=0;d<4;d++)if(a!=b&&c!=d)ri=add(ri,mul(Rm.x[a][b][c][d],Rm.x[c][d][a][b]));}
  static T2 FFM; S f4; for(int a=0;a<4;a++)for(int b=0;b<4;b++){S t;for(int d=0;d<4;d++)t=add(t,mul(gi[a][d],FF[d][b]));FFM[a][b]=t;}
  for(int a=0;a<4;a++)for(int b=0;b<4;b++){rf=add(rf,mul(RicM[a][b],FFM[b][a]));f4=add(f4,mul(FFM[a][b],FFM[b][a]));}
  static T2 rmf; lin(Rm,F,rmf); wff=dot(rmf,FU);
  emit(mul(sg,mul(Rs,Rs)));emit(mul(sg,rr));emit(mul(sg,ri));emit(mul(sg,mul(Rs,F2)));emit(mul(sg,rf));emit(mul(sg,wff));emit(mul(sg,mul(F2,F2)));emit(mul(sg,f4));
  // eight-derivative samples (37..45)
  S pd=add(tr2,tr2m,P-1); emit(mul(sg,mul(pd,pd))); emit(mul(sg,mul(tr2,tr2m)));
  emit(mul(sg,mul(Sp2,tr2))); emit(mul(sg,mul(Sp,B3))); emit(mul(sg,mul(A1,A1))); emit(mul(sg,mul(Sp2,mul(Sp,Sm)))); emit(mul(sg,mul(Sp,B11))); emit(mul(sg,mul(Sp2,tr2m))); emit(mul(sg,mul(tr3,Sp)));
  S pf=add(Sp,Sm,P-1); emit(mul(sg,mul(pf,pf))); // 46: (F.*F)^2 up to sign
  // 47: tower term for f(S)=(-S)^n:  f'/2 trW+^2 + f'' F+W+W+F+ - 2 f Sbar, n = NN any element of F_p
  {S m=sc(Sp,-1); u64 n=NN%P; S p2=pown(m,(n+P-2)%P),p1=mul(p2,m),p0=mul(p1,m); S t=mul(mul(p1,tr2),con((P-n*h%P)%P)); t=add(t,mul(p2,B3),n*((n+P-1)%P)%P); t=add(t,mul(p0,Sm),P-2); emit(mul(sg,t));}
  return no; }
}
