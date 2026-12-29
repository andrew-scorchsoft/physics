// Waves with a varying mass on one random web in 2D. Four rules, same webs.
//  C  chain sum with the labels (Johnston's propagator, mass inserted step by step)
//  R  rebuild: ranks in the two light-cone directions, labels interpolated, one solve
//  X  exact rule: points split in two, half set the reference, half do an unbiased estimate
//  U  as X, but the reference is one number (the median label of the first half)
//  M  as R, with the rebuilt background made monotone in one light-cone direction (Theorem 5)
// usage: ./sim bg tau rho reps seed rules p1 p2 p3 p4 [order]
//  bg: uni a | step a b x0 vel | flip a b frac (jump at a fixed time) | cosx m2 eps q | bcos m2 eps q vel (the same, seen from a moving interval) | costx m2 eps q | slope m2 eps q (tanh)
//      iid m2 D (label m2+D or m2-D at random, point by point: the limit of a very rough background)
//  order=1: R reads left and right off the order matrix, never off the coordinates
#include <bits/stdc++.h>
using namespace std; typedef double D; typedef vector<D> VD; typedef vector<int> VI;
string bg; D P1,P2,P3,P4,tau_,rho_; mt19937_64 rng;
D U01(){return uniform_real_distribution<D>(0,1)(rng);}
D mu(D u,D v){ D t=(u+v)/sqrt(2.),x=(v-u)/sqrt(2.);
 if(bg=="uni")return P1; if(bg=="iid")return P1+(U01()<.5?-P2:P2); if(bg=="step")return x-P3-P4*(t-tau_/2)<0?P1:P2;
 if(bg=="flip")return t<P3*tau_?P1:P2; if(bg=="cosx")return P1*(1+P2*cos(P3*x+0.7));
 if(bg=="costx")return P1*(1+P2*cos(P3*x+0.7)*cos(0.6*P3*t+0.3));
 if(bg=="bcos"){D g=1/sqrt(1-P4*P4);return P1*(1+P2*cos(P3*g*(x-P4*(t-tau_/2))+0.7));}
 if(bg=="slope")return P1*(1+P2*tanh(P3*x)); abort();}
D truth(int N){ D L=tau_/sqrt(2.),h=L/N; VD f(N+1,1.),g(N+1); for(int i=0;i<N;i++){g[0]=1; for(int j=0;j<N;j++){
  D m=mu((i+.5)*h,(j+.5)*h); D k=m*h*h/8; g[j+1]=((g[j]+f[j+1])*(1-k)-f[j]*(1+k))/(1+k);} swap(f,g);} return f[N]/2;}
D laguerre(int n,D x){D a=1,b=1-x; if(!n)return 1; for(int k=1;k<n;k++){D c=((2*k+1-x)*b-k*a)/(k+1);a=b;b=c;} return b;}
// Gauss nodes for a Gamma(n+1) variable, by moments around its mean: Golub-Welsch on the generalised Laguerre recurrence
void gaussGamma(int n,int q,VD&s,VD&w){ static map<pair<int,int>,pair<VD,VD>> memo; auto key=make_pair(n,q); auto it=memo.find(key);
 if(it!=memo.end()){s=it->second.first;w=it->second.second;return;}
 VD d(q),e(q); for(int i=0;i<q;i++){d[i]=2*i+n+1; e[i]=i+1<q?sqrt((D)(i+1)*(i+1+n)):0;} vector<VD> z(1,VD(q,0)); z[0][0]=1;
 for(int l=0;l<q;l++){int it2=0,m; do{ for(m=l;m<q-1;m++){D dd=fabs(d[m])+fabs(d[m+1]); if(fabs(e[m])<=1e-16*dd)break;} if(m!=l){ if(it2++>200)abort();
  D g=(d[l+1]-d[l])/(2*e[l]),r=hypot(g,1.); g=d[m]-d[l]+e[l]/(g+(g>=0?fabs(r):-fabs(r))); D S=1,c=1,p=0;int i; for(i=m-1;i>=l;i--){D f=S*e[i],b=c*e[i]; e[i+1]=r=hypot(f,g); if(r==0){d[i+1]-=p;e[m]=0;break;} S=f/r;c=g/r;g=d[i+1]-p;r=(d[i]-g)*S+2*c*b;d[i+1]=g+(p=S*r);g=c*r-b; f=z[0][i+1];z[0][i+1]=S*z[0][i]+c*f;z[0][i]=c*z[0][i]-S*f;} if(r==0&&i>=l)continue; d[l]-=p;e[l]=g;e[m]=0;} }while(m!=l);}
 s=d;w.assign(q,0);for(int i=0;i<q;i++)w[i]=z[0][i]*z[0][i]; memo[key]={s,w};}
// Shuffle average on an n x n rank grid. lab(i,j) is the reference label there. Returns 1/2 sum_k (-1/2rho)^k (n-k)!/n! sum over increasing k-chains
template<class F> D shuffle_avg(int n,D rho,F lab){ if(n==0)return .5; D c=1/(2*rho);
 if(n<=16){ int K=n+1; vector<D> f((n+1)*K,0.),g((n+1)*K,0.); for(int j=0;j<=n;j++)f[j*K]=1; for(int i=0;i<n;i++){ fill(g.begin(),g.end(),0.); g[0]=1; for(int j=0;j<n;j++){D m=lab(i,j); for(int k=0;k<K;k++) g[(j+1)*K+k]=g[j*K+k]+f[(j+1)*K+k]-f[j*K+k]+(k?m*f[j*K+k-1]:0);} swap(f,g);} D r=0,w=1; for(int k=0;k<K;k++){r+=w*f[n*K+k]; w*=-c/max(1,n-k);} return r/2;}
 int q=n<60?14:9; VD s,w; gaussGamma(n,q,s,w); vector<D> f((n+1)*q,1.),g((n+1)*q,1.); VD a(q); for(int l=0;l<q;l++)a[l]=c/s[l];
 for(int i=0;i<n;i++){ for(int l=0;l<q;l++)g[l]=1; for(int j=0;j<n;j++){ D m=lab(i,j); D*gn=&g[(j+1)*q],*go=&g[j*q],*fn=&f[(j+1)*q],*fo=&f[j*q]; for(int l=0;l<q;l++) gn[l]=go[l]+fn[l]-fo[l]-m*a[l]*fo[l]; } swap(f,g);} D r=0; for(int l=0;l<q;l++)r+=w[l]*f[n*q+l]; return r/2;}
struct Web{int n; VD u,v,m; VI ru,rv;};
void ranks(const VD&a,VI&r){int n=a.size();VI o(n);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int i,int j){return a[i]<a[j];});r.assign(n,0);for(int i=0;i<n;i++)r[o[i]]=i;}
// left-right order from the causal order only: transitive orientation of the "unrelated" graph
void order_only(Web&w){ int n=w.n; vector<vector<char>> rel(n,vector<char>(n,0)); for(int i=0;i<n;i++)for(int j=0;j<n;j++)rel[i][j]=(w.u[i]<w.u[j]&&w.v[i]<w.v[j]);
 VI perm(n); iota(perm.begin(),perm.end(),0); shuffle(perm.begin(),perm.end(),rng);
 vector<vector<char>> E(n,vector<char>(n,0)),O(n,vector<char>(n,0)); for(int i=0;i<n;i++)for(int j=0;j<n;j++)E[i][j]=(i!=j&&!rel[i][j]&&!rel[j][i]);
 for(int a0:perm)for(int b0:perm)if(E[a0][b0]){ vector<pair<int,int>> st{{a0,b0}},cls; O[a0][b0]=1; while(!st.empty()){auto [a,b]=st.back();st.pop_back();cls.push_back({a,b});
   for(int c=0;c<n;c++){ if(E[a][c]&&!E[b][c]&&c!=b&&!O[a][c]){ O[a][c]=1; st.push_back({a,c});} if(E[c][b]&&!E[a][c]&&c!=a&&!O[c][b]){O[c][b]=1;st.push_back({c,b});} } }
   for(auto&p:cls)E[p.first][p.second]=E[p.second][p.first]=0; }
 w.ru.assign(n,0);w.rv.assign(n,0); for(int i=0;i<n;i++)for(int j=0;j<n;j++){ if(rel[j][i]){w.ru[i]++;w.rv[i]++;} else if(O[j][i])w.ru[i]++; else if(O[i][j])w.rv[i]++; } }
D chain(const Web&w,const VD&lab,D rho){ int n=w.n; VI o(n); for(int i=0;i<n;i++)o[w.ru[i]]=i; VD F(n+2,0.); D tot=0; for(int k=0;k<n;k++){int i=o[k]; D s=0; for(int j=w.rv[i];j>0;j-=j&-j)s+=F[j]; D X=.5+s; D c=-lab[i]/rho*.5*X; tot+=c; for(int j=w.rv[i]+1;j<=n;j+=j&-j)F[j]+=c; } return .5+tot;}
// nearest point in rank space, for a g x g array of query positions
vector<float> nearest(const Web&w,int g,D off,D scale){ int n=w.n; vector<float> out((size_t)g*g); int B=max(1,(int)sqrt(n/2.)); D bs=(D)n/B; vector<VI> bin(B*B); for(int i=0;i<n;i++)bin[min(B-1,(int)(w.ru[i]/bs))*B+min(B-1,(int)(w.rv[i]/bs))].push_back(i);
 for(int i=0;i<g;i++)for(int j=0;j<g;j++){ D a=i*scale+off,b=j*scale+off; int bi=min(B-1,max(0,(int)(a/bs))),bj=min(B-1,max(0,(int)(b/bs))); D best=1e300;int bk=-1; for(int r=0;r<B;r++){ if(bk>=0&&(r-1)*bs>sqrt(best))break; for(int p=max(0,bi-r);p<=min(B-1,bi+r);p++)for(int q=max(0,bj-r);q<=min(B-1,bj+r);q++){ if(max(abs(p-bi),abs(q-bj))!=r)continue; for(int k:bin[p*B+q]){D d=(w.ru[k]-a)*(w.ru[k]-a)+(w.rv[k]-b)*(w.rv[k]-b); if(d<best){best=d;bk=k;}}}} out[(size_t)i*g+j]=w.m[bk]; } return out;}
D rebuild(const Web&w,D rho){ int n=w.n; if(!n)return .5; auto f=nearest(w,n,0,1); return shuffle_avg(n,rho,[&](int i,int j){return (D)f[(size_t)i*n+j];}); }
// M: as R, but every row of the rebuilt background is made monotone (max over later columns), in whichever of the four directions changes it least
D rebuild_mono(const Web&w,D rho){ int n=w.n; if(!n)return .5; auto f=nearest(w,n,0,1); int bd=0; D bc=1e300; auto at=[&](int d,int i,int j)->float&{int a=i,b=j; if(d&1)swap(a,b); if(d&2){a=n-1-a;b=n-1-b;} return f[(size_t)a*n+b];};
 for(int d=0;d<4;d++){D c=0; for(int i=0;i<n;i++){float m=-1e30; for(int j=n-1;j>=0;j--){float x=at(d,i,j); if(x>m)m=x; c+=m-x;}} if(c<bc){bc=c;bd=d;}}
 for(int i=0;i<n;i++){float m=-1e30; for(int j=n-1;j>=0;j--){float&x=at(bd,i,j); if(x>m)m=x; x=m;}} return shuffle_avg(n,rho,[&](int i,int j){return (D)f[(size_t)i*n+j];}); }
int last_ins;
D exact_rule(const Web&w,D rho,bool uniform_ref){ Web A,B; for(int i=0;i<w.n;i++){Web&t=(rng()&1)?A:B; t.u.push_back(w.u[i]);t.v.push_back(w.v[i]);t.m.push_back(w.m[i]);} A.n=A.u.size();B.n=B.u.size(); ranks(A.u,A.ru);ranks(A.v,A.rv);ranks(B.u,B.ru);ranks(B.v,B.rv); D rb=rho/2; if(!A.n)return chain(B,B.m,rb);
 int g=A.n+1; vector<float> ref; if(uniform_ref){VD s=A.m;sort(s.begin(),s.end());ref.assign((size_t)g*g,s[A.n/2]);} else ref=nearest(A,g,-.5,1);
 VD su=A.u,sv=A.v; sort(su.begin(),su.end());sort(sv.begin(),sv.end()); int n=B.n; VI cu(n),cv(n); for(int i=0;i<n;i++){cu[i]=lower_bound(su.begin(),su.end(),B.u[i])-su.begin();cv[i]=lower_bound(sv.begin(),sv.end(),B.v[i])-sv.begin();}
 VI ou(n),ov(n); for(int i=0;i<n;i++){ou[B.ru[i]]=i;ov[B.rv[i]]=i;}
 // prefix sums, to spot a constant reference
 vector<float> mn,mx; 
 auto Q=[&](D u0,D v0,D u1,D v1){ VI a,b; for(int k=0;k<n;k++){int i=ou[k]; if(B.u[i]>u0&&B.u[i]<u1&&B.v[i]>v0&&B.v[i]<v1)a.push_back(cu[i]); i=ov[k]; if(B.u[i]>u0&&B.u[i]<u1&&B.v[i]>v0&&B.v[i]<v1)b.push_back(cv[i]);} int m=a.size(); if(!m)return .5;
   D c0=ref[(size_t)a[0]*g+b[0]]; bool cst=true; VI aa=a,bb=b; aa.erase(unique(aa.begin(),aa.end()),aa.end()); bb.erase(unique(bb.begin(),bb.end()),bb.end()); for(int i:aa){for(int j:bb)if(ref[(size_t)i*g+j]!=c0){cst=false;break;} if(!cst)break;} if(cst)return .5*laguerre(m,c0/(2*rb));
   return shuffle_avg(m,rb,[&](int i,int j){return (D)ref[(size_t)a[i]*g+b[j]];}); };
 D L=tau_/sqrt(2.); vector<int> I; VD del; for(int k=0;k<n;k++){int i=ou[k]; D d=B.m[i]-ref[(size_t)cu[i]*g+cv[i]]; if(fabs(d)>1e-6){I.push_back(i);del.push_back(d);}} int K=I.size(); last_ins=K; VD X(K); 
 for(int j=0;j<K;j++){ int q=I[j]; D s=Q(0,0,B.u[q],B.v[q]); for(int k=0;k<j;k++){int p=I[k]; if(B.v[p]<B.v[q]) s-=del[k]/rb*X[k]*Q(B.u[p],B.v[p],B.u[q],B.v[q]);} X[j]=s; }
 D s=Q(0,0,L,L); for(int k=0;k<K;k++)s-=del[k]/rb*X[k]*Q(B.u[I[k]],B.v[I[k]],L,L); return s;}
int main(int c,char**a){ bg=a[1];tau_=atof(a[2]);rho_=atof(a[3]);int reps=atoi(a[4]);rng.seed(atoi(a[5]));string rules=a[6]; P1=c>7?atof(a[7]):0;P2=c>8?atof(a[8]):0;P3=c>9?atof(a[9]):0;P4=c>10?atof(a[10]):0; bool ord=c>11&&atoi(a[11]);
 D L=tau_/sqrt(2.); string b0=bg; if(bg=="iid")bg="uni"; D G=truth(3000); bg=b0; int NR=rules.size(); vector<VD> r(NR); D ins=0;
 for(int t=0;t<reps;t++){ Web w; w.n=poisson_distribution<int>(rho_*L*L)(rng); for(int i=0;i<w.n;i++){w.u.push_back(U01()*L);w.v.push_back(U01()*L);w.m.push_back(mu(w.u[i],w.v[i]));} ranks(w.u,w.ru);ranks(w.v,w.rv); Web wo=w; if(ord)order_only(wo);
  for(int k=0;k<NR;k++){ D K=0; if(rules[k]=='C')K=chain(w,w.m,rho_); if(rules[k]=='R')K=rebuild(wo,rho_); if(rules[k]=='M')K=rebuild_mono(wo,rho_); if(rules[k]=='X'){K=exact_rule(w,rho_,false);ins+=last_ins;} if(rules[k]=='U')K=exact_rule(w,rho_,true); r[k].push_back(K);} }
 for(int k=0;k<NR;k++){ D s=0,s2=0,e2=0,e4=0; VD ab,ae; for(D x:r[k]){s+=x;s2+=x*x;D e=(x-G)*(x-G);e2+=e;e4+=e*e;ab.push_back(fabs(x));ae.push_back(fabs(x-G));} int n=r[k].size(); s/=n;s2/=n;e2/=n;e4/=n; nth_element(ae.begin(),ae.begin()+n/2,ae.end());
  printf("%s a=%g b=%g c=%g d=%g rho=%g tau=%g %c%s n=%d G=%.5f mean=%.5f +- %.5f rmsK=%.4g rms_err=%.4g +- %.2g med_err=%.4g",bg.c_str(),P1,P2,P3,P4,rho_,tau_,rules[k],ord&&rules[k]=='R'?"(order)":"",n,G,s,sqrt(max(0.,(s2-s*s))/n),sqrt(s2),sqrt(e2),sqrt(max(0.,e4-e2*e2)/n)/(2*sqrt(e2)),ae[n/2]); if(rules[k]=='X')printf(" inserted=%.1f",ins/reps); puts("");} fflush(stdout);}
