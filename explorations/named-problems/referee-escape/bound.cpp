// Referee: 2D, density rho, massive count kernel k(n)=(1/2)L_n(m^2/(2 rho)) built in directly (its average is J0(m tau)/2),
// plus a static WELL V=-v in |x|<R, V=0 outside. The averaged field has a stable bound state (0<w0^2<m^2).
// Prediction: E G^2 still grows, rate lambda = int V^2 psi^4 dx/(2 w0^2 rho), because int g^2 dt diverges.
// Prints t-bins: E G^2 at |x|<R (source at x=0), plain and for v=0; plus the bound-state-only average.
#include <bits/stdc++.h>
using namespace std;
int main(int c,char**a){double m=atof(a[1]),v=atof(a[2]),R=atof(a[3]),T=atof(a[4]),rho=atof(a[5]);int runs=atoi(a[6]);mt19937_64 g(atoi(a[7]));
 uniform_real_distribution<double>U(0,1);
 // bound state: k tan(kR)=kap, k^2=w2-m^2+v, kap^2=m^2-w2
 double lo=max(0.,m*m-v),hi=m*m;for(int i=0;i<200;i++){double w=(lo+hi)/2,k=sqrt(max(0.,w-m*m+v)),kp=sqrt(m*m-w);double f=k*R>=M_PI/2?1:k*tan(k*R)-kp;if(f>0)hi=w;else lo=w;}
 double w2=lo,k=sqrt(w2-m*m+v),kp=sqrt(m*m-w2);bool st=w2>1e-9;double A2=1/(R+sin(2*k*R)/(2*k)+pow(cos(k*R),2)/kp),I=0;
 for(int i=0;i<4000;i++){double x=-R+2*R*(i+.5)/4000;I+=pow(cos(k*x),4)*2*R/4000;}I*=A2*A2;double lam=v*v*I/(2*w2*rho);
 printf("m=%g v=%g R=%g rho=%g: w0^2=%.4f stable=%d predicted rate of E G^2 = %.4f\n",m,v,R,rho,w2,st,lam);
 double W=0;for(int i=0;i<4000;i++){double x=-R+2*R*(i+.5)/4000;W+=pow(cos(k*x),2)/4000;}
 int nb=10;vector<double>s(nb),n(nb),mean(nb),q2(nb);
 vector<double>Lg; 
 for(int r=0;r<runs;r++){ // diamond of past of the well at T: |x|<R+ (T - |t-T/2|...) keep |x|<R+min(t,T-t)
  double Wd=R+T/2;int N=poisson_distribution<int>(rho*2*Wd*T)(g);vector<pair<double,double>>p;vector<char>in; // (u,v)
  vector<array<double,2>>z;z.push_back({0,0});for(int i=0;i<N;i++){double t=U(g)*T,x=(2*U(g)-1)*Wd;if(fabs(x)<R+min(t,T-t))z.push_back({t,x});}
  sort(z.begin()+1,z.end());int n0=z.size();vector<int>w;for(int i=0;i<n0;i++)if(fabs(z[i][1])<R)w.push_back(i);
  // ranks in u=t-x, v=t+x
  vector<double>u(n0),vv(n0);for(int i=0;i<n0;i++){u[i]=z[i][0]-z[i][1];vv[i]=z[i][0]+z[i][1];}
  vector<int>ou(n0),rv(n0),o(n0);iota(ou.begin(),ou.end(),0);o=ou;sort(ou.begin(),ou.end(),[&](int i,int j){return u[i]<u[j];});sort(o.begin(),o.end(),[&](int i,int j){return vv[i]<vv[j];});for(int i=0;i<n0;i++)rv[o[i]]=i;
  int nw=w.size();vector<int>id(n0,-1);for(int i=0;i<nw;i++)id[w[i]]=i;
  // count(y,x)=#{u_y<u<u_x, v_y<v<v_x}: for each y sweep in u with a Fenwick tree
  vector<vector<int>>cnt(nw,vector<int>());for(auto&q:cnt)q.assign(nw,-1);vector<int>pu(n0);for(int i=0;i<n0;i++)pu[ou[i]]=i;vector<int>B(n0+1);int mxn=0;
  for(int a1=0;a1<nw;a1++){int y=w[a1];fill(B.begin(),B.end(),0);for(int j=pu[y]+1;j<n0;j++){int e=ou[j];if(rv[e]<rv[y])continue;if(id[e]>=0){int s=0;for(int q=rv[e];q>0;q-=q&-q)s+=B[q];cnt[id[e]][a1]=s;mxn=max(mxn,s);}for(int q=rv[e]+1;q<=n0;q+=q&-q)B[q]++;}}
  double X=m*m/(2*rho);while((int)Lg.size()<mxn+2){int j=Lg.size();Lg.push_back(j==0?1:j==1?1-X:((2*j-1-X)*Lg[j-1]-(j-1)*Lg[j-2])/j);}
  vector<double>G(nw);for(int i=1;i<nw;i++){double S=.5*Lg[cnt[i][0]<0?0:cnt[i][0]]*(cnt[i][0]>=0);double S0=S;for(int j=1;j<i;j++)if(cnt[i][j]>=0)S+=v/rho*.5*Lg[cnt[i][j]]*G[j];G[i]=S;int b=min(nb-1,(int)(z[w[i]][0]/T*nb));s[b]+=S*S;mean[b]+=S;n[b]++;q2[b]+=S0*S0;}
 }
 printf("   t   | E G^2      | v=0 value  | bound state average alone, mean square\n");for(int b=0;b<nb;b++)printf("%6.1f | %.3e | %.3e | %.3e\n",(b+.5)*T/nb,s[b]/n[b],q2[b]/n[b],A2*A2*W/(2*w2));
}
