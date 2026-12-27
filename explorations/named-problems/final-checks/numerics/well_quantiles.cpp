// Independent check of the binding-well claim. 2D, density rho, kernel K(n)=L_n(m^2/2rho)/2 (mass built in), static V=-v for |x|<R.
// G(x)=K(x,0)+(v/rho) sum_{y in well} K(x,y)G(y). Points of the future of 0 with t+|x|<T. Mean of G^2 over well elements in time bins,
// with an error from run-to-run scatter, and quantiles over sprinklings of the bin average. Same as well.cpp except for the last line. use: well m v R T rho runs seed [bins]
#include <bits/stdc++.h>
using namespace std;
int main(int c,char**a){double m=atof(a[1]),v=atof(a[2]),R=atof(a[3]),T=atof(a[4]),rho=atof(a[5]);int runs=atoi(a[6]);mt19937_64 g(atoi(a[7]));uniform_real_distribution<double>U(0,1);
 const int B=c>8?atoi(a[8]):12;vector<vector<double>>res(B);double X=m*m/(2*rho);
 for(int r=0;r<runs;r++){int n=poisson_distribution<int>(rho*T*T/2)(g);vector<pair<double,double>>p(n);for(auto&q:p)q={U(g)*T,U(g)*T};p.push_back({0,0});sort(p.begin(),p.end());n++; // (u,v) in [0,T]^2, area element du dv/2
  vector<int>o(n),rk(n);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int i,int j){return p[i].second<p[j].second;});for(int i=0;i<n;i++)rk[o[i]]=i;
  vector<int>w;for(int i=0;i<n;i++)if(fabs(p[i].first-p[i].second)<2*R)w.push_back(i);int W=w.size();
  // counts of points in the open interval between two well points, from cumulative counts C[i][b]: points with u-rank<i among those with v-rank<rk(w_b)
  // C computed on the fly: N(u<ui,v<vj)-N(u<uj,v<vj)-N(u<ui,v<=vj')+... , all four corners at well ranks
  vector<int>wr(W);for(int b=0;b<W;b++)wr[b]=rk[w[b]];vector<int>ord(W);iota(ord.begin(),ord.end(),0);sort(ord.begin(),ord.end(),[&](int i,int j){return wr[i]<wr[j];});
  vector<int>pos(W);for(int k=0;k<W;k++)pos[ord[k]]=k;vector<int>cls(n);for(int k=0,q=0;k<n;k++){while(q<W&&wr[ord[q]]<k)q++;cls[o[k]]=q;} // number of well points with smaller v-rank
  vector<vector<int>>C(W,vector<int>(W));vector<int>h(W+1,0);int i=0;for(int b=0;b<W;b++){for(;i<w[b];i++)h[cls[i]]++;int s=0;for(int k=0;k<W;k++){s+=h[k];C[b][ord[k]]=s;}} // u-rank<w[b], v-rank<wr[.]
  vector<double>G(W);double L0;int mx=0;static vector<double>L{1};if(L.size()==1)L.push_back(1-X);
  vector<double>s(B),k(B);
  for(int b=1;b<W;b++){double S=0;for(int y=0;y<b;y++)if(wr[y]<wr[b]){int cnt=C[b][b]-C[y][b]-C[b][y]+C[y][y];while((int)L.size()<=cnt){int j=L.size();L.push_back(((2*j-1-X)*L[j-1]-(j-1)*L[j-2])/j);}
     S+=.5*L[cnt]*(y==0?1:v/rho*G[y]);}G[b]=S;
     double t=(p[w[b]].first+p[w[b]].second)/2;int q=min(B-1,(int)(t/T*B));s[q]+=S*S;k[q]++;}
  for(int q=0;q<B;q++)if(k[q])res[q].push_back(s[q]/k[q]);}
 printf("m %g v %g R %g rho %g T %g runs %d\n",m,v,R,rho,T,runs);
 for(int q=0;q<B;q++){double s=0,s2=0;int k=res[q].size();for(double z:res[q]){s+=z;s2+=z*z;}s/=k;vector<double>z=res[q];sort(z.begin(),z.end());auto Q=[&](double f){return z[min(k-1,(int)(f*k))];};double top=0;for(int i=k-max(1,k/100);i<k;i++)top+=z[i];printf("t %6.1f  E G^2 %.4e +- %.1e  median %.4e  90%% %.4e  max %.3e  share of top 1%% %.2f\n",(q+.5)*T/B,s,sqrt((s2/k-s*s)/k),Q(.5),Q(.9),z[k-1],top/(s*k));}
}
