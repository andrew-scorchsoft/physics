#define main main0
#include "att.cpp"
#undef main
int main(){Eos E;E.p={0,.84533,.93265};E.k={3,7.34077,3};D e0=2.87775,e1=e0+3*.84533;E.e={e0,e1+2.18597,e1+2.18597+7.34077*(.93265-.84533)};
 Out o=star(E,1,1e-3);D ec=E.eps(1,2);printf("C %.6f dt %.5f uns %d th %.5f\n",o.C,o.dt,o.uns,1/ec);
 Eos L;L.p={0};L.k={3};L.e={1-3/ec};o=star(L,1/ec,1e-3);printf("lin C %.6f dt %.5f\n",o.C,o.dt);
 // very soft centres / extreme layers
 R.seed(99);for(D s:{1.,1./3,.1}){D ths,Cs=Cstar(s,ths);D m=0;int n=0;for(int i=0;i<3000;i++){D pc=1;Eos F;int La=2+int(U(0,4));vector<D>c={0};for(int j=1;j<La;j++)c.push_back(1-pow(10,U(-4,0)));sort(c.begin(),c.end());D e=pow(10,U(-1.5,1))/s;for(int j=0;j<La;j++){if(j)e+=U(0,1)<.5?0:pow(10,U(-3,1))/s;F.p.push_back(c[j]);F.e.push_back(e);D k=1/s*(U(0,1)<.6?1:1+pow(10,U(-1,4)));F.k.push_back(k);e+=k*((j<La-1?c[j+1]:1.)-c[j]);}
  Out o=star(F,1,1e-2);if(o.C>0&&!o.uns&&o.dt<=0){n++;m=max(m,o.C);}}printf("s %.3f soft-core: nonunstable %d max C %.6f C* %.6f\n",s,n,m,Cs);}}
