/* Referee B. Certifies X(s,J)>0 for every s>=s0 (up to and including s=infinity) and every J<=J0, not just on a grid.
Variable x=1/sqrt(s-4) in [0,x0]. X/x^6 is analytic in x there. On each panel all 25x25 entries are interpolated at NC Chebyshev points: X=C0+C1 t+...+rest, |t|<=1.
Smallest eigenvalue is concave in the matrix, so X >= min over t=+-1 of (C0+-C1) minus sum_{k>=2}|C_k|_F minus the interpolation error. The last is bounded on a Bernstein
ellipse using |d^J(theta)|<=exp(J|Im theta|). A panel passes for a given J if Cholesky succeeds on both C0+-C1 minus that loss; otherwise it is halved.
Rounding is not tracked by interval arithmetic, but a floor of 1e-13*(size of the integrand) is added to the loss.
usage: refB_cert T s0 J0 NQ [dump s | fixedJ bmax step | tail s/s0 bmin] < 77 coefficients. Driver: refB_run.py. Prints any panel that still fails at the smallest width. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#define NC 8
#define K 11
static int NQ,J0;static double T,s0,q1,*qu,*qw,*ph[7],Cabs;static double nodes[NC];
static int LA[25],HA[25],HB[25];
static void gauleg(int n,double*x,double*w){for(int i=0;i<n;i++){double z=cos(M_PI*(i+.75)/(n+.5)),p1,p2,pp;for(int it=0;it<100;it++){p1=1;p2=0;for(int j=0;j<n;j++){double p3=p2;p2=p1;p1=((2*j+1)*z*p2-j*p3)/(j+1);}pp=n*(z*p1-p2)/(z*z-1);double dz=p1/pp;z-=dz;if(fabs(dz)<1e-16)break;}x[i]=(1+z)/2;w[i]=1/((1-z*z)*pp*pp);}}
static double fac[40];
static double wstart(int j,int l,int k,double c,double s){double o=0;for(int r=0;r<=2*j;r++){int a=j+k-r,b=l-k+r,d=j-l-r;if(a<0||b<0||d<0)continue;o+=((b&1)?-1:1)*pow(c,2*j+k-l-2*r)*pow(s,l-k+2*r)/(fac[a]*fac[r]*fac[b]*fac[d]);}return o*sqrt(fac[j+l]*fac[j-l]*fac[j+k]*fac[j-k]);}
/* 25 independent d_{lk}: l>=|k|. others by d_{lk}=(-1)^{l-k}d_{kl}=d_{-k,-l} */
static int id[9][9],sg[9][9],ul[25],uk[25];
static void idx(void){int n=0;for(int l=0;l<=4;l++)for(int k=-l;k<=l;k++){ul[n]=l;uk[n]=k;n++;}
 for(int l=-4;l<=4;l++)for(int k=-4;k<=4;k++){int L=l,M=k,s=1;if(abs(L)<abs(M)){int t=L;L=M;M=t;if((l-k)&1)s=-s;}if(L<0){if((L-M)&1)s=-s;L=-L;M=-M;}
  for(int i=0;i<25;i++)if(ul[i]==L&&uk[i]==M){id[l+4][k+4]=i;sg[l+4][k+4]=s;}}}
static void d2(double chi,double D[5][5]){double c=cos(chi/2),s=sin(chi/2);for(int a=0;a<5;a++)for(int b=0;b<5;b++)D[a][b]=wstart(2,2-a,2-b,c,s);}
static const int NO[6]={1,4,2,4,4,2},OA[6][4]={{0},{1,0,-1,0},{1,-1},{2,0,-2,0},{2,1,-2,-1},{2,-2}},OB[6][4]={{0},{0,1,0,-1},{1,-1},{0,2,0,-2},{1,2,-1,-2},{2,-2}};
/* X for all J<=J0 at one x: out[J][25][25], without the factor x^6 */
static void Xall(double x,double*out,double*kmax){
 int n=NQ;double*A=calloc(25*n,8),*B=calloc(25*n,8),*G=calloc(325*n,8),*S=calloc(25*n,8),*z=malloc(n*8),*st=malloc(25*n*8);
 for(int i=0;i<n;i++){double q=q1*qu[i],sn=q*x,cs=sqrt(1-sn*sn);z[i]=1-2*sn*sn;for(int e=0;e<25;e++)st[e*n+i]=wstart(ul[e],ul[e],uk[e],cs,sn);
  double kd=1+(2-q*q/2)*x*x,ker=1/(kd*kd*kd),k3=s0*x*x/kd,chi=asin(2*q*x*x/sqrt(1+(4-q*q)*x*x)),Dp[5][5],Dm[5][5];d2(chi,Dp);d2(-chi,Dm);
  double w=qu[i]*qw[i]*ker;
  for(int h=0;h<6;h++){double c=w*ph[h][i]/NO[h],cs_=c,cu=c;if(h==2){cs_+=w*k3*ph[6][i]/2;cu-=w*k3*ph[6][i]/2;}
   for(int o=0;o<NO[h];o++){int a=OA[h][o],b=OB[h][o];S[((2-a)*5+(2-b))*n+i]+=cs_;double V[25],W[25];for(int e=0;e<25;e++){V[e]=Dp[2-HA[e]][2-a]*Dp[2-HB[e]][2+b];W[e]=Dm[2-HA[e]][2-a]*Dm[2-HB[e]][2+b];}
    int t=0;for(int e=0;e<25;e++)for(int f=e;f<25;f++,t++)G[t*n+i]+=cu*V[e]*W[f];}}}
 /* V_e(chi)V_f(-chi)d_{ef} is already symmetric: both V_e(chi)V_f(-chi) and d_{ef} pick up (-1)^{l_e-l_f} */
 for(int J=0;J<=J0;J++){
  for(int e=0;e<25;e++)if(ul[e]==J)memcpy(B+e*n,st+e*n,n*8);
  double*X=out+J*625;int t=0;
  for(int e=0;e<25;e++)for(int f=e;f<25;f++,t++){double o=0;int l=LA[e],k=LA[f];if(abs(l)<=J&&abs(k)<=J){double*d=B+id[l+4][k+4]*n,*g=G+t*n;for(int i=0;i<n;i++)o+=d[i]*g[i];o*=sg[l+4][k+4];if(e==f){double*q=S+e*n;double*dd=B+id[l+4][l+4]*n;double r=0;for(int i=0;i<n;i++)r+=dd[i]*q[i];o+=r;}}X[e*25+f]=X[f*25+e]=o;}
  for(int e=0;e<25;e++){int l=ul[e],k=uk[e];if(l>J)continue;double*a=A+e*n,*b=B+e*n;if(J==0){for(int i=0;i<n;i++){a[i]=b[i];b[i]=z[i];}continue;}
   double J1=J+1,r=sqrt((double)(J*J-l*l)*(J*J-k*k)),dn=J*sqrt((J1*J1-l*l)*(J1*J1-k*k)),c1=(2*J+1)*J*J1/dn,c0=(2*J+1)*(double)l*k/dn,c2=J1*r/dn;for(int i=0;i<n;i++){double t_=(c1*z[i]-c0)*b[i]-c2*a[i];a[i]=b[i];b[i]=t_;}}}
 free(A);free(B);free(G);free(S);free(z);free(st);}
static int chol(double*M,int n){for(int i=0;i<n;i++)for(int j=0;j<=i;j++){double s=M[i*n+j];for(int k=0;k<j;k++)s-=M[i*n+k]*M[j*n+k];if(i==j){if(s<=0)return 0;M[i*n+i]=sqrt(s);}else M[i*n+j]=s/M[j*n+j];}return 1;}
static double worst=1e9;static int wJ;static double wx;static long npan=0,nfail=0;static double *fl;
static double mineig(double*M,int n){/* bisection with Cholesky */double lo=-1,hi=0;double tr=0;for(int i=0;i<n;i++)tr+=M[i*n+i];hi=tr/n;double t[625];lo=0;for(int it=0;it<30;it++){double c=(lo+hi)/2;memcpy(t,M,n*n*8);for(int i=0;i<n;i++)t[i*n+i]-=c;if(chol(t,n))lo=c;else hi=c;}return lo;}
static void panel(double a,double b,char*todo,int depth){if(nfail>20)return; /* enough failures: stop */
 double*F=malloc((size_t)NC*(J0+1)*625*8);
 #pragma omp parallel for schedule(dynamic)
 for(int c=0;c<NC;c++)Xall((a+b)/2+(b-a)/2*nodes[c],F+(size_t)c*(J0+1)*625,0);
 char*left=calloc(J0+1,1);int any=0;npan++;double hx=(b-a)/2;
 for(int J=0;J<=J0;J++)if(todo[J]){
  int ix[25],m=0;for(int e=0;e<25;e++)if(abs(LA[e])<=J)ix[m++]=e;
  static double C[NC][625];double loss=0;
  for(int k=0;k<NC;k++){double fr=0;for(int e=0;e<m;e++)for(int f=0;f<m;f++){double o=0;for(int c=0;c<NC;c++)o+=F[((size_t)c*(J0+1)+J)*625+ix[e]*25+ix[f]]*cos(k*M_PI*(c+.5)/NC);o*=(k?2.:1.)/NC;C[k][e*m+f]=o;fr+=o*o;}if(k>1)loss+=sqrt(fr);}
  double rem=1e300;for(double rho=2;rho<3000;rho*=1.3){double ya=hx*(rho-1/rho)/2,xa=(a+b)/2+hx*(rho+1/rho)/2,m2=xa*xa+ya*ya;/* |x|^2 bound on the ellipse */
   double w=q1*q1*m2;if(w>=.9||q1*q1*m2/2>=.9)break;double it=2*q1*ya/sqrt(1-w),kd=1-(q1*q1/2+2)*m2,sc=2*q1*m2/sqrt(1-(q1*q1+4)*m2);if(!(kd>.05)||!(sc<.7))break;
   double ich=2*q1*2*sqrt(m2)*ya/sqrt(1-(q1*q1+4)*m2)*3;/* |Im arcsin| <= |Im|*max slope, generous factor 3 */
   double M=Cabs*pow(kd,-3)*(1+s0*m2/kd)*(1+exp(8*ich))*exp(J*it);double r=4*M*pow(rho,-NC+1)/(rho-1);if(r<rem)rem=r;}
  loss+=rem+1e-13*Cabs*.05;
  double t[625],mn=1e9;int ok=1;
  for(int s=-1;s<=1;s+=2){for(int e=0;e<m*m;e++)t[e]=C[0][e]+s*C[1][e];for(int e=0;e<m;e++)t[e*m+e]-=loss;double u[625];memcpy(u,t,sizeof u);if(!chol(u,m)){ok=0;break;}double le=mineig(t,m);if(le<mn)mn=le;}
  if(ok){double be=pow(1+(2*J+1)*q1*(a+b)/2,3);if(mn*be<fl[J])fl[J]=mn*be;if(mn*be<worst){worst=mn*be;wJ=J;wx=(a+b)/2;}}else{left[J]=1;any++;}}
 free(F);
 if(any){if(depth>=9||(getenv("SHALLOW")&&depth>=3)){for(int J=0;J<=J0;J++)if(left[J]){nfail++;if(nfail<12)printf("  NOT CERTIFIED J=%d x*q1 in [%.6f,%.6f], s/s0=%.4f\n",J,a*q1,b*q1,(1/(a*a+1e-30)+4)/s0);}}
  else{panel(a,(a+b)/2,left,depth+1);panel((a+b)/2,b,left,depth+1);}}
 free(left);}
int main(int c,char**v){T=atof(v[1]);s0=atof(v[2]);J0=atoi(v[3]);NQ=atoi(v[4]);q1=sqrt(T);fac[0]=1;for(int i=1;i<40;i++)fac[i]=fac[i-1]*i;idx();
 for(int e=0;e<25;e++){HA[e]=2-e/5;HB[e]=2-e%5;LA[e]=HA[e]-HB[e];}
 for(int k=0;k<NC;k++)nodes[k]=cos(M_PI*(k+.5)/NC);qu=malloc(NQ*8);qw=malloc(NQ*8);gauleg(NQ,qu,qw);double Y[77];for(int i=0;i<77;i++)if(scanf("%lf",Y+i)!=1)return 1;
 for(int h=0;h<7;h++){ph[h]=malloc(NQ*8);for(int i=0;i<NQ;i++){double u=qu[i],o=0;for(int k=0;k<K;k++)o+=Y[h*K+k]*cos(k*acos(2*u-1));ph[h][i]=(1-u)*(1-u)*o;Cabs+=fabs(ph[h][i])*u*qw[i];}}
 double x0=1/sqrt(s0-4);
 if(c>5&&!strcmp(v[5],"dump")){/* X at one s, for comparison with functional.py */double s=atof(v[6]);double*o=malloc((J0+1)*625*8);double x=1/sqrt(s-4);Xall(x,o,0);for(int J=0;J<=J0;J++)for(int e=0;e<625;e++)printf("%.17g\n",o[J*625+e]*pow(x,6)*pow(s0,3));return 0;}
 if(c>5&&!strcmp(v[5],"fixedJ")){/* J=J0 fixed, step in b q1 up to v[6]: how X approaches J=infinity */double bm=atof(v[6]),db=atof(v[7]);int N=(int)(bm/db);double mn=1e9,mb=0;int bad=0;
  #pragma omp parallel for schedule(dynamic)
  for(int i=1;i<=N;i++){double be=i*db,x=be/(2*J0+1)/q1;if(x>x0)continue;double*o=malloc((size_t)(J0+1)*625*8);Xall(x,o,0);double*M=o+(size_t)J0*625,t[625];memcpy(t,M,sizeof t);int ok=chol(t,25);double le=ok?mineig(M,25)*pow(1+be,3):-1;
   #pragma omp critical
   {if(!ok)bad++;if(le<mn){mn=le;mb=be;}}free(o);}
  printf("s0=%g J=%d, b q1<=%g step %g: %d failures, least eigenvalue x (1+b q1)^3 = %.3e at b q1=%.2f\n",s0,J0,bm,db,bad,mn,mb);return 0;}
 if(c>5&&!strcmp(v[5],"tail")){/* one s, every J up to J0 with b q1>v[7] */double s=atof(v[6])*s0,bl=atof(v[7]),x=1/sqrt(s-4);double*o=malloc((size_t)(J0+1)*625*8);Xall(x,o,0);double mn=1e9,mb=0;int bad=0;
  for(int J=4;J<=J0;J++){double be=(2*J+1)*q1*x,t[625];if(be<bl)continue;double*M=o+(size_t)J*625;memcpy(t,M,sizeof t);int ok=chol(t,25);double le=ok?mineig(M,25)*pow(1+be,3):-1;if(!ok)bad++;if(le<mn){mn=le;mb=be;}}
  printf("s0=%g s/s0=%.3g, %g<b q1<%.0f, every J: %d failures, least eigenvalue x (1+b q1)^3 = %.3e at b q1=%.1f\n",s0,s/s0,bl,(2*J0+1)*q1*x,bad,mn,mb);return 0;}
 char*todo=malloc(J0+1);memset(todo,1,J0+1);fl=malloc((J0+1)*8);for(int J=0;J<=J0;J++)fl[J]=1e9;int NP=(int)ceil((2*J0+1)*q1*x0/.6);
 for(int p=0;p<NP;p++)panel(x0*p/NP,x0*(p+1)/NP,todo,0);
 printf("s0=%g T=%g: J=0..%d, all s>=s0 (b q1 up to %.0f at s0): %s; %ld panels, %ld failures; certified floor of least eigenvalue x (1+b q1)^3 (s-4)^3: %.2e at J=%d, s/s0=%.3g\n",s0,T,J0,(2*J0+1)*q1*x0,nfail?"NOT certified":"CERTIFIED",npan,nfail,worst,wJ,(1/wx/wx+4)/s0);return 0;}
