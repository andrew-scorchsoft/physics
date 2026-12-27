// for each B0 find all +/non+ transitions in phi0, bisect, print throat info: how close P gets to zero
#include "shootd_lib.c"
int main(int c,char**v){double D=atof(v[1]),x=atof(v[2]);m2=D*(D-3);q2=x*x*D*D;TOL=1e-11;double u0=atof(v[3]),u1=atof(v[4]);int M=atoi(v[5]);double pmax=atof(v[6]);int NP=400;
 for(int i=0;i<=M;i++){double u=u0+(u1-u0)*i/M,b=u/x;int prev=-2;double pp=0;for(int j=1;j<=NP;j++){double p=pmax*j/NP;Res r=run(p,b,100,0,0);int s=(r.sc==1);
   if(prev!=-2&&s!=prev){double l=pp,h=p;int sl=prev;for(int t=0;t<55;t++){double m=(l+h)/2;Res r2=run(m,b,100,0,0);if((r2.sc==1)==sl)l=m;else h=m;}
     Res a=run(l,b,100,0,0),d=run(h,b,100,0,0);printf("u=%.5f phi0=%.10f  L:sc%+d geo%+d s=%.3f R=%.5f Pmin=%.4g ph=%.2g\n",u,l,a.sc,a.geo,a.s,a.R,a.Rmin,a.p);}
   prev=s;pp=p;} fflush(stdout);}}
