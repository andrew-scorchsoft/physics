/* maximise sum_{P!=I} (sum_{L containing P} s_L(P))^2 over sign rules.  mode 0: exhaustive (N=2); mode 1: local search */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int Q,B,D,*P,*S; /* P[b][j], S[b][a][j] */
long best=0; int v[4096];
#define PP(b,j) P[(b)*(D-1)+(j)]
#define SS(b,a,j) S[((b)*D+(a))*(D-1)+(j)]
long hist=0;
static void rec(int b){
  if(b==B){long e=0;for(int p=1;p<Q;p++)e+=v[p]*v[p]; if(e>best){best=e;hist=0;} if(e==best)hist++; return;}
  for(int a=0;a<D;a++){for(int j=0;j<D-1;j++)v[PP(b,j)]+=SS(b,a,j); rec(b+1); for(int j=0;j<D-1;j++)v[PP(b,j)]-=SS(b,a,j);}
}
int main(int c,char**g){ FILE*f=fopen(g[1],"r"); int mode=atoi(g[2]); fscanf(f,"%d %d %d",&Q,&B,&D);
 P=malloc(sizeof(int)*B*D); S=malloc(sizeof(int)*(size_t)B*D*D);
 for(int b=0;b<B;b++){for(int j=0;j<D-1;j++)fscanf(f,"%d",&PP(b,j)); for(int a=0;a<D;a++)for(int j=0;j<D-1;j++)fscanf(f,"%d",&SS(b,a,j));}
 int k=B*(D-1)/(Q-1); 
 if(mode==0){ /* fix basis 0 outcome using Pauli symmetry */ for(int j=0;j<D-1;j++)v[PP(0,j)]+=SS(0,0,j); rec(1);
   printf("EXACT max sum %ld  eps=%.6f  mu=%.6f maximisers(fixed first)=%ld\n",best,(double)best/((Q-1.0)*k*k),(double)best/((Q-1.0)*k*k)*(D-1.0)/(D*(D+1.0)),hist); return 0;}
 int T=atoi(g[3]); srand(7); int*a=malloc(sizeof(int)*B); int cnt=0;
 for(int t=0;t<T;t++){ memset(v,0,sizeof v);
  for(int b=0;b<B;b++){a[b]=rand()%D; for(int j=0;j<D-1;j++)v[PP(b,j)]+=SS(b,a[b],j);}
  int ch=1; while(ch){ch=0; int o=rand()%B; for(int i=0;i<B;i++){int b=(i*(B>7?7:1)+o)%B; int ob=a[b];
     for(int j=0;j<D-1;j++)v[PP(b,j)]-=SS(b,ob,j);
     int bw=-1<<30,ba=0,ow=0; for(int x=0;x<D;x++){int w=0;for(int j=0;j<D-1;j++)w+=v[PP(b,j)]*SS(b,x,j); if(x==ob)ow=w; if(w>bw){bw=w;ba=x;}}
     if(bw>ow){a[b]=ba;ch=1;} for(int j=0;j<D-1;j++)v[PP(b,j)]+=SS(b,a[b],j);}
     if(!ch){ /* perturb-free */ } }
  long e=0;for(int p=1;p<Q;p++)e+=v[p]*v[p]; if(e>best){best=e;cnt=0;} if(e==best)cnt++; }
 double ep=(double)best/((Q-1.0)*k*k); printf("SEARCH best sum %ld eps=%.6f mu=%.6f hits %d/%d\n",best,ep,ep*(D-1.0)/(D*(D+1.0)),cnt,T);
}
