/* Exact classical values on two qubits: all 4^15/16 rules for Alice, best reply for Bob.
   Game A: m=1, x,y independent given P. Game B: exact half overlap (x != y sharing P). Also the exact best mean psi^2.
   Input: 15 lines "p1 p2 p3 s1 s2 s3" = the three Paulis (0..14) of a basis and one valid sign triple. Other answers flip two signs. */
#include <stdio.h>
int P[15][3],S[15][3];static const int fl[4][3]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
int main(){for(int i=0;i<15;i++)if(scanf("%d%d%d%d%d%d",&P[i][0],&P[i][1],&P[i][2],&S[i][0],&S[i][1],&S[i][2])!=6)return 1;
 int bestA=0,bestB=0,bestC=0;long cnt=0;
 /* symmetry: conjugating by the 16 Paulis acts on answers; fix the answers of bases 0 and k, k the first basis disjoint from 0 */
 int k=1;for(;k<15;k++){int d=1;for(int a=0;a<3;a++)for(int b=0;b<3;b++)if(P[0][a]==P[k][b])d=0;if(d)break;}
 int ord[13],o=0;for(int i=1;i<15;i++)if(i!=k)ord[o++]=i;
 for(long z=0;z<(1L<<26);z++){int a[15]={0},c[15]={0};for(int i=0;i<13;i++)a[ord[i]]=(z>>(2*i))&3;
  for(int i=0;i<15;i++)for(int j=0;j<3;j++)c[P[i][j]]+=S[i][j]*fl[a[i]][j];
  int A=0,B=0,C=0;for(int p=0;p<15;p++)C+=c[p]*c[p];
  for(int y=0;y<15;y++){int mA=-99,mB=-99;for(int b=0;b<4;b++){int u=0,v=0;for(int j=0;j<3;j++){int s=S[y][j]*fl[b][j];u+=s*c[P[y][j]];v+=s*(c[P[y][j]]-S[y][j]*fl[a[y]][j]);}if(u>mA)mA=u;if(v>mB)mB=v;}A+=mA;B+=mB;}
  if(A>bestA)bestA=A;if(B>bestB)bestB=B;if(C>bestC)bestC=C;cnt++;}
 printf("rules %ld\nm=1 value 1/2+1/2*%d/135 = %.6f\nhalf overlap value 1/2+1/2*%d/90 = %.6f\nbest mean psi^2 %d/135 = %.6f\n",cnt,bestA,.5+.5*bestA/135.,bestB,.5+.5*bestB/90.,bestC,bestC/135.);}
