/* Exhaustive search of bistochastic forms of a real Hadamard matrix of order 16 over mu_8.
   b_0 = 1, b_j = zeta^{k_j}, zeta = e^{i pi/4}, k_j in allowed set; row sums S_i in Z[zeta] stored as
   4 integer coordinates (basis 1,zeta,zeta^2,zeta^3, zeta^4 = -1). Exact final test |S_i|^2 = 16:
   sum c_r^2 = 16 and c0c1+c1c2+c2c3-c0c3 = 0. Pruning: (4-m)^2 <= |P_i|^2 <= (4+m)^2, m = columns left.
   usage: bistomu8 matrixfile step first_k  (step=1: mu_8, 2: mu_4, 4: real; first_k = value of k_1, or -1 for all)
   output: one line per solution, the 16 exponents k_j (units pi/4). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 16
int H[N][N]; int P[N+1][N][4]; int k[N]; long long nsol=0, nodes=0; int step;
static const double R2=1.4142135623730951;
static inline double mod2(int *c){ return (double)(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]+c[3]*c[3]) + R2*(c[0]*c[1]+c[1]*c[2]+c[2]*c[3]-c[0]*c[3]); }
void dfs(int j){
  nodes++;
  if(j==N){
    for(int i=0;i<N;i++){ int *c=P[N][i];
      if(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]+c[3]*c[3]!=16 || c[0]*c[1]+c[1]*c[2]+c[2]*c[3]-c[0]*c[3]!=0) return; }
    nsol++; for(int t=0;t<N;t++) printf("%d ",k[t]); printf("\n"); fflush(stdout); return;
  }
  for(int kk=0;kk<8;kk+=step){
    k[j]=kk; int r=kk&3, s=(kk<4)?1:-1; int m=N-1-j; double lo=(4.0-m)>0?(4.0-m)*(4.0-m):-1, hi=(4.0+m)*(4.0+m); int ok=1;
    for(int i=0;i<N;i++){ for(int t=0;t<4;t++) P[j+1][i][t]=P[j][i][t]; P[j+1][i][r]+=s*H[i][j];
      double q=mod2(P[j+1][i]); if(q<lo-1e-9||q>hi+1e-9){ok=0;break;} }
    if(ok) dfs(j+1);
  }
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); for(int i=0;i<N;i++)for(int j=0;j<N;j++) fscanf(f,"%d",&H[i][j]); fclose(f);
  step=atoi(argv[2]); int first=atoi(argv[3]);
  k[0]=0; for(int i=0;i<N;i++){ for(int t=0;t<4;t++) P[1][i][t]=0; P[1][i][0]=H[i][0]; }
  if(first<0) dfs(1);
  else { /* fix k_1 */ int kk=first; k[1]=kk; int r=kk&3,s=(kk<4)?1:-1;
    for(int i=0;i<N;i++){ for(int t=0;t<4;t++) P[2][i][t]=P[1][i][t]; P[2][i][r]+=s*H[i][1]; } dfs(2); }
  fprintf(stderr,"solutions %lld nodes %lld\n",nsol,nodes); return 0;
}
