/* mu4o20.c -- exact search: real Hadamard H of order 20, column multipliers b in mu_4^20 (b_0=1) such that all row sums
   have norm 20 in Z[i]; then counts those giving a bistochastic Butson matrix over mu_4 (all row sums associates).
   Meet in the middle: columns 0-9 (b_0=1) / 10-19, sorted by exact sums on rows 0,1.  Usage: mu4o20 file */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int H[N][N]; static signed char RR[1<<20][N], RI[1<<20][N]; static int key[1<<20], idx[1<<20];
static const int ur[4]={1,0,-1,0}, ui[4]={0,1,0,-1};
int cmp(const void*a,const void*b){int x=key[*(int*)a],y=key[*(int*)b];return (x>y)-(x<y);}
int mk(int a,int b,int c,int d){return (((a+40)*81+(b+40))*81+(c+40))*81+(d+40);}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); for(int i=0;i<N;i++)for(int j=0;j<N;j++) fscanf(f,"%d",&H[i][j]); fclose(f);
  int nR=1<<20;
  for(int r=0;r<nR;r++){ int e[10]; for(int j=0;j<10;j++) e[j]=(r>>(2*j))&3;
    for(int i=0;i<N;i++){int sr=0,si=0; for(int j=0;j<10;j++){sr+=H[i][10+j]*ur[e[j]]; si+=H[i][10+j]*ui[e[j]];} RR[r][i]=sr; RI[r][i]=si;}
    key[r]=mk(RR[r][0],RI[r][0],RR[r][1],RI[r][1]); idx[r]=r; }
  qsort(idx,nR,sizeof(int),cmp);
  int sk[1<<20]; for(int r=0;r<nR;r++) sk[r]=key[idx[r]];
  int T[8][2],nt=0; for(int x=-5;x<=5;x++)for(int y=-5;y<=5;y++) if(x*x+y*y==20){T[nt][0]=x;T[nt][1]=y;nt++;}
  long nsol=0,nbis=0; int nL=1<<18;
  for(int l=0;l<nL;l++){ int e[10]; e[0]=0; for(int j=1;j<10;j++) e[j]=(l>>(2*(j-1)))&3;
    int lr[N],li[N]; for(int i=0;i<N;i++){int sr=0,si=0; for(int j=0;j<10;j++){sr+=H[i][j]*ur[e[j]]; si+=H[i][j]*ui[e[j]];} lr[i]=sr; li[i]=si;}
    for(int a=0;a<nt;a++)for(int c=0;c<nt;c++){
      int need=mk(T[a][0]-lr[0],T[a][1]-li[0],T[c][0]-lr[1],T[c][1]-li[1]);
      int lo=0,hi=nR; while(lo<hi){int mid=(lo+hi)/2; if(sk[mid]<need) lo=mid+1; else hi=mid;}
      for(int p=lo;p<nR && sk[p]==need;p++){ int r=idx[p],ok=1;
        for(int i=2;i<N&&ok;i++){int x=lr[i]+RR[r][i],y=li[i]+RI[r][i]; if(x*x+y*y!=20) ok=0;}
        if(!ok) continue; nsol++;
        /* bistochastic over mu_4 iff each row sum is i^k times the first one */
        int x0=lr[0]+RR[r][0],y0=li[0]+RI[r][0],bis=1;
        for(int i=1;i<N&&bis;i++){int x=lr[i]+RR[r][i],y=li[i]+RI[r][i];
          if(!((x==x0&&y==y0)||(x==-y0&&y==x0)||(x==-x0&&y==-y0)||(x==y0&&y==-x0))) bis=0;}
        if(bis){ if(nbis==0){printf("  first bistochastic b exponents: "); for(int j=0;j<10;j++)printf("%d ",e[j]); for(int j=0;j<10;j++)printf("%d ",(r>>(2*j))&3); printf("\n");} nbis++; }
      }}
    if(l%32768==0){printf("  progress %d/%d: %ld vectors, %ld bistochastic\n",l,nL,nsol,nbis); fflush(stdout);}
  }
  printf("%s: %ld vectors b in mu_4^20 with all |row sums|^2=20; %ld give a bistochastic Butson form over mu_4\n",argv[1],nsol,nbis);
}
