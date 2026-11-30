/* holloway.c -- for each complex Hadamard matrix of order 16 in the Aalto file BH-16-4.txt (entries i^e),
   decide exactly whether it is equivalent to a bistochastic matrix with entries in mu_4 = {1,i,-1,-i}.
   Column multipliers b in mu_4^16, b_0 = 1; row sums of Kb are Gaussian integers of modulus 4, hence in
   {4,4i,-4,-4i}; meet in the middle on columns 0-7 / 8-15, bucketing the right half by its exact sums on rows 0,1.
   Output: holloway-out-<w>.txt, one line per class: line number, 1 (bistochastic over mu_4) or 0 (not).
   Build: clang -O3 -o holloway holloway.c      Run: ./holloway BH-16-4.txt WORKER NWORKERS HOURS            */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NL 16384
#define NR 65536
#define NB 83521               /* 17^4 buckets for (re0,im0,re1,im1) in [-8,8] */
static const int UR[4]={1,0,-1,0}, UI[4]={0,1,0,-1};
static signed char LR[NL][16],LI[NL][16],RR[NR][16],RI[NR][16];
static int start[NB+1], cnt[NB], lst[NR];
static int E[16][16];
static inline int bkey(int a,int b,int c,int d){ return (((a+8)*17+(b+8))*17+(c+8))*17+(d+8); }
static int solve(void){
  for(int x=0;x<NL;x++){ int v[8]; v[0]=0; int t=x; for(int j=1;j<8;j++){v[j]=t&3;t>>=2;}
    for(int i=0;i<16;i++){ int r=0,im=0; for(int j=0;j<8;j++){int e=(E[i][j]+v[j])&3; r+=UR[e]; im+=UI[e];} LR[x][i]=r; LI[x][i]=im; } }
  memset(cnt,0,sizeof cnt);
  for(int x=0;x<NR;x++){ int v[8]; int t=x; for(int j=0;j<8;j++){v[j]=t&3;t>>=2;}
    for(int i=0;i<16;i++){ int r=0,im=0; for(int j=0;j<8;j++){int e=(E[i][8+j]+v[j])&3; r+=UR[e]; im+=UI[e];} RR[x][i]=r; RI[x][i]=im; }
    cnt[bkey(RR[x][0],RI[x][0],RR[x][1],RI[x][1])]++; }
  start[0]=0; for(int k=0;k<NB;k++) start[k+1]=start[k]+cnt[k];
  memset(cnt,0,sizeof cnt);
  for(int x=0;x<NR;x++){ int k=bkey(RR[x][0],RI[x][0],RR[x][1],RI[x][1]); lst[start[k]+cnt[k]++]=x; }
  static const int TR[4]={4,0,-4,0}, TI[4]={0,4,0,-4};
  for(int x=0;x<NL;x++) for(int a=0;a<4;a++) for(int b=0;b<4;b++){
    int r0=TR[a]-LR[x][0], i0=TI[a]-LI[x][0], r1=TR[b]-LR[x][1], i1=TI[b]-LI[x][1];
    if(r0<-8||r0>8||i0<-8||i0>8||r1<-8||r1>8||i1<-8||i1>8) continue;
    int k=bkey(r0,i0,r1,i1);
    for(int p=start[k];p<start[k+1];p++){ int y=lst[p], ok=1;
      for(int i=2;i<16;i++){ int sr=LR[x][i]+RR[y][i], si=LI[x][i]+RI[y][i];
        if(!((si==0&&(sr==4||sr==-4))||(sr==0&&(si==4||si==-4)))){ok=0;break;} }
      if(ok) return 1; } }
  return 0;
}
int main(int argc,char**argv){
  int w=atoi(argv[2]), W=atoi(argv[3]); double hours=atof(argv[4]); time_t t0=time(NULL);
  char outn[64]; sprintf(outn,"holloway-out-%d.txt",w);
  /* resume: find last line done */
  long last=0; FILE*o=fopen(outn,"r"); if(o){ long a; int b; while(fscanf(o,"%ld %d",&a,&b)==2) last=a; fclose(o); }
  o=fopen(outn,"a"); FILE*f=fopen(argv[1],"r"); char line[512]; long ln=0;
  while(fgets(line,sizeof line,f)){ ln++; if(strlen(line)<262) continue; if(ln%W!=w || ln<=last) continue;
    if(difftime(time(NULL),t0)>hours*3600) break;
    for(int i=0;i<16;i++)for(int j=0;j<16;j++) E[i][j]=line[6+16*i+j]-48;
    fprintf(o,"%ld %d\n",ln,solve()); fflush(o); }
  fclose(o); fclose(f); return 0;
}
