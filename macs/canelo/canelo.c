/* canelo.c -- BH(16,4) classes which are not bistochastic over mu_4 (holloway output 0): decide whether they become
   bistochastic over some mu_{2^a}, by the exact cover theorem (m=4, c=4): enumerate the supports of
   X = { x in ({0} u mu_4)^16, x != 0 : every (Hx)_i in {0, 4, -4, 4i, -4i} } by meet in the middle, then search an
   exact cover of the 16 columns + 16 rows by such supports.
   Usage:  ./canelo BH-16-4.txt WORKER NWORKERS HOURS      (needs holloway-out-0.txt ... holloway-out-3.txt here)
   Output: canelo-out-<worker>.txt, one line per class: line_number  number_of_supports  cover(1/0/-1=gave up)  parts
   Resumable: rerun the same command, finished classes are skipped.  Prints progress every minute. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 16
#define NH 390625              /* 5^8 half vectors */
#define NK 83521               /* 289^2 keys on rows 0,1 */
static const int ure[5]={0,1,0,-1,0}, uim[5]={0,0,1,0,-1};   /* code 0 = zero, 1..4 = 1,i,-1,-i */
static signed char LR[NH][N],LI[NH][N],RR[NH][N],RI[NH][N];
static int bstart[NK+1], bidx[NH], cnt[NK+1];
static unsigned short lmask[NH], rmask[NH];
static int E[N][N];
/* support hash set */
#define HS (1<<22)
static unsigned int hkey[HS]; static char hused[HS]; static unsigned int sup[HS]; static int nsup;
static void hclear(void){ memset(hused,0,HS); nsup=0; }
static void hadd(unsigned int s){ unsigned int h=(s*2654435761u)&(HS-1); while(hused[h]){ if(hkey[h]==s) return; h=(h+1)&(HS-1);} hused[h]=1; hkey[h]=s; if(nsup<HS/2) sup[nsup++]=s; }
static int istarget(int a,int b){ return (a==0&&b==0)||(a==4&&b==0)||(a==-4&&b==0)||(a==0&&b==4)||(a==0&&b==-4); }
static void halfsums(int c0, signed char (*SR)[N], signed char (*SI)[N], unsigned short *mask){
  for(int h=0;h<NH;h++){ int code[8],t=h; unsigned short m=0; for(int j=0;j<8;j++){code[j]=t%5;t/=5; if(code[j]) m|=1<<(c0+j);} mask[h]=m;
    for(int i=0;i<N;i++){ int sr=0,si=0; for(int j=0;j<8;j++){ int c=code[j]; if(!c) continue; int e=(E[i][c0+j]+c-1)&3; sr+=ure[e+1]; si+=uim[e+1]; } SR[h][i]=sr; SI[h][i]=si; } } }
static int keyof(int r0,int i0,int r1,int i1){ if(r0<-8||r0>8||i0<-8||i0>8||r1<-8||r1>8||i1<-8||i1>8) return -1; return ((r0+8)*17+(i0+8))*289+(r1+8)*17+(i1+8); }
/* exact cover by DFS: candidates indexed by lowest set bit */
static int *byl[32]; static int nbyl[32]; static long nodes; static int depth, bestparts;
static int dfs(unsigned int covered,int parts){
  if(covered==0xFFFFFFFFu){ bestparts=parts; return 1; }
  if(++nodes>20000000L) return -1;
  int e=__builtin_ctz(~covered);
  for(int k=0;k<nbyl[e];k++){ unsigned int s=sup[byl[e][k]]; if(s&covered) continue; int r=dfs(covered|s,parts+1); if(r) return r; }
  return 0; }
static unsigned long long rkey[NH]; static int ord[NH];
static int cmpk(const void*a,const void*b){ unsigned long long x=rkey[*(const int*)a],y=rkey[*(const int*)b]; return (x>y)-(x<y); }
static unsigned long long resid(signed char *R, signed char *I, int neg){ unsigned long long k=0;
  for(int i=0;i<N;i++){ int a=R[i],b=I[i]; if(neg){a=-a;b=-b;} k|=(unsigned long long)(((a&3))|((b&3)<<2))<<(4*i); } return k; }
static int solve_class(const char *line, int *ns, int *parts){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) E[i][j]=(line[6+16*i+j]-48)&3;
  halfsums(0,LR,LI,lmask); halfsums(8,RR,RI,rmask);
  /* all targets are 0 mod 4 in Z[i]: left and right row sums must be opposite mod 4 on all 16 rows (exact 64-bit key) */
  for(int h=0;h<NH;h++){ rkey[h]=resid(RR[h],RI[h],0); ord[h]=h; }
  qsort(ord,NH,sizeof(int),cmpk);
  static unsigned long long sk[NH]; for(int h=0;h<NH;h++) sk[h]=rkey[ord[h]];
  hclear();
  for(int l=0;l<NH;l++){
    unsigned long long need=resid(LR[l],LI[l],1);
    int lo=0,hi=NH; while(lo<hi){int mid=(lo+hi)>>1; if(sk[mid]<need) lo=mid+1; else hi=mid;}
    for(int p=lo;p<NH && sk[p]==need;p++){ int r=ord[p]; if(l==0&&r==0) continue; int ok=1; unsigned int rows=0;
      for(int i=0;i<N;i++){ int x=LR[l][i]+RR[r][i], y=LI[l][i]+RI[r][i]; if(!istarget(x,y)){ok=0;break;} if(x||y) rows|=1u<<i; }
      if(ok) hadd(((unsigned int)(lmask[l]|rmask[r]))|(rows<<16)); } }
  *ns=nsup;
  for(int e=0;e<32;e++) nbyl[e]=0;
  for(int s=0;s<nsup;s++) nbyl[__builtin_ctz(sup[s])]++;
  for(int e=0;e<32;e++){ byl[e]=realloc(byl[e],sizeof(int)*(nbyl[e]+1)); nbyl[e]=0; }
  for(int s=0;s<nsup;s++){ int e=__builtin_ctz(sup[s]); byl[e][nbyl[e]++]=s; }
  nodes=0; bestparts=0; int r=dfs(0,0); *parts=(r==1)?bestparts:0; return r; }
static char *readhol(int w){ char fn[64]; sprintf(fn,"holloway-out-%d.txt",w); FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"missing %s\n",fn); exit(1);} return (char*)f; }
int main(int argc,char**argv){
  if(argc<5){ fprintf(stderr,"usage: %s BH-16-4.txt WORKER NWORKERS HOURS\n",argv[0]); return 1; }
  int W=atoi(argv[2]), NW=atoi(argv[3]); double hours=atof(argv[4]);
  /* classes with holloway result 0 */
  static char zero[1786800]; int nz=0, maxl=0;
  for(int w=0;w<4;w++){ FILE*f=(FILE*)readhol(w); int ln,v; while(fscanf(f,"%d %d",&ln,&v)==2){ if(ln<1786800){ zero[ln]=(v==0)?1:2; if(v==0) nz++; if(ln>maxl) maxl=ln; } } fclose(f); }
  printf("canelo worker %d/%d: %d classes not bistochastic over mu_4 (from holloway)\n",W,NW,nz); fflush(stdout);
  /* deterministic shuffle of these classes; this worker takes positions W, W+NW, ... */
  int *list=malloc(sizeof(int)*nz); int m=0; for(int ln=1;ln<=maxl;ln++) if(zero[ln]==1) list[m++]=ln;
  unsigned long long st=20261119ULL; for(int i=nz-1;i>0;i--){ st=st*6364136223846793005ULL+1442695040888963407ULL; int j=(int)((st>>33)%(unsigned long long)(i+1)); int t=list[i]; list[i]=list[j]; list[j]=t; }
  static char want[1786800]; for(int i=W;i<nz;i+=NW) want[list[i]]=1;
  /* already done */
  char fn[64]; sprintf(fn,"canelo-out-%d.txt",W); FILE*fo=fopen(fn,"r"); int done=0;
  if(fo){ int ln,a,b,c; while(fscanf(fo,"%d %d %d %d",&ln,&a,&b,&c)==4){ if(want[ln]==1){want[ln]=3;done++;} } fclose(fo); }
  /* load the wanted lines */
  int nwant=0; for(int ln=1;ln<=maxl;ln++) if(want[ln]==1) nwant++;
  char (*lines)[263]=malloc((size_t)nwant*263); int *lno=malloc(sizeof(int)*nwant); int got=0;
  int *pos=malloc(sizeof(int)*(maxl+1)); for(int i=0;i<=maxl;i++) pos[i]=-1;
  { FILE*f=fopen(argv[1],"r"); if(!f){fprintf(stderr,"cannot open %s\n",argv[1]); return 1;} static char buf[4096]; int ln=0;
    while(fgets(buf,sizeof buf,f)){ if(strlen(buf)<262) continue; ln++; if(ln<=maxl && want[ln]==1){ memcpy(lines[got],buf,262); lines[got][262]=0; lno[got]=ln; pos[ln]=got; got++; } } fclose(f); }
  printf("  this worker: %d classes, %d already done, %d loaded\n",nwant+done,done,got); fflush(stdout);
  /* self test on 2 classes which are bistochastic over mu_4: a cover must exist */
  { FILE*f=fopen(argv[1],"r"); static char buf[4096]; int ln=0,tested=0;
    while(tested<2 && fgets(buf,sizeof buf,f)){ if(strlen(buf)<262) continue; ln++; if(zero[ln]==2){ int ns,parts; int r=solve_class(buf,&ns,&parts);
      printf("  self-test on class %d (bistochastic over mu_4): %d supports, cover %d with %d parts %s\n",ln,ns,r,parts,r==1?"OK":"FAILED"); fflush(stdout); if(r!=1) return 2; tested++; } } fclose(f); }
  fo=fopen(fn,"a"); time_t t0=time(NULL), tp=t0; int nd=0, ncov=0;
  for(int i=W;i<nz;i+=NW){ int ln=list[i]; if(want[ln]!=1) continue;
    if(difftime(time(NULL),t0)>hours*3600){ printf("time limit reached\n"); break; }
    int ns,parts; int r=solve_class(lines[pos[ln]],&ns,&parts);
    fprintf(fo,"%d %d %d %d\n",ln,ns,r,parts); fflush(fo); nd++; if(r==1) ncov++;
    if(r==1){ printf("  !!! class %d: exact cover found (%d supports, %d parts)\n",ln,ns,parts); fflush(stdout); }
    if(difftime(time(NULL),tp)>=60){ tp=time(NULL); printf("  [worker %d] %.0f min: %d classes done this session (%d before), %d with a cover\n",W,difftime(tp,t0)/60,nd,done,ncov); fflush(stdout); } }
  fclose(fo); printf("worker %d finished: %d classes this session, %d with a cover. Output in %s\n",W,nd,ncov,fn); return 0; }
