/* Bistochastic Butson forms of the BH(8,q) classes (Aalto format), over mu_n for all n in m*2^N, m = lcm(q,4),
   in the cases where 2 has a single prime above it in Q(zeta_m) (m = 4,8,12,16,20). Row sums must then lie in
   2(1+i)mu_n, and existence <=> exact cover of 8 columns + 8 rows by supports of
   X_K = { x in (mu_m U 0)^8 : Kx in (0 U 2(1+i)mu_m)^8 }.  Exact arithmetic in the power basis of Z[zeta_m].
   usage: butson8 file m   -> one line per class: index, #supports, direct mu_m form (0/1), some mu_n form (0/1) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "ztab.h"
static int m, phi; static const int *Z; /* Z[e*phi + t] */
static int K[8][8];
static int nT; static int T[64][16];   /* targets incl. 0 at index 0 */
typedef struct { uint64_t key; int idx; } KI;
static int cmpk(const void*a,const void*b){ uint64_t x=((KI*)a)->key,y=((KI*)b)->key; return x<y?-1:x>y; }
static uint64_t pack(const int*c){ uint64_t k=0; for(int t=0;t<phi;t++) k=(k<<6)|(uint64_t)(c[t]+32); return k; }
static int inT(const int*c){ for(int s=0;s<nT;s++){ int ok=1; for(int t=0;t<phi;t++) if(c[t]!=T[s][t]){ok=0;break;} if(ok) return 1;} return 0; }
static char sup[65536];
static int sets[65536], nsets;
static int cover(int cov){ if(cov==0xFFFF) return 1; int best=-1,bc=1<<30;
  for(int i=0;i<16;i++) if(!(cov>>i&1)){ int c=0; for(int s=0;s<nsets;s++) if((sets[s]>>i&1)&&!(sets[s]&cov)) c++; if(c<bc){bc=c;best=i;} if(c==0) return 0; }
  for(int s=0;s<nsets;s++) if((sets[s]>>best&1)&&!(sets[s]&cov)) if(cover(cov|sets[s])) return 1; return 0; }
int main(int argc,char**argv){
  m=atoi(argv[2]);
  if(m==4){phi=PHI_4;Z=&Z_4[0][0];} else if(m==8){phi=PHI_8;Z=&Z_8[0][0];} else if(m==12){phi=PHI_12;Z=&Z_12[0][0];}
  else if(m==16){phi=PHI_16;Z=&Z_16[0][0];} else if(m==20){phi=PHI_20;Z=&Z_20[0][0];} else {fprintf(stderr,"bad m\n");return 1;}
  /* targets: 0 and 2(zeta^k + zeta^(k+m/4)) */
  nT=1; memset(T[0],0,sizeof(T[0]));
  for(int k=0;k<m;k++){ for(int t=0;t<phi;t++) T[nT][t]=2*(Z[k*phi+t]+Z[((k+m/4)%m)*phi+t]); nT++; }
  FILE*f=fopen(argv[1],"r"); char line[1024]; int idx=0;
  int V=m+1, H4=V*V*V*V;
  int *PL=malloc(sizeof(int)*H4*8*phi), *PR=malloc(sizeof(int)*H4*8*phi); KI *kr=malloc(sizeof(KI)*H4);
  while(fgets(line,sizeof line,f)){
    if(strlen(line)<70) continue; idx++;
    int q=line[5]-48;
    for(int i=0;i<8;i++)for(int j=0;j<8;j++) K[i][j]=(line[6+8*i+j]-48)*(m/q);
    /* partial sums */
    for(int h=0;h<2;h++){ int *P=h?PR:PL;
      for(int a=0;a<H4;a++){ int v[4]={a%V,(a/V)%V,(a/V/V)%V,a/V/V/V};
        for(int i=0;i<8;i++){ int *c=P+(a*8+i)*phi; for(int t=0;t<phi;t++) c[t]=0;
          for(int j=0;j<4;j++) if(v[j]<m){ int e=(K[i][4*h+j]+v[j])%m; for(int t=0;t<phi;t++) c[t]+=Z[e*phi+t]; } } } }
    for(int b=0;b<H4;b++){ kr[b].key=pack(PR+(b*8+0)*phi); kr[b].idx=b; }
    qsort(kr,H4,sizeof(KI),cmpk);
    memset(sup,0,sizeof sup); int direct=0;
    for(int a=0;a<H4;a++){ int *pl=PL+a*8*phi;
      for(int s=0;s<nT;s++){ int need[16]; for(int t=0;t<phi;t++) need[t]=T[s][t]-pl[t]; uint64_t key=pack(need);
        int lo=0,hi=H4; while(lo<hi){int mid=(lo+hi)/2; if(kr[mid].key<key) lo=mid+1; else hi=mid;}
        for(int p=lo;p<H4&&kr[p].key==key;p++){ int b=kr[p].idx; int *pr=PR+b*8*phi; int ok=1, rm=0; int c[16];
          for(int i=0;i<8&&ok;i++){ for(int t=0;t<phi;t++) c[t]=pl[i*phi+t]+pr[i*phi+t]; if(!inT(c)) ok=0; else { int nz=0; for(int t=0;t<phi;t++) if(c[t]) nz=1; if(nz) rm|=1<<i; } }
          if(!ok) continue;
          int va[4]={a%V,(a/V)%V,(a/V/V)%V,a/V/V/V}, vb[4]={b%V,(b/V)%V,(b/V/V)%V,b/V/V/V}, cm=0;
          for(int j=0;j<4;j++){ if(va[j]<m) cm|=1<<j; if(vb[j]<m) cm|=1<<(4+j); }
          if(cm){ sup[cm|(rm<<8)]=1; if(cm==0xFF) direct=1; } } } }
    nsets=0; for(int s=1;s<65536;s++) if(sup[s]) sets[nsets++]=s;
    int cv=cover(0);
    printf("%d %d %d %d\n",idx,nsets,direct,cv); fflush(stdout);
  }
  return 0;
}
