#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
int main(void){
  int n,k; if(scanf("%d %d",&n,&k)!=2||n<1||n>256||k<1||k>40){fprintf(stderr,"bad header\n");return 1;}
  uint64_t (*r)[4]=calloc(k,sizeof *r);
  for(int i=0;i<k;i++)for(int j=0;j<n;j++){int d;if(scanf("%d",&d)!=1||(d!=0&&d!=1)){fprintf(stderr,"bad entry\n");return 1;}if(d)r[i][j>>6]|=1ULL<<(j&63);}
  int t=k<12?k:12; int lo=k-t; uint64_t ntask=1ULL<<t, inner=1ULL<<lo;
  uint64_t tot[257]; memset(tot,0,sizeof tot);
  #pragma omp parallel
  { uint64_t h[257]; memset(h,0,sizeof h);
    #pragma omp for schedule(dynamic,1)
    for(uint64_t p=0;p<ntask;p++){
      uint64_t c0=0,c1=0,c2=0,c3=0;
      for(int j=0;j<t;j++)if(p>>j&1){c0^=r[lo+j][0];c1^=r[lo+j][1];c2^=r[lo+j][2];c3^=r[lo+j][3];}
      h[__builtin_popcountll(c0)+__builtin_popcountll(c1)+__builtin_popcountll(c2)+__builtin_popcountll(c3)]++;
      for(uint64_t i=1;i<inner;i++){int b=__builtin_ctzll(i);
        c0^=r[b][0];c1^=r[b][1];c2^=r[b][2];c3^=r[b][3];
        h[__builtin_popcountll(c0)+__builtin_popcountll(c1)+__builtin_popcountll(c2)+__builtin_popcountll(c3)]++;}
    }
    #pragma omp critical
    for(int w=0;w<=256;w++)tot[w]+=h[w];
  }
  uint64_t sum=0; int dmin=-1;
  for(int w=0;w<=n;w++){sum+=tot[w]; if(w>0&&tot[w]&&dmin<0)dmin=w;}
  printf("n=%d k=%d total=%llu (2^k=%llu) zero_words=%llu d=%d\n",n,k,(unsigned long long)sum,(unsigned long long)(1ULL<<k),(unsigned long long)tot[0],dmin);
  printf("dist");for(int w=1;w<=n;w++)if(tot[w])printf(" %d:%llu",w,(unsigned long long)tot[w]);printf("\n");
  return 0;
}
