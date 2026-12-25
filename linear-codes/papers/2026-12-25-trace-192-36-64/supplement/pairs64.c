/* pairs64.c (Remark 3.2): for a binary code in tomat.py format on stdin, N[p][q] = the number of codewords
   of weight W that contain coordinates p and q. Build: cc -O2 -fopenmp pairs64.c   Run: ./a.out 64 < code */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv) {
  int W = atoi(argv[1]), n, k;
  if (scanf("%d %d", &n, &k) != 2 || n > 256 || k > 40) return 1;
  uint64_t (*r)[4] = calloc(k, sizeof *r);
  for (int i = 0; i < k; i++) for (int j = 0; j < n; j++) { int d; if (scanf("%d", &d) != 1) return 1; if (d) r[i][j >> 6] |= 1ULL << (j & 63); }
  static uint64_t N[256][256]; uint64_t cnt = 0;
  int t = k < 12 ? k : 12, lo = k - t;
  #pragma omp parallel
  {
    uint64_t (*M)[256] = calloc(256, sizeof *M); uint64_t lc = 0; int sup[256];
    #pragma omp for schedule(dynamic, 1)
    for (uint64_t p = 0; p < (1ULL << t); p++) {
      uint64_t c[4] = {0};
      for (int j = 0; j < t; j++) if (p >> j & 1) for (int w = 0; w < 4; w++) c[w] ^= r[lo + j][w];
      for (uint64_t i = 0; i < (1ULL << lo); i++) {
        if (i) { int b = __builtin_ctzll(i); for (int w = 0; w < 4; w++) c[w] ^= r[b][w]; }
        int wt = __builtin_popcountll(c[0]) + __builtin_popcountll(c[1]) + __builtin_popcountll(c[2]) + __builtin_popcountll(c[3]);
        if (wt != W) continue;
        int m = 0;
        for (int w = 0; w < 4; w++) { uint64_t x = c[w]; while (x) { sup[m++] = 64 * w + __builtin_ctzll(x); x &= x - 1; } }
        for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) M[sup[a]][sup[b]]++;
        lc++;
      }
    }
    #pragma omp critical
    { cnt += lc; for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) N[a][b] += M[a][b]; }
    free(M);
  }
  printf("%d %llu\n", n, (unsigned long long)cnt);
  for (int a = 0; a < n; a++) { for (int b = 0; b < n; b++) printf("%llu ", (unsigned long long)N[a][b]); printf("\n"); }
  return 0;
}
