/* Prints the support of every codeword of weight W (one line of coordinates, 0-based) of a binary code
   given in tomat.py format on stdin.  cc -O2 -fopenmp w64list.c -o w64list; ./w64list 64 < code > words.txt */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
int main(int argc, char **argv) {
  int W = atoi(argv[1]), n, k;
  if (scanf("%d %d", &n, &k) != 2 || n > 256 || k > 40) return 1;
  uint64_t (*r)[4] = calloc(k, sizeof *r);
  for (int i = 0; i < k; i++) for (int j = 0; j < n; j++) { int d; if (scanf("%d", &d) != 1) return 1; if (d) r[i][j >> 6] |= 1ULL << (j & 63); }
  int t = k < 12 ? k : 12, lo = k - t;
  #pragma omp parallel
  {
    char buf[1 << 16]; int sup[256];
    #pragma omp for schedule(dynamic, 1)
    for (uint64_t p = 0; p < (1ULL << t); p++) {
      uint64_t c[4] = {0};
      for (int j = 0; j < t; j++) if (p >> j & 1) for (int w = 0; w < 4; w++) c[w] ^= r[lo + j][w];
      for (uint64_t i = 0; i < (1ULL << lo); i++) {
        if (i) { int b = __builtin_ctzll(i); for (int w = 0; w < 4; w++) c[w] ^= r[b][w]; }
        int wt = __builtin_popcountll(c[0]) + __builtin_popcountll(c[1]) + __builtin_popcountll(c[2]) + __builtin_popcountll(c[3]);
        if (wt != W) continue;
        int m = 0, len = 0;
        for (int w = 0; w < 4; w++) { uint64_t x = c[w]; while (x) { sup[m++] = 64 * w + __builtin_ctzll(x); x &= x - 1; } }
        for (int a = 0; a < m; a++) len += sprintf(buf + len, a ? " %d" : "%d", sup[a]);
        buf[len++] = '\n'; buf[len] = 0;
        #pragma omp critical
        fputs(buf, stdout);
      }
    }
  }
  return 0;
}
