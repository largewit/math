/* walsh_cert.c: the certificate of Section 4 (Table 2) and the witnesses of Table 3.
   F = GF(2)[t]/(t^6+t+1) = GF(64); an element is a 6-bit integer, bit i = coefficient of t^i.
   alpha = t^9, omega = t^21, h = (1, alpha, alpha^3). For every pi = (B, C, E, J, Z) != 0
   with B, C in F, E in {0, 1}, J in GF(8) and Z in GF(4):
     g_i(x) = Tr6(B x^3 + C x^5 + h_i E x^13) + Tr3(h_i^4 J x^9) + Tr2(omega^i Z x^21),
     W_i(b) = sum over x in F of (-1)^(g_i(x) + Tr6(b x)),
     M_c    = max over u, v in F of sum_i (-1)^(c_i) W_i(L_i),  L = (u, v, u + v),
   for each class c = c0 + 2 c1 + 4 c2. Prints the maximum of M_c over all pi, for Z = 0
   and for Z != 0, with the first (B, C, E, J, Z, u, v) attaining it in the loop order below.
   --all also prints every case that attains it. --untwist-E, --untwist-J and --untwisted
   replace h_i, h_i^4, or all of h_i, h_i^4, omega^i by 1 (Section 6).
   Build: cc -O2 -fopenmp walsh_cert.c -o walsh_cert                                        */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int EXP[126], LOG[64], f8[8], f4[4];
static uint64_t lin[64], tB[64], tC[64], tE[3], tJ[3][8], tZ[3][4];
static int mul(int a, int b) { return a && b ? EXP[LOG[a] + LOG[b]] : 0; }
static int pw(int a, int e) { return e == 0 ? 1 : a ? EXP[LOG[a] * e % 63] : 0; }
static int tr(int y, int m) {                              /* y + y^2 + ... + y^(2^(m-1)) */
  int s = 0;
  for (int i = 0; i < m; i++, y = mul(y, y)) s ^= y;
  return s;
}
static uint64_t mask(int a, int e, int m) {                     /* bit x: Tr_m(a x^e) */
  uint64_t r = 0;
  for (int x = 0; x < 64; x++) {
    int t = tr(mul(a, pw(x, e)), m);
    if (t > 1) { fprintf(stderr, "trace outside GF(2)\n"); exit(1); }
    r |= (uint64_t)t << x;
  }
  return r;
}
static void walsh(int B, int C, int E, int J, int Z, int W[3][64]) {
  for (int i = 0; i < 3; i++) {
    uint64_t g = tB[B] ^ tC[C] ^ (E ? tE[i] : 0) ^ tJ[i][J] ^ tZ[i][Z];
    for (int b = 0; b < 64; b++) W[i][b] = 64 - 2 * __builtin_popcountll(g ^ lin[b]);
  }
}
static int S(int W[3][64], int c, int u, int v) {
  return (c & 1 ? -W[0][u] : W[0][u]) + (c & 2 ? -W[1][v] : W[1][v])
       + (c & 4 ? -W[2][u ^ v] : W[2][u ^ v]);
}
static void show(int64_t k) {   /* k = ((((B*64 + C)*2 + E)*8 + J)*4 + Z)*4096 + 64u + v */
  int a[6] = {k >> 24, k >> 18 & 63, f8[k >> 14 & 7], f4[k >> 12 & 3], k >> 6 & 63, k & 63};
  const char *nm[6] = {"B", "C", "J", "Z", "u", "v"};
  for (int i = 0; i < 6; i++) {
    if (i == 2) printf(" E=%d", (int)(k >> 17 & 1));
    if (a[i] < 2) printf(" %s=%d", nm[i], a[i]); else printf(" %s=t^%d", nm[i], LOG[a[i]]);
  }
  printf("\n");
}
int main(int argc, char **argv) {
  int all = 0, uE = 0, uJ = 0, uZ = 0;
  for (int k = 1; k < argc; k++)
    if (!strcmp(argv[k], "--all")) all = 1;
    else if (!strcmp(argv[k], "--untwist-E")) uE = 1;
    else if (!strcmp(argv[k], "--untwist-J")) uJ = 1;
    else if (!strcmp(argv[k], "--untwisted")) uE = uJ = uZ = 1;
    else { fprintf(stderr, "unknown option %s\n", argv[k]); return 2; }
  for (int i = 0, x = 1; i < 63; i++, x = x & 32 ? (x << 1) ^ 0x43 : x << 1)
    EXP[i] = EXP[i + 63] = x, LOG[x] = i;
  int al = pw(2, 9), om = pw(2, 21);
  int hE[3] = {1, al, pw(al, 3)}, hJ[3] = {1, pw(al, 4), pw(al, 12)};
  int hZ[3] = {1, om, pw(om, 2)};
  for (int i = 1; i < 3; i++) { if (uE) hE[i] = 1; if (uJ) hJ[i] = 1; if (uZ) hZ[i] = 1; }
  f4[1] = 1, f4[2] = om, f4[3] = pw(om, 2);
  for (int k = 0; k < 7; k++) f8[k + 1] = pw(al, k);
  for (int a = 0; a < 64; a++)
    lin[a] = mask(a, 1, 6), tB[a] = mask(a, 3, 6), tC[a] = mask(a, 5, 6);
  for (int i = 0; i < 3; i++) {
    tE[i] = mask(hE[i], 13, 6);
    for (int j = 0; j < 8; j++) tJ[i][j] = mask(mul(hJ[i], f8[j]), 9, 3);
    for (int z = 0; z < 4; z++) tZ[i][z] = mask(mul(hZ[i], f4[z]), 21, 2);
  }
  int best[16]; int64_t key[16]; long cases[2] = {0, 0};
  for (int g = 0; g < 16; g++) best[g] = -999, key[g] = INT64_MAX;
  for (int pass = 0; pass <= all; pass++) {    /* pass 1 (--all): one thread, in loop order */
    #pragma omp parallel if (pass == 0)
    {
      int lb[16], W[3][64]; int64_t lk[16]; long lc[2] = {0, 0};
      for (int g = 0; g < 16; g++) lb[g] = -999, lk[g] = INT64_MAX;
      #pragma omp for schedule(dynamic, 16) collapse(2)
      for (int B = 0; B < 64; B++) for (int C = 0; C < 64; C++)
        for (int E = 0; E < 2; E++) for (int J = 0; J < 8; J++) for (int Z = 0; Z < 4; Z++) {
          if (!(B | C | E | J | Z)) continue;
          walsh(B, C, E, J, Z, W);
          int64_t p = ((((int64_t)(B * 64 + C) * 2 + E) * 8 + J) * 4 + Z) * 4096;
          lc[Z != 0]++;
          for (int c = 0, g = 8 * (Z != 0); c < 8; c++, g++) {
            int m = -999, at = 0;
            if (pass) {
              for (int uv = 0; uv < 4096; uv++)
                if (S(W, c, uv >> 6, uv & 63) == best[g]) printf("all c=%d", c), show(p + uv);
              continue;
            }
            for (int u = 0; u < 64; u++) for (int v = 0; v < 64; v++) {
              int s = S(W, c, u, v);
              if (s > m) m = s;
            }
            if (m < lb[g] || (m == lb[g] && p > lk[g])) continue;
            while (S(W, c, at >> 6, at & 63) < m) at++;  /* first (u, v) attaining m */
            lb[g] = m, lk[g] = p + at;
          }
        }
      if (!pass) {
        #pragma omp critical
        for (int g = 0; g < 16; g++) {
          if (g < 2) cases[g] += lc[g];
          if (lb[g] > best[g] || (lb[g] == best[g] && lk[g] < key[g]))
            best[g] = lb[g], key[g] = lk[g];
        }
      }
    }
    if (pass) break;
    printf("%s: %ld cases with Z = 0, %ld with Z != 0\n", uZ ? "untwisted" : uE ? "untwist-E"
           : uJ ? "untwist-J" : "trace family", cases[0], cases[1]);
    for (int g = 0; g < 16; g++) {
      printf("%s c=%d max %d weight %d:", g < 8 ? "Z=0 " : "Z!=0", g % 8, best[g],
             96 - best[g] / 2);
      show(key[g]);
    }
  }
  return 0;
}
