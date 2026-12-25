/* Exact minimum distance of a linear code over GF(q), q = 2, 3, 4, 5, 7, 8 or 9.
 *
 *   cc -O3 -march=native -fopenmp -o min_distance min_distance.c
 *   ./min_distance ../codes/GF3/120_8_73.json
 *
 * Reads a generator matrix in the .json format of ../codes, checks that its rows
 * are linearly independent, goes through every codeword up to scaling, and prints
 * [n, k, d] and the number of codewords of weight d. The exit status is 0 if d is
 * the distance given in the file, 1 if it is not, and 2 if the file cannot be read.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { MAXN = 256, TABLE = 8192 };

static int q, n, k, d;
static uint8_t G[MAXN][MAXN], add[9][9], mul[9][9];
static uint8_t table[TABLE][MAXN];

static void fail(const char *message) { fprintf(stderr, "%s\n", message); exit(2); }

/* Field elements are numbered as described in ../README.md. */
static void build_field(void)
{
    for (int a = 0; a < q; a++)
        for (int b = 0; b < q; b++) {
            if (q == 4 || q == 8) {                 /* polynomials over GF(2) */
                int degree = q == 4 ? 2 : 3, modulus = q == 4 ? 7 : 11, p = 0;
                for (int i = 0; i < degree; i++) if (b >> i & 1) p ^= a << i;
                for (int i = 2 * degree - 2; i >= degree; i--) if (p >> i & 1) p ^= modulus << (i - degree);
                add[a][b] = a ^ b;
                mul[a][b] = p;
            } else if (q == 9) {                    /* a0 + a1 i with i^2 = -1 */
                int a0 = a % 3, a1 = a / 3, b0 = b % 3, b1 = b / 3;
                add[a][b] = (a0 + b0) % 3 + 3 * ((a1 + b1) % 3);
                mul[a][b] = (a0 * b0 + 2 * a1 * b1) % 3 + 3 * ((a0 * b1 + a1 * b0) % 3);
            } else {
                add[a][b] = (a + b) % q;
                mul[a][b] = a * b % q;
            }
        }
}

static int read_int(const char *text, const char *key)
{
    const char *p = strstr(text, key);
    if (!p) fail("missing field");
    return atoi(p + strlen(key));
}

static void read_code(const char *path)
{
    static char text[1 << 20];
    FILE *f = fopen(path, "rb");
    if (!f) fail("cannot open file");
    text[fread(text, 1, sizeof text - 1, f)] = 0;
    fclose(f);
    q = read_int(text, "\"q\":"); n = read_int(text, "\"n\":");
    k = read_int(text, "\"k\":"); d = read_int(text, "\"d\":");
    if (q < 2 || q > 9 || q == 6 || n < 1 || n > MAXN || k < 1 || k > n) fail("unsupported parameters");
    char *p = strstr(text, "\"matrix\":");
    if (!p) fail("missing matrix");
    p += strlen("\"matrix\":");
    for (int i = 0; i < k * n; i++) {
        p += strspn(p, "[], \r\n");
        char *end;
        long x = strtol(p, &end, 10);
        if (end == p || x < 0 || x >= q) fail("bad matrix entry");
        G[i / n][i % n] = x;
        p = end;
    }
    p += strspn(p, "[], \r\n");
    if (*p != '}') fail("the matrix is not k by n");
}

/* row += c * other */
static void add_multiple(uint8_t *row, int c, const uint8_t *other)
{
    if (c) for (int j = 0; j < n; j++) row[j] = add[row[j]][mul[c][other[j]]];
}

static int matrix_rank(void)
{
    static uint8_t R[MAXN][MAXN], swap[MAXN];
    int rank = 0;
    memcpy(R, G, sizeof G);
    for (int column = 0; column < n && rank < k; column++) {
        int pivot = rank;
        while (pivot < k && !R[pivot][column]) pivot++;
        if (pivot == k) continue;
        memcpy(swap, R[pivot], MAXN); memcpy(R[pivot], R[rank], MAXN); memcpy(R[rank], swap, MAXN);
        for (int i = rank + 1; i < k; i++) {
            int c = 0;                              /* clears the entry below the pivot */
            while (add[R[i][column]][mul[c][R[rank][column]]]) c++;
            add_multiple(R[i], c, R[rank]);
        }
        rank++;
    }
    return rank;
}

int main(int argc, char **argv)
{
    if (argc != 2) fail("usage: min_distance CODE.json");
    read_code(argv[1]);
    build_field();
    if (matrix_rank() != k) { puts("the rows are linearly dependent"); return 1; }

    /* table = all combinations of the first t rows */
    int t = 0, size = 1;
    while (t < k && size * q <= TABLE) { size *= q; t++; }
    for (int a = 1; a < size; a++)
        for (int i = 0, x = a; i < t; i++, x /= q) add_multiple(table[a], x % q, G[i]);

    uint64_t count[MAXN + 1] = {0};                 /* one codeword from each set of multiples */
    for (int a = 1; a < size; a++) {
        int x = a, weight = 0;
        while (x >= q) x /= q;
        if (x != 1) continue;                       /* leading coefficient 1 */
        for (int j = 0; j < n; j++) weight += table[a][j] != 0;
        count[weight]++;
    }
    uint64_t outer = 1;
    for (int h = t; h < k; h++, outer *= q) {       /* row h has coefficient 1, later rows 0 */
        #pragma omp parallel for schedule(dynamic, 16) reduction(+ : count)
        for (uint64_t u = 0; u < outer; u++) {
            uint8_t word[MAXN];
            uint64_t x = u;
            memcpy(word, G[h], MAXN);
            for (int i = t; i < h; i++, x /= q) add_multiple(word, x % q, G[i]);
            for (int a = 0; a < size; a++) {        /* weight of word - table[a] */
                unsigned weight = 0;
                for (int j = 0; j < n; j++) weight += word[j] != table[a][j];
                count[weight]++;
            }
        }
    }

    int distance = 1;
    while (!count[distance]) distance++;
    printf("[%d, %d, %d] over GF(%d), %llu codewords of weight %d\n", n, k, distance, q,
           (unsigned long long)count[distance] * (q - 1), distance);
    return distance == d ? 0 : 1;
}
