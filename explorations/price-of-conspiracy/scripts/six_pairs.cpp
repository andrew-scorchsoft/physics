// Second, separate check of the exact classical value of the field square at q = 8 (six pairs). Usage: six_pairs TARGET
// Written after referee-3/exact8.cpp but sharing none of it. It uses only: (1) the rows can be moved by PGL(2,8), which is
// 3-transitive, so the three rows with most wins are rows 0,1,2,
// and the maps that keep that set move row 3 to every other row (checked in main), so the fourth best is row 3; (2) shifting alpha_u by M u and beta_w by M^T w changes
// nothing, so alpha = 0 on rows 0 and 1. The other rows are tried in every order, best first. If a strategy wins TARGET,
// its best j rows win at least TARGET*j/9, and no choice of beta can do worse than that on those rows alone.
// alphas are searched, and each column keeps the count of satisfied rows for all 64 betas.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
int lg[8], ex[14], rt[8]; int mul(int a, int b) { return a && b ? ex[lg[a]+lg[b]] : 0; }
typedef unsigned char V __attribute__((vector_size(64)));
int P[9][2]; V line[9][9][64]; // line[u][w][alpha][beta] = 1 if they win
struct St { V c[9]; };
int T, best = 0; long nodes[10];
int need(int j) { return (T*j+8)/9; }
void go(int j, const St &s, unsigned used) {
    if (j == 9) return;
    for (int u = (j < 4 ? j : 4); u < (j < 4 ? j+1 : 9); u++) if (!(used >> u & 1))
        for (int a = 0; a < (j < 2 ? 1 : 64); a++) {
            St t; int sum = 0;
            for (int w = 0; w < 9; w++) {
                t.c[w] = s.c[w]+line[u][w][a];
                unsigned char m = 0; const unsigned char *q = (const unsigned char *)&t.c[w]; for (int b = 0; b < 64; b++) m = q[b] > m ? q[b] : m;
                sum += m;
            }
            if (sum < need(j+1)) continue;
            #pragma omp atomic
            nodes[j+1]++;
            if (j+1 == 9) {
                #pragma omp critical
                if (sum > best) best = sum;
            }
            if (j == 3) {
                #pragma omp task firstprivate(t)
                go(j+1, t, used | 1u << u);
            } else go(j+1, t, used | 1u << u);
        }
}
int main(int n, char **v) {
    T = atoi(v[1]); int x = 1; for (int i = 0; i < 7; i++) { ex[i] = ex[i+7] = x; lg[x] = i; x <<= 1; if (x & 8) x ^= 13; } // x^3+x^2+1, the other polynomial
    for (int a = 0; a < 8; a++) rt[mul(a, a)] = a;
    P[0][0] = 0; P[0][1] = 1; for (int i = 0; i < 8; i++) { P[i+1][0] = 1; P[i+1][1] = i; }
    for (int u = 0; u < 9; u++) for (int w = 0; w < 9; w++) for (int a = 0; a < 64; a++) {
        int k = 0, r = rt[mul(mul(P[u][0], P[u][1]), mul(P[w][0], P[w][1]))] ^ mul(a & 7, P[w][0]) ^ mul(a >> 3, P[w][1]);
        for (int b = 0; b < 64; b++) if ((mul(b & 7, P[u][0]) ^ mul(b >> 3, P[u][1])) == r) line[u][w][a][b] = 1, k++;
        if (k != 8) return 1;
    }
    int seen = 0; auto id = [&](int a, int b) { if (!a) return 0; int i = 0; while (mul(a, i) != b) i++; return i+1; };
    for (int a = 0; a < 8; a++) for (int b = 0; b < 8; b++) for (int c = 0; c < 8; c++) for (int d = 0; d < 8; d++) if (mul(a, d) != mul(b, c)) {
        auto f = [&](int i) { return id(mul(a, P[i][0])^mul(b, P[i][1]), mul(c, P[i][0])^mul(d, P[i][1])); };
        if (f(0) < 3 && f(1) < 3 && f(2) < 3) seen |= 1 << f(3); }
    if (seen != 0x1f8) { puts("row 3 can't be moved to every other row"); return 1; }
    St z; memset(&z, 0, sizeof z);
    #pragma omp parallel
    #pragma omp single
    go(0, z, 0);
    printf("target %d of 81: %s (best %d). Nodes at each depth:", T, best >= T ? "reached" : "impossible", best); for (int j = 1; j < 10; j++) printf(" %ld", nodes[j]); puts("");
}
