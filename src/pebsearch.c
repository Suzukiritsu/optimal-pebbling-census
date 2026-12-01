/* pebsearch: exact optimal-pebbling decision by exhaustive search (prototype for timing).
 *
 * For each graph (graph6 on stdin) and t = ceil(n/2) - 1:
 *   enumerate every distribution D with |D| = t (branch and bound over vertices, pruned by the
 *   weight inequality sum_v D(v) 2^{-d(v,r)} >= 1 for every target r, which every solvable D
 *   satisfies), and decide solvability of each surviving D exactly by exhaustive search over
 *   pebbling configurations. Stops at the first solvable D ("below"), otherwise reports "tight"
 *   (no solvable D of size t exists) and then searches size ceil(n/2) the same way.
 * Output per graph: g6, verdict, size, D (as v:c list), and counters.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 32
static int n, deg[MAXN], adj[MAXN][MAXN], dist[MAXN][MAXN], diam;
static long long W[MAXN][MAXN]; /* W[r][v] = 2^(diam - d(v,r)) */
static int order[MAXN];
static long long sufmax[MAXN + 1][MAXN]; /* sufmax[i][r] = max_{j>=i} W[r][order[j]] */
static uint32_t FULL;

static int parse_g6(const char *s) {
    n = s[0] - 63;
    if (n < 1 || n > MAXN) return 0;
    for (int i = 0; i < n; i++) deg[i] = 0;
    int k = 0, p = 1, bit = 5;
    for (int j = 1; j < n; j++)
        for (int i = 0; i < j; i++) {
            int x = (s[p] - 63) >> bit & 1;
            if (--bit < 0) { bit = 5; p++; }
            if (x) { adj[i][deg[i]++] = j; adj[j][deg[j]++] = i; }
            k++;
        }
    return 1;
}

static void compute_dist(void) {
    int q[MAXN];
    diam = 0;
    for (int s = 0; s < n; s++) {
        for (int v = 0; v < n; v++) dist[s][v] = -1;
        dist[s][s] = 0; int h = 0, tl = 0; q[tl++] = s;
        while (h < tl) { int u = q[h++]; for (int k = 0; k < deg[u]; k++) { int w = adj[u][k]; if (dist[s][w] < 0) { dist[s][w] = dist[s][u] + 1; q[tl++] = w; } } }
        for (int v = 0; v < n; v++) if (dist[s][v] > diam) diam = dist[s][v];
    }
    for (int r = 0; r < n; r++) for (int v = 0; v < n; v++) W[r][v] = 1LL << (diam - dist[r][v]);
}

/* ---------------- exact reachability by DFS over configurations, hashed */
typedef struct { unsigned __int128 key; } Ent;
#define HBITS 20
static unsigned __int128 *htab; static uint8_t *hused; static int hcap = 1 << HBITS; static int hcount;
static unsigned __int128 stackbuf[1 << 20];

static inline unsigned __int128 pack(const uint8_t *c) { unsigned __int128 k = 0; for (int v = n - 1; v >= 0; v--) k = (k << 4) | c[v]; return k; }
static inline void unpack(unsigned __int128 k, uint8_t *c) { for (int v = 0; v < n; v++) { c[v] = k & 15; k >>= 4; } }
static inline uint64_t hh(unsigned __int128 k) { uint64_t a = (uint64_t)k, b = (uint64_t)(k >> 64); uint64_t x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL; return x ^ (x >> 29); }
static int *touched; static int ntouched;
static int hinsert(unsigned __int128 k) {
    uint64_t i = hh(k) & (hcap - 1);
    while (hused[i]) { if (htab[i] == k) return 0; i = (i + 1) & (hcap - 1); }
    hused[i] = 1; htab[i] = k; touched[ntouched++] = (int)i; hcount++;
    return 1;
}
static void hclear(void) { for (int i = 0; i < ntouched; i++) hused[touched[i]] = 0; ntouched = 0; hcount = 0; }

static long long nreach_calls, nstates;
static uint32_t reach_mask(const uint8_t *D) {
    uint32_t mask = 0; int sp = 0;
    for (int v = 0; v < n; v++) if (D[v]) mask |= 1u << v;
    unsigned __int128 k0 = pack(D);
    hinsert(k0); stackbuf[sp++] = k0;
    uint8_t c[MAXN];
    nreach_calls++;
    while (sp > 0 && mask != FULL) {
        unpack(stackbuf[--sp], c);
        nstates++;
        for (int u = 0; u < n; u++) if (c[u] >= 2) {
            for (int k = 0; k < deg[u]; k++) {
                int w = adj[u][k];
                if (c[w] >= 15) continue;
                c[u] -= 2; c[w] += 1;
                mask |= 1u << w;
                unsigned __int128 kk = pack(c);
                if (hinsert(kk)) { if (sp < (1 << 20)) stackbuf[sp++] = kk; else { fprintf(stderr, "stack overflow\n"); exit(2); } }
                c[u] += 2; c[w] -= 1;
            }
        }
        if (hcount > (hcap >> 1)) { fprintf(stderr, "hash full\n"); exit(2); }
    }
    hclear();
    return mask;
}

/* ---------------- branch and bound over distributions */
static uint8_t Dcur[MAXN], Dbest[MAXN];
static long long wsum[MAXN];
static long long nleaves, nweight_ok;
static int found;

static int rec(int i, int rem) {
    if (found) return 1;
    if (rem == 0) {
        nleaves++;
        uint8_t D[MAXN]; for (int v = 0; v < n; v++) D[v] = 0;
        for (int j = 0; j < i; j++) D[order[j]] = Dcur[j];
        for (int r = 0; r < n; r++) if (wsum[r] < (1LL << diam)) return 0;
        nweight_ok++;
        if (reach_mask(D) == FULL) { memcpy(Dbest, D, n); found = 1; return 1; }
        return 0;
    }
    if (i == n) return 0;
    /* prune: every target must still be able to reach weight 2^diam */
    for (int r = 0; r < n; r++) if (wsum[r] + rem * sufmax[i][r] < (1LL << diam)) return 0;
    int v = order[i];
    for (int c = rem; c >= 0; c--) {
        Dcur[i] = c;
        for (int r = 0; r < n; r++) wsum[r] += c * W[r][v];
        int res = rec(i + 1, rem - c);
        for (int r = 0; r < n; r++) wsum[r] -= c * W[r][v];
        if (res) return 1;
    }
    Dcur[i] = 0;
    return 0;
}

static int decide(int t) {
    found = 0;
    for (int r = 0; r < n; r++) wsum[r] = 0;
    rec(0, t);
    return found;
}

int main(int argc, char **argv) {
    htab = malloc(sizeof(unsigned __int128) * hcap); hused = calloc(hcap, 1); touched = malloc(sizeof(int) * hcap);
    char line[256];
    while (fgets(line, sizeof line, stdin)) {
        line[strcspn(line, "\r\n")] = 0;
        if (!line[0] || !parse_g6(line)) continue;
        FULL = (n == 32) ? 0xFFFFFFFFu : ((1u << n) - 1);
        compute_dist();
        /* BFS order from vertex 0 */
        { int seen[MAXN] = {0}, h = 0, tl = 0; order[tl++] = 0; seen[0] = 1;
          while (h < tl) { int u = order[h++]; for (int k = 0; k < deg[u]; k++) { int w = adj[u][k]; if (!seen[w]) { seen[w] = 1; order[tl++] = w; } } } }
        for (int r = 0; r < n; r++) { sufmax[n][r] = 0; for (int i = n - 1; i >= 0; i--) { long long x = W[r][order[i]]; sufmax[i][r] = x > sufmax[i + 1][r] ? x : sufmax[i + 1][r]; } }
        int h = (n + 1) / 2;
        if (h > 15) { fprintf(stderr, "t too large for 4-bit packing\n"); exit(3); }
        clock_t c0 = clock();
        nleaves = nweight_ok = nreach_calls = nstates = 0;
        const char *verdict; int size;
        if (decide(h - 1)) { verdict = "below"; size = h - 1; }
        else if (decide(h)) { verdict = "tight"; size = h; }
        else { verdict = "EXCEEDS"; size = h; }
        double secs = (double)(clock() - c0) / CLOCKS_PER_SEC;
        printf("%s\t%s\t%d\t", line, verdict, size);
        if (found) { int first = 1; for (int v = 0; v < n; v++) if (Dbest[v]) { printf("%s%d:%d", first ? "" : ",", v, Dbest[v]); first = 0; } }
        else printf("-");
        printf("\tleaves=%lld wok=%lld states=%lld %.3fs\n", nleaves, nweight_ok, nstates, secs);
        fflush(stdout);
    }
    return 0;
}
