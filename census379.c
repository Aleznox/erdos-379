// Erdős #379 census: S(n) = min_{0<k<n} max_p v_p(C(n,k)), for 2<=n<=N.
// S(n) <= max prime exponent of n (k=1).  For t>=1, S(n)>t iff every
// 1<=k<=n/2 has some prime p with v_p(C(n,k))>=t+1; then p^(t+1)<=n
// (standard bound p^{v_p(C(n,k))}<=n).  v_2, v_3, v_5 via digit sums
// (Kummer), other primes via Legendre.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static int N;
static uint8_t *maxexp_, *s3, *s5, *popc;
static int *primes, nprimes;

static int vp_legendre(int n, int k, int p, int need) {
    int v = 0;
    long q = p;
    while (q <= n) {
        v += n / q - k / q - (n - k) / q;
        if (v >= need) return v;
        if (q > n / p) break;
        q *= p;
    }
    return v;
}

// return 1 if exists k with max_p v_p(C(n,k)) <= t  (i.e. S(n)<=t)
static int exists_witness(int n, int t) {
    int need = t + 1;
    // largest p with p^need <= n
    int pmax = 2;
    while (1) {
        long pw = 1; int ok = 1;
        for (int i = 0; i < need; i++) { pw *= (pmax + 1); if (pw > n) { ok = 0; break; } }
        if (!ok) break;
        pmax++;
    }
    for (int k = 1; k <= n / 2; k++) {
        int nk = n - k;
        if (popc[k] + popc[nk] - popc[n] >= need) continue;          // v2
        if (pmax >= 3 && s3[k] + s3[nk] - s3[n] >= 2 * need) continue; // v3
        if (pmax >= 5 && s5[k] + s5[nk] - s5[n] >= 4 * need) continue; // v5
        int covered = 0;
        for (int i = 3; i < nprimes && primes[i] <= pmax; i++) {
            if (vp_legendre(n, k, primes[i], need) >= need) { covered = 1; break; }
        }
        if (!covered) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    N = argc > 1 ? atoi(argv[1]) : 200000;
    primes = malloc((N + 1) * sizeof(int));
    maxexp_ = calloc(N + 1, 1); s3 = malloc(N + 1); s5 = malloc(N + 1); popc = malloc(N + 1);
    uint8_t *comp = calloc(N + 1, 1);
    for (int i = 2; i <= N; i++) if (!comp[i]) {
        primes[nprimes++] = i;
        if ((long)i * i <= N) for (long j = (long)i * i; j <= N; j += i) comp[j] = 1;
    }
    memset(maxexp_, 0, N + 1);
    for (int i = 0; i < nprimes; i++) {
        int p = primes[i]; int e = 0;
        for (long q = p; q <= N; q *= p) {
            e++;
            for (long m = q; m <= N; m += q) if (maxexp_[m] < e) maxexp_[m] = e;
            if (q > N / p) break;
        }
    }
    for (int i = 0; i <= N; i++) {
        popc[i] = __builtin_popcount(i);
        int x = i, a = 0; while (x) { a += x % 3; x /= 3; } s3[i] = a;
        x = i; a = 0; while (x) { a += x % 5; x /= 5; } s5[i] = a;
    }
    uint8_t *S = malloc(N + 1);
    #pragma omp parallel for schedule(dynamic, 256)
    for (int n = 2; n <= N; n++) {
        int E = maxexp_[n];
        if (E <= 1) { S[n] = 1; continue; }
        int s = E;
        for (int t = 1; t < E; t++) if (exists_witness(n, t)) { s = t; break; }
        S[n] = s;
    }
    long counts[16] = {0};
    int first[16]; for (int i = 0; i < 16; i++) first[i] = -1;
    /* Standard 64-bit FNV-1a offset basis 14695981039346656037
       (0xcbf29ce484222325); prime 1099511628211 (0x100000001b3). */
    uint64_t h = 14695981039346656037ULL;
    for (int n = 2; n <= N; n++) {
        counts[S[n]]++;
        if (first[S[n]] < 0) first[S[n]] = n;
        h ^= S[n]; h *= 1099511628211ULL;
    }
    printf("N=%d\n", N);
    for (int s = 1; s < 16; s++) if (counts[s])
        printf("S=%d count=%ld first=%d\n", s, counts[s], first[s]);
    printf("fnv1a=%016llx\n", (unsigned long long)h);
    for (int s = 3; s < 16; s++) if (counts[s] && counts[s] <= 200) {
        printf("S=%d list:", s);
        for (int n = 2; n <= N; n++) if (S[n] == s) printf(" %d", n);
        printf("\n");
    }
    // checkpoints
    for (int cp = 10000; cp <= N; cp *= 10) {
        long c[16] = {0};
        for (int n = 2; n <= cp; n++) c[S[n]]++;
        printf("checkpoint %d:", cp);
        for (int s = 1; s < 8; s++) if (c[s]) printf(" S%d=%ld", s, c[s]);
        printf("\n");
        if (cp > N / 10) break;
    }
    if (argc > 2 && !strcmp(argv[2], "--dump")) {
        FILE *f = fopen("s_table.bin", "wb"); fwrite(S + 2, 1, N - 1, f); fclose(f);
    }
    return 0;
}
