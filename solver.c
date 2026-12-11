/*
 * solver.c - Starter for Cache Lab Bonus.
 * solve() is called once per mystery cache. See solver.h and README.md.
 */
#include "solver.h"

/*
 * all_resident - Are m distinct blocks that are `stride` bytes apart all
 *     still cached?  They fit iff the total capacity of the sets they map
 *     to is at least m, and then the second pass produces no miss for any
 *     replacement policy.
 */
static int all_resident(uint32_t stride, int m)
{
    int i;

    cache_flush();
    for (i = 0; i < m; i++)
        cache_load((uint32_t)i * stride);
    for (i = 0; i < m; i++)
        if (!cache_load((uint32_t)i * stride))
            return 0;
    return 1;
}

/* max_resident - Largest m for which all_resident() is true (monotonic). */
static int max_resident(uint32_t stride)
{
    int lo = 1, hi = 2, mid;

    if (!all_resident(stride, 1))
        return 0;
    while (hi <= 16384 && all_resident(stride, hi)) {
        lo = hi;
        hi *= 2;
    }
    if (hi > 16384)
        return lo;
    while (lo + 1 < hi) {
        mid = (lo + hi) / 2;
        if (all_resident(stride, mid))
            lo = mid;
        else
            hi = mid;
    }
    return lo;
}

/* detect_policy - LRU protects a touched line, FIFO evicts it, random mixes. */
static int detect_policy(int b, int s, int E)
{
    uint32_t stride = (uint32_t)1 << (b + s);
    const int trials = 100;
    int hits = 0, t, i;

    for (t = 0; t < trials; t++) {
        cache_flush();
        for (i = 0; i < E; i++)
            cache_load((uint32_t)i * stride);
        cache_load(0);
        cache_load((uint32_t)E * stride);
        if (cache_load(0))
            hits++;
    }
    if (hits == trials)
        return POLICY_LRU;
    if (hits == 0)
        return POLICY_FIFO;
    return POLICY_RANDOM;
}

void solve(void)
{
    int b = 0;
    int m[12];
    int k, s = 9, E;

    /* Load block 0. The first power-of-two offset that misses is its size. */
    cache_flush();
    cache_load(0);
    while (b < 31 && cache_load(1u << b))
        b++;

    /*
     * Blocks spaced 2^(b+k) bytes hit the same sets in a cycle of 2^(s-k)
     * sets (k < s), so they hold E * 2^(s-k) blocks; for k >= s they all
     * share one set and hold E blocks.  The threshold therefore halves
     * until k == s and then stays at E.
     */
    for (k = 1; k <= 10; k++)
        m[k] = max_resident((uint32_t)1 << (b + k));
    for (k = 1; k <= 9; k++) {
        if (m[k] == m[k + 1]) {
            s = k;
            break;
        }
    }
    E = m[s];

    int policy = (E > 1) ? detect_policy(b, s, E) : POLICY_LRU;

    /* A store miss followed by a load hit means the store allocated. */
    cache_flush();
    cache_store(0);
    int write_allocate = cache_load(0);

    report(b, s, E, policy, write_allocate);
}
