/*
 * High-speed incremental search engine for Erdos #643 (t = 3).
 *
 * Implements four distinct heuristic search algorithms over 3-uniform
 * hypergraphs on [n] (6 <= n <= 20) avoiding two distinct disjoint pairs
 * of triples with the same 6-element union:
 *   1. run_tabu_breakout : Fixed-size conflict-directed Tabu Search with
 *                          dynamic 6-set Breakout (PAWS) weights and 2-swap escapes.
 *   2. run_fixed_sa      : Fixed-size focused Simulated Annealing with reheating.
 *   3. run_ruin_recreate : Variable-size strictly-avoiding Iterated Local Search
 *                          with 1-for-1 plateau walks, 1-for-2 ejection improvements,
 *                          multi-strategy greedy recreate, and structured ruin.
 *   4. run_var_sa        : Variable-size soft-penalty Simulated Annealing with
 *                          strategic oscillation and greedy conflict repair.
 *
 * All incremental violation updates use a flat L2-resident bitmask count array
 * of size 2^n (at most 512 KB for n <= 19).
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAX_N 20
#define MAX_TRIPLES 1140  /* C(20, 3) */
#define MAX_VIOL_LIST 65536

/* 10 complementary partitions of 6 sorted vertex indices {0..5} into two triples. */
static const uint8_t PART10[10][6] = {
    {0, 1, 2,  3, 4, 5},
    {0, 1, 3,  2, 4, 5},
    {0, 1, 4,  2, 3, 5},
    {0, 1, 5,  2, 3, 4},
    {0, 2, 3,  1, 4, 5},
    {0, 2, 4,  1, 3, 5},
    {0, 2, 5,  1, 3, 4},
    {0, 3, 4,  1, 2, 5},
    {0, 3, 5,  1, 2, 4},
    {0, 4, 5,  1, 2, 3}
};

/* Fast xoshiro256** PRNG */
typedef struct {
    uint64_t s[4];
} Rng;

static inline uint64_t rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(Rng *r, uint64_t seed) {
    uint64_t x = seed ^ 0x6a09e667f3bcc909ULL;
    for (int i = 0; i < 4; i++) {
        r->s[i] = splitmix64(&x);
    }
}

static inline uint64_t rng_next(Rng *r) {
    const uint64_t result = rotl64(r->s[1] * 5, 7) * 9;
    const uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl64(r->s[3], 45);
    return result;
}

static inline uint32_t rng_int(Rng *r, uint32_t bound) {
    return (uint32_t)(rng_next(r) % bound);
}

static inline double rng_double(Rng *r) {
    return (double)(rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

static double wall_time(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

typedef struct {
    int n;
    int N;                          /* C(n, 3) */
    int m;                          /* current |F| */
    int quad_mode;                  /* 0 = linear excess, 1 = quadratic C(c,2) */
    int max_deg_cap;                /* max allowed vertex degree (<= C(n-1,2)) */

    uint32_t mask[MAX_TRIPLES];
    uint8_t v0[MAX_TRIPLES];
    uint8_t v1[MAX_TRIPLES];
    uint8_t v2[MAX_TRIPLES];
    int16_t triple_id[MAX_N][MAX_N][MAX_N];

    /* Current family F */
    uint16_t F[MAX_TRIPLES];
    uint32_t F_mask[MAX_TRIPLES];
    int16_t pos_in_F[MAX_TRIPLES];  /* -1 if not in F, else index in F */
    uint16_t deg[MAX_N];
    uint16_t pair_deg[MAX_N][MAX_N]; /* codegree of pairs in F */

    /* Flat union arrays of size (1 << n) */
    uint32_t table_size;
    uint8_t *cnt;                   /* count of disjoint pairs in F with union u */
    uint16_t *weight;               /* breakout weight of 6-set u (default 1) */
    int32_t *viol_pos;              /* index in viol_list, or -1 */
    uint32_t *viol_list;            /* currently violated 6-sets (cnt[u] >= 2) */
    int n_viol;

    int64_t V;                      /* unweighted violations */
    int64_t Ew;                     /* weighted violation energy */
} State;

static int state_init(State *st, int n, int quad_mode, int max_deg_cap) {
    memset(st, 0, sizeof(State));
    st->n = n;
    st->quad_mode = quad_mode;
    st->max_deg_cap = max_deg_cap;
    for (int i = 0; i < MAX_N; i++)
        for (int j = 0; j < MAX_N; j++)
            for (int k = 0; k < MAX_N; k++)
                st->triple_id[i][j][k] = -1;

    int idx = 0;
    for (int a = 0; a < n; a++) {
        for (int b = a + 1; b < n; b++) {
            for (int c = b + 1; c < n; c++) {
                st->v0[idx] = (uint8_t)a;
                st->v1[idx] = (uint8_t)b;
                st->v2[idx] = (uint8_t)c;
                st->mask[idx] = (1u << a) | (1u << b) | (1u << c);
                st->triple_id[a][b][c] = (int16_t)idx;
                st->pos_in_F[idx] = -1;
                idx++;
            }
        }
    }
    st->N = idx;
    st->table_size = 1u << n;

    st->cnt = (uint8_t *)calloc(st->table_size, sizeof(uint8_t));
    st->weight = (uint16_t *)malloc(st->table_size * sizeof(uint16_t));
    st->viol_pos = (int32_t *)malloc(st->table_size * sizeof(int32_t));
    st->viol_list = (uint32_t *)malloc(MAX_VIOL_LIST * sizeof(uint32_t));
    if (!st->cnt || !st->weight || !st->viol_pos || !st->viol_list) {
        free(st->cnt);
        free(st->weight);
        free(st->viol_pos);
        free(st->viol_list);
        return -1;
    }
    for (uint32_t u = 0; u < st->table_size; u++) {
        st->weight[u] = 1;
        st->viol_pos[u] = -1;
    }
    return 0;
}

static void state_free(State *st) {
    free(st->cnt);
    free(st->weight);
    free(st->viol_pos);
    free(st->viol_list);
}

static void state_clear(State *st) {
    st->m = 0;
    st->V = 0;
    st->Ew = 0;
    st->n_viol = 0;
    for (int i = 0; i < st->N; i++) st->pos_in_F[i] = -1;
    memset(st->deg, 0, sizeof(st->deg));
    memset(st->pair_deg, 0, sizeof(st->pair_deg));
    memset(st->cnt, 0, st->table_size * sizeof(uint8_t));
    for (uint32_t u = 0; u < st->table_size; u++) {
        st->viol_pos[u] = -1;
    }
}

static void state_reset_weights(State *st) {
    for (uint32_t u = 0; u < st->table_size; u++) {
        st->weight[u] = 1;
    }
    st->Ew = st->V;
}

static inline int can_add_deg(const State *st, int e) {
    int cap = st->max_deg_cap;
    return (st->deg[st->v0[e]] < cap &&
            st->deg[st->v1[e]] < cap &&
            st->deg[st->v2[e]] < cap);
}

static void add_edge(State *st, int e) {
    uint32_t me = st->mask[e];
    const uint32_t *Fm = st->F_mask;
    uint8_t *cnt = st->cnt;
    const uint16_t *w = st->weight;
    int m = st->m;
    int quad = st->quad_mode;

    for (int i = 0; i < m; i++) {
        uint32_t mf = Fm[i];
        if ((me & mf) == 0) {
            uint32_t u = me | mf;
            uint8_t c = cnt[u]++;
            if (c >= 1) {
                int dv = quad ? (int)c : 1;
                st->V += dv;
                st->Ew += (int64_t)w[u] * dv;
                if (c == 1 && st->n_viol < MAX_VIOL_LIST) {
                    st->viol_pos[u] = st->n_viol;
                    st->viol_list[st->n_viol++] = u;
                }
            }
        }
    }
    st->pos_in_F[e] = (int16_t)m;
    st->F[m] = (uint16_t)e;
    st->F_mask[m] = me;
    st->m = m + 1;

    int a = st->v0[e], b = st->v1[e], c = st->v2[e];
    st->deg[a]++;
    st->deg[b]++;
    st->deg[c]++;
    st->pair_deg[a][b]++; st->pair_deg[b][a]++;
    st->pair_deg[a][c]++; st->pair_deg[c][a]++;
    st->pair_deg[b][c]++; st->pair_deg[c][b]++;
}

static void rem_edge(State *st, int e) {
    int pos = st->pos_in_F[e];
    int last_idx = --st->m;
    uint16_t last_e = st->F[last_idx];
    st->F[pos] = last_e;
    st->F_mask[pos] = st->F_mask[last_idx];
    st->pos_in_F[last_e] = (int16_t)pos;
    st->pos_in_F[e] = -1;

    int a = st->v0[e], b = st->v1[e], c = st->v2[e];
    st->deg[a]--;
    st->deg[b]--;
    st->deg[c]--;
    st->pair_deg[a][b]--; st->pair_deg[b][a]--;
    st->pair_deg[a][c]--; st->pair_deg[c][a]--;
    st->pair_deg[b][c]--; st->pair_deg[c][b]--;

    uint32_t me = st->mask[e];
    const uint32_t *Fm = st->F_mask;
    uint8_t *cnt = st->cnt;
    const uint16_t *w = st->weight;
    int m = st->m;
    int quad = st->quad_mode;

    for (int i = 0; i < m; i++) {
        uint32_t mf = Fm[i];
        if ((me & mf) == 0) {
            uint32_t u = me | mf;
            uint8_t cc = --cnt[u];
            if (cc >= 1) {
                int dv = quad ? (int)cc : 1;
                st->V -= dv;
                st->Ew -= (int64_t)w[u] * dv;
                if (cc == 1) {
                    int vp = st->viol_pos[u];
                    if (vp >= 0) {
                        uint32_t vlast = st->viol_list[--st->n_viol];
                        st->viol_list[vp] = vlast;
                        st->viol_pos[vlast] = vp;
                        st->viol_pos[u] = -1;
                    }
                }
            }
        }
    }
}

static inline void eval_add(const State *st, int e, int *out_dv, int64_t *out_dew) {
    uint32_t me = st->mask[e];
    const uint32_t *Fm = st->F_mask;
    const uint8_t *cnt = st->cnt;
    const uint16_t *w = st->weight;
    int m = st->m;
    int dv = 0;
    int64_t dew = 0;

    if (!st->quad_mode) {
        for (int i = 0; i < m; i++) {
            uint32_t mf = Fm[i];
            if ((me & mf) == 0) {
                uint32_t u = me | mf;
                if (cnt[u] >= 1) {
                    dv += 1;
                    dew += w[u];
                }
            }
        }
    } else {
        for (int i = 0; i < m; i++) {
            uint32_t mf = Fm[i];
            if ((me & mf) == 0) {
                uint32_t u = me | mf;
                uint8_t c = cnt[u];
                if (c >= 1) {
                    dv += c;
                    dew += (int64_t)w[u] * c;
                }
            }
        }
    }
    *out_dv = dv;
    *out_dew = dew;
}

static inline int eval_add_conflicts_strict(const State *st, int e) {
    /* When V == 0, counts how many 6-sets would become violated by adding e. */
    uint32_t me = st->mask[e];
    const uint32_t *Fm = st->F_mask;
    const uint8_t *cnt = st->cnt;
    int m = st->m;
    int c = 0;
    for (int i = 0; i < m; i++) {
        uint32_t mf = Fm[i];
        if ((me & mf) == 0) {
            c += (cnt[me | mf] >= 1);
        }
    }
    return c;
}

/* Count conflicts and also return the single conflicting (f, u) if conflicts == 1. */
static inline int eval_add_conflicts_detail(const State *st, int e, int *out_f, uint32_t *out_u) {
    uint32_t me = st->mask[e];
    const uint32_t *Fm = st->F_mask;
    const uint8_t *cnt = st->cnt;
    int m = st->m;
    int c = 0;
    int last_f = -1;
    uint32_t last_u = 0;
    for (int i = 0; i < m; i++) {
        uint32_t mf = Fm[i];
        if ((me & mf) == 0) {
            uint32_t u = me | mf;
            if (cnt[u] >= 1) {
                c++;
                last_f = st->F[i];
                last_u = u;
                if (c > 1) return c;
            }
        }
    }
    *out_f = last_f;
    *out_u = last_u;
    return c;
}

/* Independent exact verification of current F: returns 0 if avoiding, >0 otherwise. */
static int verify_exact(const State *st) {
    uint8_t *chk = (uint8_t *)calloc(st->table_size, sizeof(uint8_t));
    if (!chk) return -1;
    int bad = 0;
    for (int i = 0; i < st->m; i++) {
        uint32_t m1 = st->F_mask[i];
        for (int j = i + 1; j < st->m; j++) {
            uint32_t m2 = st->F_mask[j];
            if ((m1 & m2) == 0) {
                uint32_t u = m1 | m2;
                if (chk[u] >= 1) bad++;
                chk[u]++;
            }
        }
    }
    free(chk);
    return bad;
}

/* Collect unique edges in F that participate in at least one currently violated 6-set. */
static int collect_violating_edges(const State *st, uint16_t *out_edges, uint8_t *seen_stamp,
                                   uint8_t stamp, int max_unions, Rng *rng) {
    int n_out = 0;
    int nv = st->n_viol;
    if (nv == 0) return 0;

    int limit = (nv <= max_unions) ? nv : max_unions;
    for (int idx = 0; idx < limit; idx++) {
        uint32_t u = (nv <= max_unions) ? st->viol_list[idx]
                                        : st->viol_list[rng_int(rng, (uint32_t)nv)];
        uint8_t v[6];
        uint32_t tmp = u;
        for (int b = 0; b < 6; b++) {
            int bit = __builtin_ctz(tmp);
            v[b] = (uint8_t)bit;
            tmp &= tmp - 1;
        }
        for (int p = 0; p < 10; p++) {
            const uint8_t *pt = PART10[p];
            int e1 = st->triple_id[v[pt[0]]][v[pt[1]]][v[pt[2]]];
            int e2 = st->triple_id[v[pt[3]]][v[pt[4]]][v[pt[5]]];
            if (st->pos_in_F[e1] >= 0 && st->pos_in_F[e2] >= 0) {
                if (seen_stamp[e1] != stamp) {
                    seen_stamp[e1] = stamp;
                    out_edges[n_out++] = (uint16_t)e1;
                }
                if (seen_stamp[e2] != stamp) {
                    seen_stamp[e2] = stamp;
                    out_edges[n_out++] = (uint16_t)e2;
                }
            }
        }
    }
    return n_out;
}

/* Given a 6-set u with cnt[u] == 1, find the unique pair {c, d} in F with c | d == u. */
static int find_unique_pair_in_F(const State *st, uint32_t u, int *out_c, int *out_d) {
    uint8_t v[6];
    uint32_t tmp = u;
    for (int b = 0; b < 6; b++) {
        int bit = __builtin_ctz(tmp);
        v[b] = (uint8_t)bit;
        tmp &= tmp - 1;
    }
    for (int p = 0; p < 10; p++) {
        const uint8_t *pt = PART10[p];
        int e1 = st->triple_id[v[pt[0]]][v[pt[1]]][v[pt[2]]];
        int e2 = st->triple_id[v[pt[3]]][v[pt[4]]][v[pt[5]]];
        if (st->pos_in_F[e1] >= 0 && st->pos_in_F[e2] >= 0) {
            *out_c = e1;
            *out_d = e2;
            return 1;
        }
    }
    return 0;
}

/* Greedy repair: remove edges involved in violations until V == 0. */
static void greedy_repair(State *st, Rng *rng) {
    uint16_t ve[MAX_TRIPLES];
    uint8_t seen[MAX_TRIPLES];
    memset(seen, 0, sizeof(seen));
    uint8_t stamp = 1;

    while (st->V > 0) {
        stamp++;
        if (stamp == 0) {
            memset(seen, 0, sizeof(seen));
            stamp = 1;
        }
        int nve = collect_violating_edges(st, ve, seen, stamp, 64, rng);
        if (nve == 0) {
            /* Fallback: pick random edge in F */
            rem_edge(st, st->F[rng_int(rng, (uint32_t)st->m)]);
            continue;
        }
        /* Sample up to 24 violating edges and remove the one reducing V the most */
        int best_r = ve[0];
        int64_t best_v = st->V + 1;
        int trials = (nve <= 24) ? nve : 24;
        for (int t = 0; t < trials; t++) {
            int r = (nve <= 24) ? ve[t] : ve[rng_int(rng, (uint32_t)nve)];
            rem_edge(st, r);
            int64_t v_after = st->V;
            add_edge(st, r);
            if (v_after < best_v || (v_after == best_v && (rng_next(rng) & 1))) {
                best_v = v_after;
                best_r = r;
            }
        }
        rem_edge(st, best_r);
    }
}

/* Load an initial family of edges (indices) into State, trimming or filling if needed. */
static void load_initial_family(State *st, const int *init_edges, int init_len,
                                int target_m, Rng *rng) {
    state_clear(st);
    for (int i = 0; i < init_len; i++) {
        int e = init_edges[i];
        if (e >= 0 && e < st->N && st->pos_in_F[e] < 0) {
            if (target_m > 0 && st->m >= target_m) break;
            if (can_add_deg(st, e)) {
                add_edge(st, e);
            }
        }
    }
    if (target_m > 0) {
        /* Fill up to target_m with minimum-conflict valid edges */
        while (st->m < target_m) {
            int best_e = -1;
            int best_dv = 1000000000;
            int n_ties = 0;
            for (int e = 0; e < st->N; e++) {
                if (st->pos_in_F[e] >= 0) continue;
                if (!can_add_deg(st, e)) continue;
                int dv;
                int64_t dew;
                eval_add(st, e, &dv, &dew);
                if (dv < best_dv) {
                    best_dv = dv;
                    best_e = e;
                    n_ties = 1;
                } else if (dv == best_dv) {
                    n_ties++;
                    if (rng_int(rng, (uint32_t)n_ties) == 0) best_e = e;
                }
            }
            if (best_e < 0) break;
            add_edge(st, best_e);
        }
    }
}

/* =========================================================================
 * ALGORITHM 1A: Fixed-size Conflict-Directed Tabu + Breakout (PAWS) + 2-Swap
 * ========================================================================= */
typedef struct {
    int best_V;
    int best_m;
    int64_t steps;
    double elapsed_s;
    int breakouts;
    int verified_ok;
} SearchResult;

void run_tabu_breakout(
    int n,
    int target_m,
    int max_deg_cap,
    int quad_mode,
    const int *init_edges,
    int init_len,
    int64_t max_steps,
    double time_limit_s,
    int tenure_min,
    int tenure_max,
    int stag_breakout,
    int stag_2swap,
    int cand_r_limit,
    int cand_a_limit,
    uint64_t seed,
    int *out_best_edges,
    SearchResult *out_res
) {
    double t0 = wall_time();
    Rng rng;
    rng_seed(&rng, seed);

    State st;
    if (state_init(&st, n, quad_mode, max_deg_cap) != 0) {
        memset(out_res, 0, sizeof(SearchResult));
        out_res->best_V = -1;
        return;
    }

    load_initial_family(&st, init_edges, init_len, target_m, &rng);

    int64_t best_V = st.V;
    int best_m = st.m;
    for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];

    int64_t *tabu_add = (int64_t *)calloc((size_t)st.N, sizeof(int64_t));
    int64_t *tabu_rem = (int64_t *)calloc((size_t)st.N, sizeof(int64_t));
    uint16_t ve[MAX_TRIPLES];
    uint8_t seen[MAX_TRIPLES];
    memset(seen, 0, sizeof(seen));
    uint8_t stamp = 1;

    /* List of non-edges for fast sampling */
    int non_edges[MAX_TRIPLES];
    int64_t step = 0;
    int64_t no_improve_ew = 0;
    int64_t no_improve_v = 0;
    int breakouts = 0;
    int64_t best_ew_since_breakout = st.Ew;

    if (best_V == 0) goto done;

    for (step = 1; step <= max_steps; step++) {
        if ((step & 2047) == 0 && (wall_time() - t0) >= time_limit_s) break;

        stamp++;
        if (stamp == 0) {
            memset(seen, 0, sizeof(seen));
            stamp = 1;
        }

        int nve = collect_violating_edges(&st, ve, seen, stamp, 64, &rng);
        if (nve == 0) {
            /* Should imply V == 0 */
            if (st.V == 0) {
                best_V = 0;
                best_m = st.m;
                for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                break;
            }
            continue;
        }

        /* Build non-edge list */
        int n_non = 0;
        for (int e = 0; e < st.N; e++) {
            if (st.pos_in_F[e] < 0) non_edges[n_non++] = e;
        }

        /* Choose subset of violating edges r to test */
        int nr_test = (nve <= cand_r_limit) ? nve : cand_r_limit;
        if (nve > nr_test) {
            /* Partial Fisher-Yates shuffle */
            for (int i = 0; i < nr_test; i++) {
                int j = i + (int)rng_int(&rng, (uint32_t)(nve - i));
                uint16_t tmp = ve[i]; ve[i] = ve[j]; ve[j] = tmp;
            }
        }

        int na_test = (n_non <= cand_a_limit) ? n_non : cand_a_limit;

        int best_r = -1, best_a = -1;
        int64_t best_move_ew = (1LL << 60);
        int64_t best_move_v = (1LL << 60);
        int n_ties = 0;

        /* Also track fallback if all sampled moves are tabu */
        int fb_r = -1, fb_a = -1;
        int64_t fb_ew = (1LL << 60);

        for (int ir = 0; ir < nr_test; ir++) {
            int r = ve[ir];
            int r_tabu = (tabu_rem[r] > step);

            rem_edge(&st, r);
            int64_t v_base = st.V;
            int64_t ew_base = st.Ew;

            for (int ia = 0; ia < na_test; ia++) {
                int a;
                if (na_test == n_non) {
                    a = non_edges[ia];
                } else {
                    a = non_edges[rng_int(&rng, (uint32_t)n_non)];
                }
                if (!can_add_deg(&st, a)) continue;

                int dv;
                int64_t dew;
                eval_add(&st, a, &dv, &dew);
                int64_t new_v = v_base + dv;
                int64_t new_ew = ew_base + dew;

                int is_tabu = r_tabu || (tabu_add[a] > step);
                int asp = (new_v < best_V) || (new_v == 0);

                if (!is_tabu || asp) {
                    if (new_ew < best_move_ew ||
                        (new_ew == best_move_ew && new_v < best_move_v)) {
                        best_move_ew = new_ew;
                        best_move_v = new_v;
                        best_r = r;
                        best_a = a;
                        n_ties = 1;
                    } else if (new_ew == best_move_ew && new_v == best_move_v) {
                        n_ties++;
                        if (rng_int(&rng, (uint32_t)n_ties) == 0) {
                            best_r = r;
                            best_a = a;
                        }
                    }
                }
                if (new_ew < fb_ew) {
                    fb_ew = new_ew;
                    fb_r = r;
                    fb_a = a;
                }
            }

            add_edge(&st, r);
            if (best_move_v == 0) break;
        }

        if (best_r < 0) {
            best_r = fb_r;
            best_a = fb_a;
        }
        if (best_r < 0 || best_a < 0) continue;

        /* Execute best 1-swap */
        rem_edge(&st, best_r);
        add_edge(&st, best_a);

        int ten = tenure_min + (int)rng_int(&rng, (uint32_t)(tenure_max - tenure_min + 1));
        tabu_add[best_r] = step + ten;
        tabu_rem[best_a] = step + ten;

        if (st.V < best_V) {
            best_V = st.V;
            best_m = st.m;
            for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
            no_improve_v = 0;
            if (best_V == 0) break;
        } else {
            no_improve_v++;
        }

        if (st.Ew < best_ew_since_breakout) {
            best_ew_since_breakout = st.Ew;
            no_improve_ew = 0;
        } else {
            no_improve_ew++;
        }

        /* Breakout: increment weights of currently violated 6-sets */
        if (no_improve_ew >= stag_breakout) {
            breakouts++;
            uint16_t max_w = 1;
            for (int i = 0; i < st.n_viol; i++) {
                uint32_t u = st.viol_list[i];
                if (st.weight[u] < 2000) {
                    st.weight[u] += 1;
                    int c = st.cnt[u];
                    int mult = st.quad_mode ? (c * (c - 1) / 2) : (c - 1);
                    st.Ew += mult;
                }
                if (st.weight[u] > max_w) max_w = st.weight[u];
            }
            /* Periodic smoothing */
            if ((breakouts & 63) == 0 || max_w >= 1000) {
                int64_t new_ew = 0;
                for (uint32_t u = 0; u < st.table_size; u++) {
                    if (st.weight[u] > 1) {
                        st.weight[u] = (uint16_t)((st.weight[u] + 1) >> 1);
                    }
                    if (st.cnt[u] >= 2) {
                        int c = st.cnt[u];
                        int mult = st.quad_mode ? (c * (c - 1) / 2) : (c - 1);
                        new_ew += (int64_t)st.weight[u] * mult;
                    }
                }
                st.Ew = new_ew;
            }
            best_ew_since_breakout = st.Ew;
            no_improve_ew = 0;
        }

        /* 2-swap / k-swap perturbation if stuck on V for too long */
        if (no_improve_v >= stag_2swap) {
            no_improve_v = 0;
            int k_kick = 2 + (int)rng_int(&rng, 3); /* 2, 3, or 4 edges */
            if (k_kick > st.m) k_kick = st.m;
            for (int kk = 0; kk < k_kick; kk++) {
                int r;
                if (st.n_viol > 0 && (rng_next(&rng) & 3) != 0) {
                    /* Pick a violating edge */
                    stamp++;
                    if (stamp == 0) { memset(seen, 0, sizeof(seen)); stamp = 1; }
                    int nv2 = collect_violating_edges(&st, ve, seen, stamp, 8, &rng);
                    r = (nv2 > 0) ? ve[rng_int(&rng, (uint32_t)nv2)]
                                  : st.F[rng_int(&rng, (uint32_t)st.m)];
                } else {
                    r = st.F[rng_int(&rng, (uint32_t)st.m)];
                }
                rem_edge(&st, r);
            }
            /* Refill greedily with random sampling */
            while (st.m < target_m) {
                int best_e = -1;
                int64_t b_ew = (1LL << 60);
                int samples = (st.N < 250) ? st.N : 120;
                for (int s = 0; s < samples; s++) {
                    int e = (samples == st.N) ? s : (int)rng_int(&rng, (uint32_t)st.N);
                    if (st.pos_in_F[e] >= 0 || !can_add_deg(&st, e)) continue;
                    int dv;
                    int64_t dew;
                    eval_add(&st, e, &dv, &dew);
                    if (dew < b_ew || (dew == b_ew && (rng_next(&rng) & 1))) {
                        b_ew = dew;
                        best_e = e;
                    }
                }
                if (best_e < 0) {
                    for (int e = 0; e < st.N; e++) {
                        if (st.pos_in_F[e] < 0 && can_add_deg(&st, e)) {
                            best_e = e;
                            break;
                        }
                    }
                }
                if (best_e < 0) break;
                add_edge(&st, best_e);
            }
            if (st.V < best_V) {
                best_V = st.V;
                best_m = st.m;
                for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                if (best_V == 0) break;
            }
            best_ew_since_breakout = st.Ew;
        }
    }

done:
    /* Independently verify best family */
    state_clear(&st);
    for (int i = 0; i < best_m; i++) add_edge(&st, out_best_edges[i]);
    int bad = verify_exact(&st);

    out_res->best_V = (int)best_V;
    out_res->best_m = best_m;
    out_res->steps = step;
    out_res->elapsed_s = wall_time() - t0;
    out_res->breakouts = breakouts;
    out_res->verified_ok = (bad == 0 && best_V == 0) ? 1 : 0;

    free(tabu_add);
    free(tabu_rem);
    state_free(&st);
}

/* =========================================================================
 * ALGORITHM 1B: Fixed-size Focused Simulated Annealing with Reheating
 * ========================================================================= */
void run_fixed_sa(
    int n,
    int target_m,
    int max_deg_cap,
    int quad_mode,
    const int *init_edges,
    int init_len,
    int64_t max_steps,
    double time_limit_s,
    double t_start,
    double t_end,
    double reheat_interval_frac,
    double focus_prob,
    uint64_t seed,
    int *out_best_edges,
    SearchResult *out_res
) {
    double t0 = wall_time();
    Rng rng;
    rng_seed(&rng, seed);

    State st;
    if (state_init(&st, n, quad_mode, max_deg_cap) != 0) {
        memset(out_res, 0, sizeof(SearchResult));
        out_res->best_V = -1;
        return;
    }

    load_initial_family(&st, init_edges, init_len, target_m, &rng);

    int64_t best_V = st.V;
    int best_m = st.m;
    for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];

    int64_t step = 0;
    int reheat_period = (int)(max_steps * reheat_interval_frac);
    if (reheat_period < 10000) reheat_period = 10000;
    double cool_rate = pow(t_end / t_start, 1.0 / (double)reheat_period);
    double T = t_start;
    int reheat_count = 0;

    if (best_V == 0) goto done;

    for (step = 1; step <= max_steps; step++) {
        if ((step & 8191) == 0 && (wall_time() - t0) >= time_limit_s) break;

        /* Pick edge r in F to remove */
        int r = -1;
        if (st.n_viol > 0 && rng_double(&rng) < focus_prob) {
            /* Pick random violated 6-set and random participating edge */
            uint32_t u = st.viol_list[rng_int(&rng, (uint32_t)st.n_viol)];
            uint8_t v[6];
            uint32_t tmp = u;
            for (int b = 0; b < 6; b++) {
                v[b] = (uint8_t)__builtin_ctz(tmp);
                tmp &= tmp - 1;
            }
            int cands[20], nc = 0;
            for (int p = 0; p < 10; p++) {
                const uint8_t *pt = PART10[p];
                int e1 = st.triple_id[v[pt[0]]][v[pt[1]]][v[pt[2]]];
                int e2 = st.triple_id[v[pt[3]]][v[pt[4]]][v[pt[5]]];
                if (st.pos_in_F[e1] >= 0 && st.pos_in_F[e2] >= 0) {
                    cands[nc++] = e1;
                    cands[nc++] = e2;
                }
            }
            if (nc > 0) r = cands[rng_int(&rng, (uint32_t)nc)];
        }
        if (r < 0) {
            r = st.F[rng_int(&rng, (uint32_t)st.m)];
        }

        int64_t v_old = st.V;
        rem_edge(&st, r);

        /* Pick random non-edge a respecting max_deg_cap */
        int a = -1;
        for (int tries = 0; tries < 16; tries++) {
            int cand = (int)rng_int(&rng, (uint32_t)st.N);
            if (cand != r && st.pos_in_F[cand] < 0 && can_add_deg(&st, cand)) {
                a = cand;
                break;
            }
        }
        if (a < 0) {
            add_edge(&st, r);
            continue;
        }

        int dv;
        int64_t dew;
        eval_add(&st, a, &dv, &dew);
        int64_t v_new = st.V + dv;
        int64_t delta = v_new - v_old;

        if (delta <= 0 || rng_double(&rng) < exp(-(double)delta / T)) {
            add_edge(&st, a);
            if (st.V < best_V) {
                best_V = st.V;
                best_m = st.m;
                for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                if (best_V == 0) break;
            }
        } else {
            add_edge(&st, r);
        }

        T *= cool_rate;
        if (T < t_end) {
            T = t_start * 0.7;
            reheat_count++;
            /* Occasional jump back to best state + small kick on reheat */
            if ((reheat_count & 3) == 0 && best_V < st.V) {
                state_clear(&st);
                for (int i = 0; i < best_m; i++) add_edge(&st, out_best_edges[i]);
            }
        }
    }

done:
    state_clear(&st);
    for (int i = 0; i < best_m; i++) add_edge(&st, out_best_edges[i]);
    int bad = verify_exact(&st);

    out_res->best_V = (int)best_V;
    out_res->best_m = best_m;
    out_res->steps = step;
    out_res->elapsed_s = wall_time() - t0;
    out_res->breakouts = reheat_count;
    out_res->verified_ok = (bad == 0 && best_V == 0) ? 1 : 0;

    state_free(&st);
}

/* =========================================================================
 * ALGORITHM 2A: Variable-size Strictly-Avoiding Ruin-and-Recreate + ILS
 * ========================================================================= */

/* Maximally extend a strictly avoiding family using a chosen heuristic strategy.
 * strategy:
 *   0 = uniform random
 *   1 = max codegree-2 (block-forming)
 *   2 = min disjoint edges (max intersections)
 *   3 = min max-degree (regularity-favoring)
 *   4 = hybrid codegree-2 + min-disjoint
 */
static void greedy_extend_strict(State *st, int strategy, Rng *rng) {
    int free_list[MAX_TRIPLES];
    while (1) {
        int nf = 0;
        for (int e = 0; e < st->N; e++) {
            if (st->pos_in_F[e] >= 0) continue;
            if (!can_add_deg(st, e)) continue;
            if (eval_add_conflicts_strict(st, e) == 0) {
                free_list[nf++] = e;
            }
        }
        if (nf == 0) break;

        int chosen = free_list[0];
        if (strategy == 0 || nf == 1) {
            chosen = free_list[rng_int(rng, (uint32_t)nf)];
        } else {
            /* Evaluate a randomized tournament or full scan */
            int best_score = -1000000000;
            int n_ties = 0;
            for (int i = 0; i < nf; i++) {
                int e = free_list[i];
                int a = st->v0[e], b = st->v1[e], c = st->v2[e];
                int score = 0;
                if (strategy == 1) {
                    /* Codegree-2 score: reward pairs with codegree 1..3 (5-block building) */
                    int p1 = st->pair_deg[a][b];
                    int p2 = st->pair_deg[a][c];
                    int p3 = st->pair_deg[b][c];
                    int bonus = ((p1 >= 1 && p1 <= 2) ? 3 : 0)
                              + ((p2 >= 1 && p2 <= 2) ? 3 : 0)
                              + ((p3 >= 1 && p3 <= 2) ? 3 : 0);
                    score = p1 + p2 + p3 + bonus;
                } else if (strategy == 2) {
                    /* Max intersections with F = minimize new occupied 6-sets */
                    uint32_t me = st->mask[e];
                    int inter = 0;
                    for (int j = 0; j < st->m; j++) {
                        if ((me & st->F_mask[j]) != 0) inter++;
                    }
                    score = inter;
                } else if (strategy == 3) {
                    /* Min degree sum / min max degree */
                    int d0 = st->deg[a], d1 = st->deg[b], d2 = st->deg[c];
                    int mx = d0 > d1 ? (d0 > d2 ? d0 : d2) : (d1 > d2 ? d1 : d2);
                    score = -(mx * 16 + d0 + d1 + d2);
                } else {
                    /* Strategy 4: hybrid codegree + intersections + small noise */
                    int psum = st->pair_deg[a][b] + st->pair_deg[a][c] + st->pair_deg[b][c];
                    uint32_t me = st->mask[e];
                    int inter = 0;
                    for (int j = 0; j < st->m; j++) {
                        if ((me & st->F_mask[j]) != 0) inter++;
                    }
                    score = psum * 2 + inter;
                }
                if (score > best_score) {
                    best_score = score;
                    chosen = e;
                    n_ties = 1;
                } else if (score == best_score) {
                    n_ties++;
                    if (rng_int(rng, (uint32_t)n_ties) == 0) chosen = e;
                }
            }
        }
        add_edge(st, chosen);
    }
}

/* Inject a complete 5-block (or 4-block) of triples into F, removing conflicting edges. */
static void inject_block_and_repair(State *st, int block_size, int avoid_vertex, Rng *rng) {
    int verts[MAX_N], nv = 0;
    for (int v = 0; v < st->n; v++) {
        if (v != avoid_vertex) verts[nv++] = v;
    }
    if (nv < block_size) return;
    for (int i = 0; i < block_size; i++) {
        int j = i + (int)rng_int(rng, (uint32_t)(nv - i));
        int tmp = verts[i]; verts[i] = verts[j]; verts[j] = tmp;
    }
    /* Sort the chosen block vertices */
    for (int i = 0; i < block_size; i++) {
        for (int j = i + 1; j < block_size; j++) {
            if (verts[j] < verts[i]) {
                int tmp = verts[i]; verts[i] = verts[j]; verts[j] = tmp;
            }
        }
    }
    /* Mark block edges so repair prefers removing non-block edges */
    uint8_t is_blk[MAX_TRIPLES];
    memset(is_blk, 0, sizeof(is_blk));
    for (int i = 0; i < block_size; i++) {
        for (int j = i + 1; j < block_size; j++) {
            for (int k = j + 1; k < block_size; k++) {
                int e = st->triple_id[verts[i]][verts[j]][verts[k]];
                is_blk[e] = 1;
                if (st->pos_in_F[e] < 0) {
                    add_edge(st, e);
                }
            }
        }
    }
    /* Remove violating non-block edges first, then any remaining violating edges */
    uint16_t ve[MAX_TRIPLES];
    uint8_t seen[MAX_TRIPLES];
    memset(seen, 0, sizeof(seen));
    uint8_t stamp = 1;
    while (st->V > 0) {
        stamp++;
        if (stamp == 0) { memset(seen, 0, sizeof(seen)); stamp = 1; }
        int nve = collect_violating_edges(st, ve, seen, stamp, 64, rng);
        int picked = -1;
        int n_nonblk = 0;
        for (int i = 0; i < nve; i++) {
            if (!is_blk[ve[i]]) {
                n_nonblk++;
                if (rng_int(rng, (uint32_t)n_nonblk) == 0) picked = ve[i];
            }
        }
        if (picked < 0) {
            picked = (nve > 0) ? ve[rng_int(rng, (uint32_t)nve)]
                               : st->F[rng_int(rng, (uint32_t)st->m)];
        }
        rem_edge(st, picked);
    }
    /* Enforce max_deg_cap if any vertex exceeded it */
    for (int v = 0; v < st->n; v++) {
        while (st->deg[v] > st->max_deg_cap) {
            int rem_cands[MAX_TRIPLES], nc = 0;
            for (int i = 0; i < st->m; i++) {
                int e = st->F[i];
                if (st->v0[e] == v || st->v1[e] == v || st->v2[e] == v) {
                    rem_cands[nc++] = e;
                }
            }
            if (nc == 0) break;
            rem_edge(st, rem_cands[rng_int(rng, (uint32_t)nc)]);
        }
    }
}

void run_ruin_recreate(
    int n,
    int target_m,
    int max_deg_cap,
    const int *init_edges,
    int init_len,
    int max_iters,
    int plateau_steps,
    double time_limit_s,
    uint64_t seed,
    int *out_best_edges,
    SearchResult *out_res
) {
    double t0 = wall_time();
    Rng rng;
    rng_seed(&rng, seed);

    State st;
    if (state_init(&st, n, 0, max_deg_cap) != 0) {
        memset(out_res, 0, sizeof(SearchResult));
        out_res->best_V = -1;
        return;
    }

    /* Load initial seed (if provided) and ensure strictly avoiding */
    state_clear(&st);
    for (int i = 0; i < init_len; i++) {
        int e = init_edges[i];
        if (e >= 0 && e < st.N && st.pos_in_F[e] < 0 && can_add_deg(&st, e)) {
            if (eval_add_conflicts_strict(&st, e) == 0) {
                add_edge(&st, e);
            }
        }
    }
    greedy_extend_strict(&st, 0, &rng);

    int best_m = st.m;
    for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];

    int64_t tabu_add[MAX_TRIPLES];
    memset(tabu_add, 0, sizeof(tabu_add));
    int64_t global_step = 0;
    int iter = 0;
    int no_improve_iters = 0;

    for (iter = 0; iter < max_iters; iter++) {
        if ((wall_time() - t0) >= time_limit_s) break;
        if (best_m >= target_m) break;

        /* Phase 1: Plateau walk + 1-for-2 improving search */
        for (int ps = 0; ps < plateau_steps; ps++) {
            global_step++;
            if ((ps & 31) == 0 && (wall_time() - t0) >= time_limit_s) break;

            /* Collect all 1-conflict candidate additions */
            int c1_a[MAX_TRIPLES];
            int c1_f[MAX_TRIPLES];
            uint32_t c1_u[MAX_TRIPLES];
            int n_c1 = 0;

            for (int e = 0; e < st.N; e++) {
                if (st.pos_in_F[e] >= 0) continue;
                int f_id;
                uint32_t u_mask;
                int nc = eval_add_conflicts_detail(&st, e, &f_id, &u_mask);
                if (nc == 0 && can_add_deg(&st, e)) {
                    /* Immediate free addition! */
                    add_edge(&st, e);
                    greedy_extend_strict(&st, (int)rng_int(&rng, 5), &rng);
                    if (st.m > best_m) {
                        best_m = st.m;
                        for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                        no_improve_iters = 0;
                    }
                    n_c1 = -1;
                    break;
                } else if (nc == 1) {
                    c1_a[n_c1] = e;
                    c1_f[n_c1] = f_id;
                    c1_u[n_c1] = u_mask;
                    n_c1++;
                }
            }
            if (n_c1 == -1) {
                if (best_m >= target_m) break;
                continue;
            }
            if (n_c1 == 0) break;

            /* Test a sample of 1-for-1 swaps to see if any unlocks a 0-conflict edge! */
            int check_lim = (n_c1 <= 40) ? n_c1 : 40;
            int improved = 0;
            int chosen_a = -1, chosen_r = -1;
            int best_swap_score = -1000000;
            int swap_ties = 0;

            for (int idx = 0; idx < check_lim; idx++) {
                int k = (check_lim == n_c1) ? idx : (int)rng_int(&rng, (uint32_t)n_c1);
                int a = c1_a[k];
                int f = c1_f[k];
                int c = -1, d = -1;
                if (!find_unique_pair_in_F(&st, c1_u[k], &c, &d)) continue;
                int rem_opts[3] = {f, c, d};

                for (int ri = 0; ri < 3; ri++) {
                    int r = rem_opts[ri];
                    if (r < 0 || st.pos_in_F[r] < 0) continue;
                    rem_edge(&st, r);
                    if (!can_add_deg(&st, a)) {
                        add_edge(&st, r);
                        continue;
                    }
                    add_edge(&st, a);
                    /* Check if any 0-conflict edge unlocked! */
                    int unlocked = -1;
                    for (int b = 0; b < st.N; b++) {
                        if (st.pos_in_F[b] >= 0 || b == r) continue;
                        if (!can_add_deg(&st, b)) continue;
                        if (eval_add_conflicts_strict(&st, b) == 0) {
                            unlocked = b;
                            break;
                        }
                    }
                    if (unlocked >= 0) {
                        add_edge(&st, unlocked);
                        greedy_extend_strict(&st, (int)rng_int(&rng, 5), &rng);
                        if (st.m > best_m) {
                            best_m = st.m;
                            for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                            no_improve_iters = 0;
                        }
                        improved = 1;
                        break;
                    }
                    /* Not immediately improving: score plateau move */
                    if (tabu_add[a] <= global_step) {
                        int pa = st.pair_deg[st.v0[a]][st.v1[a]]
                               + st.pair_deg[st.v0[a]][st.v2[a]]
                               + st.pair_deg[st.v1[a]][st.v2[a]];
                        int sc = pa + (int)(rng_int(&rng, 5));
                        if (sc > best_swap_score) {
                            best_swap_score = sc;
                            chosen_a = a;
                            chosen_r = r;
                            swap_ties = 1;
                        } else if (sc == best_swap_score) {
                            swap_ties++;
                            if (rng_int(&rng, (uint32_t)swap_ties) == 0) {
                                chosen_a = a;
                                chosen_r = r;
                            }
                        }
                    }
                    /* Revert */
                    rem_edge(&st, a);
                    add_edge(&st, r);
                }
                if (improved) break;
            }
            if (improved) {
                if (best_m >= target_m) break;
                continue;
            }
            if (chosen_a >= 0 && chosen_r >= 0) {
                rem_edge(&st, chosen_r);
                add_edge(&st, chosen_a);
                tabu_add[chosen_r] = global_step + 7 + (int)rng_int(&rng, 10);
            } else {
                break;
            }
        }
        if (best_m >= target_m) break;

        /* Phase 2: Acceptance / Restart to best or current, then Structured Ruin + Recreate */
        no_improve_iters++;
        if (st.m < best_m - 3 || (no_improve_iters % 8 == 0)) {
            state_clear(&st);
            for (int i = 0; i < best_m; i++) add_edge(&st, out_best_edges[i]);
        }

        int ruin_type = (int)rng_int(&rng, 100);
        if (no_improve_iters > 40 && (ruin_type < 15)) {
            /* Full fresh restart with random or block-seeded construction */
            state_clear(&st);
            if (rng_next(&rng) & 1) {
                inject_block_and_repair(&st, 5, -1, &rng);
                inject_block_and_repair(&st, 5, -1, &rng);
            }
            no_improve_iters = 0;
        } else if (ruin_type < 40) {
            /* (R1) Random edge deletion */
            int frac_max = (st.m / 3 > 4) ? (st.m / 3) : 4;
            int k = 2 + (int)rng_int(&rng, (uint32_t)frac_max);
            if (k > st.m) k = st.m;
            for (int i = 0; i < k; i++) {
                rem_edge(&st, st.F[rng_int(&rng, (uint32_t)st.m)]);
            }
        } else if (ruin_type < 65) {
            /* (R2) Star-busting ruin + 5-block injection */
            int max_v = 0;
            for (int v = 1; v < st.n; v++) {
                if (st.deg[v] > st.deg[max_v]) max_v = v;
            }
            int del_list[MAX_TRIPLES], nd = 0;
            for (int i = 0; i < st.m; i++) {
                int e = st.F[i];
                if (st.v0[e] == max_v || st.v1[e] == max_v || st.v2[e] == max_v) {
                    del_list[nd++] = e;
                }
            }
            int k = (nd * (35 + (int)rng_int(&rng, 45))) / 100;
            for (int i = 0; i < k && nd > 0; i++) {
                int idx = (int)rng_int(&rng, (uint32_t)nd);
                rem_edge(&st, del_list[idx]);
                del_list[idx] = del_list[--nd];
            }
            inject_block_and_repair(&st, 5, max_v, &rng);
        } else if (ruin_type < 85) {
            /* (R3) Block injection (5-block or 4-block) */
            int bsz = (rng_int(&rng, 10) < 7) ? 5 : 4;
            inject_block_and_repair(&st, bsz, -1, &rng);
        } else {
            /* (R4) Vertex-neighborhood ruin (delete all edges touching 1 or 2 random vertices) */
            int nv_del = 1 + (int)rng_int(&rng, 2);
            uint32_t vmask = 0;
            for (int i = 0; i < nv_del; i++) vmask |= (1u << rng_int(&rng, (uint32_t)st.n));
            int i = 0;
            while (i < st.m) {
                if ((st.F_mask[i] & vmask) != 0) {
                    rem_edge(&st, st.F[i]);
                } else {
                    i++;
                }
            }
        }

        /* Recreate with randomized greedy strategy */
        int strat = (int)rng_int(&rng, 5);
        greedy_extend_strict(&st, strat, &rng);

        if (st.m > best_m) {
            best_m = st.m;
            for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
            no_improve_iters = 0;
        }
    }

    /* Independently verify best family */
    state_clear(&st);
    for (int i = 0; i < best_m; i++) add_edge(&st, out_best_edges[i]);
    int bad = verify_exact(&st);

    out_res->best_V = bad;
    out_res->best_m = best_m;
    out_res->steps = global_step;
    out_res->elapsed_s = wall_time() - t0;
    out_res->breakouts = iter;
    out_res->verified_ok = (bad == 0) ? 1 : 0;

    state_free(&st);
}

/* =========================================================================
 * ALGORITHM 2B: Variable-size Soft-Penalty SA (Strategic Oscillation)
 * ========================================================================= */
void run_var_sa(
    int n,
    int target_m,
    int max_deg_cap,
    const int *init_edges,
    int init_len,
    int64_t max_steps,
    double time_limit_s,
    double t_start,
    double t_end,
    double lambda_low,
    double lambda_high,
    uint64_t seed,
    int *out_best_edges,
    SearchResult *out_res
) {
    double t0 = wall_time();
    Rng rng;
    rng_seed(&rng, seed);

    State st;
    if (state_init(&st, n, 0, max_deg_cap) != 0) {
        memset(out_res, 0, sizeof(SearchResult));
        out_res->best_V = -1;
        return;
    }

    state_clear(&st);
    for (int i = 0; i < init_len; i++) {
        int e = init_edges[i];
        if (e >= 0 && e < st.N && st.pos_in_F[e] < 0 && can_add_deg(&st, e)) {
            if (eval_add_conflicts_strict(&st, e) == 0) {
                add_edge(&st, e);
            }
        }
    }
    greedy_extend_strict(&st, 0, &rng);

    int best_m = st.m;
    for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];

    int64_t step = 0;
    int cycle_len = 250000;
    double cool_rate = pow(t_end / t_start, 1.0 / (double)cycle_len);
    double T = t_start;
    int cycles = 0;

    for (step = 1; step <= max_steps; step++) {
        if ((step & 8191) == 0 && (wall_time() - t0) >= time_limit_s) break;

        /* Strategic oscillation of penalty lambda between lambda_low and lambda_high */
        double phase = (double)(step % cycle_len) / (double)cycle_len;
        double lam = lambda_low + (lambda_high - lambda_low) * 0.5 * (1.0 - cos(6.28318530718 * phase * 2.0));

        /* Move type: 75% single edge add/remove flip, 25% 1-swap */
        int move_r = (int)rng_int(&rng, 4);
        if (move_r < 3) {
            int e = (int)rng_int(&rng, (uint32_t)st.N);
            if (st.pos_in_F[e] >= 0) {
                /* Consider removing e */
                int64_t v_old = st.V;
                rem_edge(&st, e);
                int64_t dv = st.V - v_old; /* <= 0 */
                double dJ = -1.0 - lam * (double)dv;
                if (dJ >= 0.0 || rng_double(&rng) < exp(dJ / T)) {
                    /* Accept remove */
                    if (st.V == 0 && st.m > best_m) {
                        best_m = st.m;
                        for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                        if (best_m >= target_m) break;
                    }
                } else {
                    add_edge(&st, e);
                }
            } else {
                /* Consider adding e */
                if (!can_add_deg(&st, e)) continue;
                int dv;
                int64_t dew;
                eval_add(&st, e, &dv, &dew);
                double dJ = 1.0 - lam * (double)dv;
                if (dJ >= 0.0 || rng_double(&rng) < exp(dJ / T)) {
                    add_edge(&st, e);
                    if (st.V == 0 && st.m > best_m) {
                        best_m = st.m;
                        for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                        if (best_m >= target_m) break;
                    }
                }
            }
        } else if (st.m > 0) {
            /* 1-swap: remove r, add a */
            int r = st.F[rng_int(&rng, (uint32_t)st.m)];
            int64_t v_old = st.V;
            rem_edge(&st, r);
            int a = (int)rng_int(&rng, (uint32_t)st.N);
            if (a == r || st.pos_in_F[a] >= 0 || !can_add_deg(&st, a)) {
                add_edge(&st, r);
                continue;
            }
            int dv_add;
            int64_t dew;
            eval_add(&st, a, &dv_add, &dew);
            int64_t dv = (st.V + dv_add) - v_old;
            double dJ = -lam * (double)dv;
            if (dJ >= 0.0 || rng_double(&rng) < exp(dJ / T)) {
                add_edge(&st, a);
                if (st.V == 0 && st.m > best_m) {
                    best_m = st.m;
                    for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                    if (best_m >= target_m) break;
                }
            } else {
                add_edge(&st, r);
            }
        }

        /* Opportunistic greedy repair when slightly infeasible with large |F| */
        if (st.V > 0 && st.V <= 4 && st.m > best_m && (step & 63) == 0) {
            int snap[MAX_TRIPLES];
            int snap_m = st.m;
            for (int i = 0; i < snap_m; i++) snap[i] = st.F[i];
            greedy_repair(&st, &rng);
            greedy_extend_strict(&st, 0, &rng);
            if (st.m > best_m) {
                best_m = st.m;
                for (int i = 0; i < st.m; i++) out_best_edges[i] = st.F[i];
                if (best_m >= target_m) break;
            }
            /* Restore snapshot to keep SA chain intact */
            state_clear(&st);
            for (int i = 0; i < snap_m; i++) add_edge(&st, snap[i]);
        }

        T *= cool_rate;
        if (T < t_end) {
            T = t_start;
            cycles++;
        }
    }

    state_clear(&st);
    for (int i = 0; i < best_m; i++) add_edge(&st, out_best_edges[i]);
    int bad = verify_exact(&st);

    out_res->best_V = bad;
    out_res->best_m = best_m;
    out_res->steps = step;
    out_res->elapsed_s = wall_time() - t0;
    out_res->breakouts = cycles;
    out_res->verified_ok = (bad == 0) ? 1 : 0;

    state_free(&st);
}
