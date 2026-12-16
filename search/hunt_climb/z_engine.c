/*
 * Erdos #643 (t = 3) Incremental Local Search / SA / Tabu / ILS Engine
 * Objective: maximize V(H) = 2|E(H)| - |shadow(H)| - |D(H)|
 * over avoiding 3-uniform hypergraphs H on [n], n <= 15.
 *
 * Strictly follows PROBLEM.md section 1 (avoidance) and section 8 (shadow, D(H)).
 */

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

#define MAX_N 15
#define MAX_M 455          /* C(15, 3) */
#define MAX_P 105          /* C(15, 2) */
#define MAX_U (1 << MAX_N) /* 32768 */
#define MAX_HARVEST 256
#define HASH_SIZE 4096
#define HASH_MASK (HASH_SIZE - 1)

/* SplitMix64 / Xoshiro256** PRNG */
typedef struct {
    uint64_t s[4];
} Rng;

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static void rng_seed(Rng *r, uint64_t seed) {
    uint64_t x = seed ? seed : 0x123456789abcdef0ULL;
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
}

static inline uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

static inline uint64_t rng_next(Rng *r) {
    uint64_t res = rotl64(r->s[1] * 5, 7) * 9;
    uint64_t t = r->s[1] << 17;
    r->s[2] ^= r->s[0];
    r->s[3] ^= r->s[1];
    r->s[1] ^= r->s[2];
    r->s[0] ^= r->s[3];
    r->s[2] ^= t;
    r->s[3] = rotl64(r->s[3], 45);
    return res;
}

static inline int rng_int(Rng *r, int bound) {
    return (int)(rng_next(r) % (uint64_t)bound);
}

static inline double rng_double(Rng *r) {
    return (double)(rng_next(r) >> 11) * (1.0 / 9007199254740992.0);
}

/* Precomputed hypergraph tables for a fixed n */
typedef struct {
    int n;
    int M;
    int P;
    int edge_v[MAX_M][3];
    uint16_t edge_mask[MAX_M];
    int edge_p[MAX_M][3]; /* pair ids: {v0,v1}, {v0,v2}, {v1,v2}; opposite vertex is v2, v1, v0 */
    int edge_opp[MAX_M][3];
    int edge_id[MAX_N][MAX_N][MAX_N];
    int pair_id[MAX_N][MAX_N];
    int pair_u[MAX_P];
    int pair_v[MAX_P];
    int pair_edges[MAX_P][MAX_N];
    int pair_edge_cnt[MAX_P];
    int vert_edges[MAX_N][MAX_P];
    int vert_edge_cnt[MAX_N];
    uint64_t edge_zobrist[MAX_M];
} Tables;

/* Incremental hypergraph state */
typedef struct {
    Tables T;
    uint8_t in_fam[MAX_M];
    int active_edges[MAX_M];
    uint16_t active_masks[MAX_M];
    int pos_in_active[MAX_M];
    int E;

    /* Avoidance tracking: u_cnt[mask] = # disjoint active pairs with union == mask */
    uint16_t u_cnt[MAX_U];
    int viol; /* sum_S max(0, u_cnt[S] - 1) */

    /* Shadow tracking */
    int codeg[MAX_P];
    int shadow_sz;

    /* D(H) tracking:
     * link_mask[p]: bitmask of vertices z such that p U {z} in E(H).
     * d_cnt[x][y]: number of pairs p disjoint from {x,y} with both x,y in link_mask[p].
     * d_adj[x]: bit y is 1 iff d_cnt[x][y] > 0.
     * d_one[x]: bit y is 1 iff d_cnt[x][y] == 1.
     */
    uint16_t link_mask[MAX_P];
    uint16_t d_cnt[MAX_N][MAX_N];
    uint16_t d_adj[MAX_N];
    uint16_t d_one[MAX_N];
    int d_sz;

    /* Vertex degrees */
    int vdeg[MAX_N];
    int support_sz;

    /* Zobrist hash of current edge set */
    uint64_t hash;
} State;

/* Harvested family snapshot */
typedef struct {
    int V;
    int E;
    int shadow_sz;
    int d_sz;
    uint64_t hash;
    uint8_t in_fam[MAX_M];
} Snapshot;

typedef struct {
    int count;
    int found_pos; /* 1 if V > 0 strictly avoiding found */
    int best_V;    /* best V among non-empty strictly avoiding */
    Snapshot items[MAX_HARVEST];
    uint64_t seen_hashes[HASH_SIZE];
    uint8_t seen_used[HASH_SIZE];
    int min_record_V;
} Harvest;

static void init_tables(Tables *T, int n) {
    memset(T, 0, sizeof(*T));
    T->n = n;
    for (int i = 0; i < MAX_N; i++) {
        for (int j = 0; j < MAX_N; j++) {
            T->pair_id[i][j] = -1;
            for (int k = 0; k < MAX_N; k++) T->edge_id[i][j][k] = -1;
        }
    }
    int p = 0;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            T->pair_id[i][j] = p;
            T->pair_id[j][i] = p;
            T->pair_u[p] = i;
            T->pair_v[p] = j;
            p++;
        }
    }
    T->P = p;

    int m = 0;
    uint64_t zseed = 0xfeedfacecafebeefULL ^ (uint64_t)n;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            for (int k = j + 1; k < n; k++) {
                T->edge_v[m][0] = i;
                T->edge_v[m][1] = j;
                T->edge_v[m][2] = k;
                T->edge_mask[m] = (uint16_t)((1u << i) | (1u << j) | (1u << k));
                int p0 = T->pair_id[i][j];
                int p1 = T->pair_id[i][k];
                int p2 = T->pair_id[j][k];
                T->edge_p[m][0] = p0; T->edge_opp[m][0] = k;
                T->edge_p[m][1] = p1; T->edge_opp[m][1] = j;
                T->edge_p[m][2] = p2; T->edge_opp[m][2] = i;

                T->edge_id[i][j][k] = m; T->edge_id[i][k][j] = m;
                T->edge_id[j][i][k] = m; T->edge_id[j][k][i] = m;
                T->edge_id[k][i][j] = m; T->edge_id[k][j][i] = m;

                T->pair_edges[p0][T->pair_edge_cnt[p0]++] = m;
                T->pair_edges[p1][T->pair_edge_cnt[p1]++] = m;
                T->pair_edges[p2][T->pair_edge_cnt[p2]++] = m;

                T->vert_edges[i][T->vert_edge_cnt[i]++] = m;
                T->vert_edges[j][T->vert_edge_cnt[j]++] = m;
                T->vert_edges[k][T->vert_edge_cnt[k]++] = m;

                T->edge_zobrist[m] = splitmix64(&zseed);
                m++;
            }
        }
    }
    T->M = m;
}

static void state_clear(State *S) {
    memset(S->in_fam, 0, sizeof(S->in_fam));
    memset(S->pos_in_active, -1, sizeof(S->pos_in_active));
    S->E = 0;
    memset(S->u_cnt, 0, (size_t)(1u << S->T.n) * sizeof(uint16_t));
    S->viol = 0;
    memset(S->codeg, 0, sizeof(S->codeg));
    S->shadow_sz = 0;
    memset(S->link_mask, 0, sizeof(S->link_mask));
    memset(S->d_cnt, 0, sizeof(S->d_cnt));
    memset(S->d_adj, 0, sizeof(S->d_adj));
    memset(S->d_one, 0, sizeof(S->d_one));
    S->d_sz = 0;
    memset(S->vdeg, 0, sizeof(S->vdeg));
    S->support_sz = 0;
    S->hash = 0;
}

static void state_init(State *S, int n) {
    init_tables(&S->T, n);
    state_clear(S);
}

static inline int state_V(const State *S) {
    return 2 * S->E - S->shadow_sz - S->d_sz;
}

/* Exact O(1) delta shadow & delta D queries */
static inline int delta_shadow_add(const State *S, int e) {
    const int *ps = S->T.edge_p[e];
    return (S->codeg[ps[0]] == 0) + (S->codeg[ps[1]] == 0) + (S->codeg[ps[2]] == 0);
}

static inline int delta_shadow_del(const State *S, int e) {
    const int *ps = S->T.edge_p[e];
    return -((S->codeg[ps[0]] == 1) + (S->codeg[ps[1]] == 1) + (S->codeg[ps[2]] == 1));
}

static inline int delta_D_add(const State *S, int e) {
    const int *ps = S->T.edge_p[e];
    const int *op = S->T.edge_opp[e];
    uint16_t m0 = (uint16_t)(S->link_mask[ps[0]] & ~S->d_adj[op[0]]);
    uint16_t m1 = (uint16_t)(S->link_mask[ps[1]] & ~S->d_adj[op[1]]);
    uint16_t m2 = (uint16_t)(S->link_mask[ps[2]] & ~S->d_adj[op[2]]);
    return __builtin_popcount((unsigned)m0) +
           __builtin_popcount((unsigned)m1) +
           __builtin_popcount((unsigned)m2);
}

static inline int delta_D_del(const State *S, int e) {
    const int *ps = S->T.edge_p[e];
    const int *op = S->T.edge_opp[e];
    uint16_t m0 = (uint16_t)((S->link_mask[ps[0]] ^ (1u << op[0])) & S->d_one[op[0]]);
    uint16_t m1 = (uint16_t)((S->link_mask[ps[1]] ^ (1u << op[1])) & S->d_one[op[1]]);
    uint16_t m2 = (uint16_t)((S->link_mask[ps[2]] ^ (1u << op[2])) & S->d_one[op[2]]);
    return -(__builtin_popcount((unsigned)m0) +
             __builtin_popcount((unsigned)m1) +
             __builtin_popcount((unsigned)m2));
}

static inline int delta_V_add(const State *S, int e) {
    return 2 - delta_shadow_add(S, e) - delta_D_add(S, e);
}

static inline int delta_V_del(const State *S, int e) {
    return -2 - delta_shadow_del(S, e) - delta_D_del(S, e);
}

/* Exact O(E) delta viol queries */
static inline int delta_viol_add(const State *S, int e) {
    uint16_t em = S->T.edge_mask[e];
    const uint16_t *am = S->active_masks;
    const uint16_t *uc = S->u_cnt;
    int E = S->E;
    int dv = 0;
    for (int i = 0; i < E; i++) {
        uint16_t fm = am[i];
        if ((em & fm) == 0) {
            if (uc[em | fm] >= 1) dv++;
        }
    }
    return dv;
}

static inline int delta_viol_del(const State *S, int e) {
    uint16_t em = S->T.edge_mask[e];
    const uint16_t *am = S->active_masks;
    const uint16_t *uc = S->u_cnt;
    int E = S->E;
    int dv = 0;
    for (int i = 0; i < E; i++) {
        uint16_t fm = am[i];
        if ((em & fm) == 0) {
            if (uc[em | fm] >= 2) dv--;
        }
    }
    return dv;
}

static void add_edge(State *S, int e) {
    uint16_t em = S->T.edge_mask[e];
    uint16_t *am = S->active_masks;
    uint16_t *uc = S->u_cnt;
    int E = S->E;
    for (int i = 0; i < E; i++) {
        uint16_t fm = am[i];
        if ((em & fm) == 0) {
            uint16_t u = (uint16_t)(em | fm);
            if (uc[u] >= 1) S->viol++;
            uc[u]++;
        }
    }
    S->in_fam[e] = 1;
    S->active_edges[E] = e;
    S->active_masks[E] = em;
    S->pos_in_active[e] = E;
    S->E = E + 1;
    S->hash ^= S->T.edge_zobrist[e];

    /* Update vertex degrees */
    for (int k = 0; k < 3; k++) {
        int v = S->T.edge_v[e][k];
        if (S->vdeg[v] == 0) S->support_sz++;
        S->vdeg[v]++;
    }

    /* Update shadow and D(H) */
    for (int k = 0; k < 3; k++) {
        int p = S->T.edge_p[e][k];
        int x = S->T.edge_opp[e][k];
        if (S->codeg[p] == 0) S->shadow_sz++;
        S->codeg[p]++;

        uint16_t lm = S->link_mask[p];
        uint16_t xbit = (uint16_t)(1u << x);
        while (lm) {
            int z = __builtin_ctz((unsigned)lm);
            lm &= (uint16_t)(lm - 1);
            uint16_t c = ++S->d_cnt[x][z];
            S->d_cnt[z][x] = c;
            if (c == 1) {
                uint16_t zbit = (uint16_t)(1u << z);
                S->d_adj[x] |= zbit;
                S->d_one[x] |= zbit;
                S->d_adj[z] |= xbit;
                S->d_one[z] |= xbit;
                S->d_sz++;
            } else if (c == 2) {
                uint16_t zbit = (uint16_t)(1u << z);
                S->d_one[x] &= (uint16_t)~zbit;
                S->d_one[z] &= (uint16_t)~xbit;
            }
        }
        S->link_mask[p] |= xbit;
    }
}

static void del_edge(State *S, int e) {
    uint16_t em = S->T.edge_mask[e];
    int pos = S->pos_in_active[e];
    int last_idx = S->E - 1;
    int last_e = S->active_edges[last_idx];
    S->active_edges[pos] = last_e;
    S->active_masks[pos] = S->active_masks[last_idx];
    S->pos_in_active[last_e] = pos;
    S->pos_in_active[e] = -1;
    S->in_fam[e] = 0;
    S->E = last_idx;
    S->hash ^= S->T.edge_zobrist[e];

    uint16_t *am = S->active_masks;
    uint16_t *uc = S->u_cnt;
    for (int i = 0; i < last_idx; i++) {
        uint16_t fm = am[i];
        if ((em & fm) == 0) {
            uint16_t u = (uint16_t)(em | fm);
            uc[u]--;
            if (uc[u] >= 1) S->viol--;
        }
    }

    for (int k = 0; k < 3; k++) {
        int v = S->T.edge_v[e][k];
        S->vdeg[v]--;
        if (S->vdeg[v] == 0) S->support_sz--;
    }

    for (int k = 0; k < 3; k++) {
        int p = S->T.edge_p[e][k];
        int x = S->T.edge_opp[e][k];
        S->codeg[p]--;
        if (S->codeg[p] == 0) S->shadow_sz--;

        uint16_t xbit = (uint16_t)(1u << x);
        S->link_mask[p] &= (uint16_t)~xbit;
        uint16_t lm = S->link_mask[p];
        while (lm) {
            int z = __builtin_ctz((unsigned)lm);
            lm &= (uint16_t)(lm - 1);
            uint16_t c = --S->d_cnt[x][z];
            S->d_cnt[z][x] = c;
            if (c == 0) {
                uint16_t zbit = (uint16_t)(1u << z);
                S->d_adj[x] &= (uint16_t)~zbit;
                S->d_one[x] &= (uint16_t)~zbit;
                S->d_adj[z] &= (uint16_t)~xbit;
                S->d_one[z] &= (uint16_t)~xbit;
                S->d_sz--;
            } else if (c == 1) {
                uint16_t zbit = (uint16_t)(1u << z);
                S->d_one[x] |= zbit;
                S->d_one[z] |= xbit;
            }
        }
    }
}

/* From-scratch verification of state consistency; returns 0 if OK, nonzero on mismatch */
static int verify_state_internal(const State *S) {
    int n = S->T.n;
    int M = S->T.M;
    int P = S->T.P;
    int E = 0;
    int codeg[MAX_P];
    memset(codeg, 0, sizeof(codeg));
    uint16_t lmask[MAX_P];
    memset(lmask, 0, sizeof(lmask));
    uint16_t ucnt[MAX_U];
    memset(ucnt, 0, (size_t)(1u << n) * sizeof(uint16_t));
    int active[MAX_M];

    for (int e = 0; e < M; e++) {
        if (S->in_fam[e]) {
            active[E++] = e;
            for (int k = 0; k < 3; k++) {
                int p = S->T.edge_p[e][k];
                int x = S->T.edge_opp[e][k];
                codeg[p]++;
                lmask[p] |= (uint16_t)(1u << x);
            }
        }
    }
    if (E != S->E) return 1;

    int viol = 0;
    for (int i = 0; i < E; i++) {
        uint16_t m1 = S->T.edge_mask[active[i]];
        for (int j = i + 1; j < E; j++) {
            uint16_t m2 = S->T.edge_mask[active[j]];
            if ((m1 & m2) == 0) {
                uint16_t u = (uint16_t)(m1 | m2);
                if (ucnt[u] >= 1) viol++;
                ucnt[u]++;
            }
        }
    }
    if (viol != S->viol) return 2;

    int sh = 0;
    for (int p = 0; p < P; p++) {
        if (codeg[p] != S->codeg[p]) return 3;
        if (codeg[p] > 0) sh++;
        if (lmask[p] != S->link_mask[p]) return 4;
    }
    if (sh != S->shadow_sz) return 5;

    uint16_t dcnt[MAX_N][MAX_N];
    memset(dcnt, 0, sizeof(dcnt));
    for (int p = 0; p < P; p++) {
        uint16_t lm = lmask[p];
        for (int x = 0; x < n; x++) {
            if (!(lm & (1u << x))) continue;
            for (int y = x + 1; y < n; y++) {
                if (lm & (1u << y)) {
                    dcnt[x][y]++;
                    dcnt[y][x]++;
                }
            }
        }
    }
    int dsz = 0;
    for (int x = 0; x < n; x++) {
        for (int y = x + 1; y < n; y++) {
            if (dcnt[x][y] != S->d_cnt[x][y]) return 6;
            if (dcnt[x][y] > 0) dsz++;
        }
    }
    if (dsz != S->d_sz) return 7;
    return 0;
}

/* Count complete K_5 blocks in H (used for optional anti-K5 exploration) */
static int count_k5_blocks(const State *S) {
    int n = S->T.n;
    /* A 5-set S is a K_5 iff all 10 triples in S are in H.
     * Fast filter: only vertices with vdeg >= 6 can belong to a K_5. */
    int cands[MAX_N], nc = 0;
    for (int v = 0; v < n; v++) {
        if (S->vdeg[v] >= 6) cands[nc++] = v;
    }
    if (nc < 5) return 0;
    int cnt = 0;
    for (int a = 0; a < nc; a++) {
        int va = cands[a];
        for (int b = a + 1; b < nc; b++) {
            int vb = cands[b];
            int pab = S->T.pair_id[va][vb];
            if (S->codeg[pab] < 3) continue;
            uint16_t lab = S->link_mask[pab];
            for (int c = b + 1; c < nc; c++) {
                int vc = cands[c];
                if (!(lab & (1u << vc))) continue;
                int pac = S->T.pair_id[va][vc];
                int pbc = S->T.pair_id[vb][vc];
                if (S->codeg[pac] < 3 || S->codeg[pbc] < 3) continue;
                uint16_t common = (uint16_t)(lab & S->link_mask[pac] & S->link_mask[pbc]);
                /* Need two vertices vd < ve in common with {va,vd,ve},{vb,vd,ve},{vc,vd,ve} in H */
                if (__builtin_popcount((unsigned)common) < 2) continue;
                for (int d = c + 1; d < nc; d++) {
                    int vd = cands[d];
                    if (!(common & (1u << vd))) continue;
                    int pad = S->T.pair_id[va][vd];
                    int pbd = S->T.pair_id[vb][vd];
                    int pcd = S->T.pair_id[vc][vd];
                    uint16_t c2 = (uint16_t)(common & S->link_mask[pad] & S->link_mask[pbd] & S->link_mask[pcd]);
                    for (int e = d + 1; e < nc; e++) {
                        int ve = cands[e];
                        if (c2 & (1u << ve)) cnt++;
                    }
                }
            }
        }
    }
    return cnt;
}

/* Harvest management */
static void harvest_init(Harvest *H, int min_record_V) {
    memset(H, 0, sizeof(*H));
    H->best_V = -1000000;
    H->min_record_V = min_record_V;
}

static int harvest_hash_insert(Harvest *H, uint64_t h) {
    uint32_t idx = (uint32_t)(h & HASH_MASK);
    for (int probe = 0; probe < 64; probe++) {
        uint32_t slot = (idx + (uint32_t)probe) & HASH_MASK;
        if (!H->seen_used[slot]) {
            H->seen_used[slot] = 1;
            H->seen_hashes[slot] = h;
            return 1; /* newly inserted */
        }
        if (H->seen_hashes[slot] == h) return 0; /* already seen */
    }
    return 0;
}

static void harvest_consider(Harvest *H, const State *S, int min_E, int require_full_support) {
    if (S->viol != 0) return;
    if (S->E == 0) return;
    int V = state_V(S);
    /* ALWAYS record V > 0 regardless of min_E or full_support! */
    if (V > 0) {
        H->found_pos = 1;
        if (V > H->best_V) H->best_V = V;
        if (H->count < MAX_HARVEST) {
            Snapshot *sn = &H->items[H->count++];
            sn->V = V; sn->E = S->E; sn->shadow_sz = S->shadow_sz; sn->d_sz = S->d_sz;
            sn->hash = S->hash;
            memcpy(sn->in_fam, S->in_fam, (size_t)S->T.M);
        } else {
            /* Overwrite worst item */
            int worst = 0;
            for (int i = 1; i < H->count; i++) {
                if (H->items[i].V < H->items[worst].V) worst = i;
            }
            Snapshot *sn = &H->items[worst];
            sn->V = V; sn->E = S->E; sn->shadow_sz = S->shadow_sz; sn->d_sz = S->d_sz;
            sn->hash = S->hash;
            memcpy(sn->in_fam, S->in_fam, (size_t)S->T.M);
        }
        return;
    }

    if (S->E < min_E) return;
    if (require_full_support && S->support_sz < S->T.n) return;

    int is_new_best = (V > H->best_V);
    if (is_new_best) H->best_V = V;

    if (V < H->min_record_V && !is_new_best) return;

    if (!harvest_hash_insert(H, S->hash)) return;

    if (H->count < MAX_HARVEST) {
        Snapshot *sn = &H->items[H->count++];
        sn->V = V; sn->E = S->E; sn->shadow_sz = S->shadow_sz; sn->d_sz = S->d_sz;
        sn->hash = S->hash;
        memcpy(sn->in_fam, S->in_fam, (size_t)S->T.M);
    } else {
        /* Replace lowest-V entry if V is strictly better */
        int worst = 0;
        for (int i = 1; i < H->count; i++) {
            if (H->items[i].V < H->items[worst].V) worst = i;
        }
        if (V > H->items[worst].V) {
            Snapshot *sn = &H->items[worst];
            sn->V = V; sn->E = S->E; sn->shadow_sz = S->shadow_sz; sn->d_sz = S->d_sz;
            sn->hash = S->hash;
            memcpy(sn->in_fam, S->in_fam, (size_t)S->T.M);
        }
    }
}

/* Load an edge list into state */
static void load_edges(State *S, const uint8_t *mask_in) {
    state_clear(S);
    for (int e = 0; e < S->T.M; e++) {
        if (mask_in[e]) add_edge(S, e);
    }
}

/* Greedy repair of conflicts + greedy V-improving additions (modifies S in place) */
static void greedy_repair(State *S, Rng *rng, int min_E) {
    while (S->viol > 0 && S->E > 0) {
        /* Pick active edge with best (delta_viol, delta_V) tradeoff */
        int best_e = -1;
        double best_sc = -1e18;
        for (int i = 0; i < S->E; i++) {
            int e = S->active_edges[i];
            int dviol = delta_viol_del(S, e); /* <= 0 */
            if (dviol == 0) continue;
            int dV = delta_V_del(S, e);
            double sc = -10.0 * (double)dviol + (double)dV + 0.01 * rng_double(rng);
            if (sc > best_sc) {
                best_sc = sc;
                best_e = e;
            }
        }
        if (best_e < 0) break;
        del_edge(S, best_e);
    }
    /* Greedy V-improving strict additions */
    for (int pass = 0; pass < 32; pass++) {
        int best_e = -1;
        int best_dV = (S->E < min_E) ? -1000 : 1;
        for (int e = 0; e < S->T.M; e++) {
            if (S->in_fam[e]) continue;
            int dV = delta_V_add(S, e);
            if (dV < best_dV) continue;
            if (delta_viol_add(S, e) == 0) {
                if (dV > best_dV || (dV == best_dV && (best_e < 0 || rng_int(rng, 2) == 0))) {
                    best_dV = dV;
                    best_e = e;
                }
            }
        }
        if (best_e < 0) break;
        add_edge(S, best_e);
    }
}

/* Quick non-mutating repair probe: copies S, repairs, harvests! */
static void probe_repair_and_harvest(const State *S, Harvest *H, Rng *rng,
                                     int min_E, int require_full_support) {
    State tmp = *S;
    greedy_repair(&tmp, rng, min_E);
    harvest_consider(H, &tmp, min_E, require_full_support);
}

/* Strictly-avoiding local search to local optimum (1-add, 1-del, 1-for-1 swap, 1-for-2 / 2-for-1) */
static void strict_local_search(State *S, Harvest *H, Rng *rng,
                                int min_E, int require_full_support,
                                int do_swaps, int do_21) {
    int M = S->T.M;
    for (int iter = 0; iter < 500; iter++) {
        harvest_consider(H, S, min_E, require_full_support);
        if (H->found_pos) return;

        int improved = 0;

        /* 1. Best single-edge add (strictly avoiding) */
        int best_add = -1;
        int best_add_dV = (S->E < min_E) ? -1000 : 0;
        for (int e = 0; e < M; e++) {
            if (S->in_fam[e]) continue;
            int dV = delta_V_add(S, e);
            if (dV <= best_add_dV) continue;
            if (delta_viol_add(S, e) == 0) {
                best_add_dV = dV;
                best_add = e;
            }
        }

        /* 2. Best single-edge delete */
        int best_del = -1, best_del_dV = 0;
        if (S->E > min_E) {
            for (int i = 0; i < S->E; i++) {
                int e = S->active_edges[i];
                int dV = delta_V_del(S, e);
                if (dV > best_del_dV) {
                    if (require_full_support) {
                        int loses = 0;
                        for (int k = 0; k < 3; k++) {
                            if (S->vdeg[S->T.edge_v[e][k]] <= 1) loses = 1;
                        }
                        if (loses) continue;
                    }
                    best_del_dV = dV;
                    best_del = e;
                }
            }
        }

        if (best_add >= 0 && best_add_dV >= best_del_dV) {
            add_edge(S, best_add);
            improved = 1;
        } else if (best_del >= 0) {
            del_edge(S, best_del);
            improved = 1;
        }
        if (improved) continue;

        /* 3. Full 1-for-1 swap scan */
        if (do_swaps && S->E > 0) {
            int cur_E = S->E;
            int snap_active[MAX_M];
            memcpy(snap_active, S->active_edges, (size_t)cur_E * sizeof(int));
            int best_out = -1, best_in = -1, best_dV = 0;
            for (int i = 0; i < cur_E; i++) {
                int eo = snap_active[i];
                int dV1 = delta_V_del(S, eo);
                del_edge(S, eo);
                for (int ei = 0; ei < M; ei++) {
                    if (S->in_fam[ei] || ei == eo) continue;
                    int dV = dV1 + delta_V_add(S, ei);
                    if (dV <= best_dV) continue;
                    if (delta_viol_add(S, ei) == 0) {
                        if (require_full_support) {
                            /* Check if support preserved */
                            int ok = 1;
                            for (int k = 0; k < 3; k++) {
                                int v = S->T.edge_v[eo][k];
                                if (S->vdeg[v] == 0 && !(S->T.edge_mask[ei] & (1u << v))) {
                                    ok = 0; break;
                                }
                            }
                            if (!ok) continue;
                        }
                        best_dV = dV;
                        best_out = eo;
                        best_in = ei;
                    }
                }
                add_edge(S, eo);
                if (best_dV >= 2) break; /* early accept big jump */
            }
            if (best_out >= 0) {
                del_edge(S, best_out);
                add_edge(S, best_in);
                improved = 1;
            }
        }
        if (improved) continue;

        /* 4. Targeted 1-for-2 (del 1, add 2) and 2-for-1 (del 2, add 1) moves */
        if (do_21 && S->E >= 2) {
            int cur_E = S->E;
            int snap_active[MAX_M];
            memcpy(snap_active, S->active_edges, (size_t)cur_E * sizeof(int));

            /* 4a. 1-for-2: del eo, greedily pick top candidates e1, then best e2 */
            int trials = cur_E < 40 ? cur_E : 40;
            for (int t = 0; t < trials && !improved; t++) {
                int eo = snap_active[(cur_E <= 40) ? t : rng_int(rng, cur_E)];
                int V0 = state_V(S);
                del_edge(S, eo);
                /* Collect top 8 valid additions */
                int cands[8], cdv[8], nc = 0;
                for (int ei = 0; ei < M; ei++) {
                    if (S->in_fam[ei] || ei == eo) continue;
                    int dv = delta_V_add(S, ei);
                    if (dv < -1) continue;
                    if (delta_viol_add(S, ei) != 0) continue;
                    if (nc < 8) {
                        cands[nc] = ei; cdv[nc] = dv; nc++;
                    } else {
                        int min_i = 0;
                        for (int j = 1; j < 8; j++) if (cdv[j] < cdv[min_i]) min_i = j;
                        if (dv > cdv[min_i]) { cands[min_i] = ei; cdv[min_i] = dv; }
                    }
                }
                for (int ci = 0; ci < nc && !improved; ci++) {
                    int e1 = cands[ci];
                    add_edge(S, e1);
                    int V1 = state_V(S);
                    for (int e2 = 0; e2 < M; e2++) {
                        if (S->in_fam[e2] || e2 == eo) continue;
                        if (V1 + delta_V_add(S, e2) > V0) {
                            if (delta_viol_add(S, e2) == 0) {
                                add_edge(S, e2);
                                improved = 1;
                                break;
                            }
                        }
                    }
                    if (!improved) del_edge(S, e1);
                }
                if (!improved) add_edge(S, eo);
            }
            if (improved) continue;

            /* 4b. 2-for-1: del 2 active edges (sharing a vertex or random), add 1 */
            if (S->E > min_E) {
                int V0 = state_V(S);
                for (int t = 0; t < 40 && !improved; t++) {
                    int i1 = rng_int(rng, S->E);
                    int i2 = rng_int(rng, S->E);
                    if (i1 == i2) continue;
                    int e1 = S->active_edges[i1];
                    int e2 = S->active_edges[i2];
                    del_edge(S, e1);
                    del_edge(S, e2);
                    int V2 = state_V(S);
                    for (int ei = 0; ei < M; ei++) {
                        if (S->in_fam[ei] || ei == e1 || ei == e2) continue;
                        if (V2 + delta_V_add(S, ei) > V0) {
                            if (delta_viol_add(S, ei) == 0) {
                                if (!require_full_support || S->support_sz == S->T.n) {
                                    add_edge(S, ei);
                                    if (!require_full_support || S->support_sz == S->T.n) {
                                        improved = 1;
                                        break;
                                    }
                                    del_edge(S, ei);
                                }
                            }
                        }
                    }
                    if (!improved) {
                        add_edge(S, e2);
                        add_edge(S, e1);
                    }
                }
            }
        }
        if (!improved) break;
    }
    harvest_consider(H, S, min_E, require_full_support);
}

/* Inject a random K_5 block (delete conflicting edges, add all 10 triples of 5-set) */
static void kick_k5_inject(State *S, Rng *rng) {
    int n = S->T.n;
    if (n < 5) return;
    int verts[MAX_N];
    for (int i = 0; i < n; i++) verts[i] = i;
    for (int i = 0; i < 5; i++) {
        int j = i + rng_int(rng, n - i);
        int tmp = verts[i]; verts[i] = verts[j]; verts[j] = tmp;
    }
    int block_edges[10], nb = 0;
    for (int a = 0; a < 5; a++)
        for (int b = a + 1; b < 5; b++)
            for (int c = b + 1; c < 5; c++)
                block_edges[nb++] = S->T.edge_id[verts[a]][verts[b]][verts[c]];

    for (int i = 0; i < 10; i++) {
        if (!S->in_fam[block_edges[i]]) add_edge(S, block_edges[i]);
    }
    /* Repair conflicts preferentially deleting edges OUTSIDE the injected K_5 */
    uint8_t protect[MAX_M];
    memset(protect, 0, (size_t)S->T.M);
    for (int i = 0; i < 10; i++) protect[block_edges[i]] = 1;
    while (S->viol > 0) {
        int best_e = -1;
        double best_sc = -1e18;
        for (int i = 0; i < S->E; i++) {
            int e = S->active_edges[i];
            int dv = delta_viol_del(S, e);
            if (dv == 0) continue;
            double sc = -10.0 * (double)dv + (double)delta_V_del(S, e)
                        - (protect[e] ? 1000.0 : 0.0) + 0.01 * rng_double(rng);
            if (sc > best_sc) { best_sc = sc; best_e = e; }
        }
        if (best_e < 0) break;
        del_edge(S, best_e);
    }
}

/* Vertex-link kick: pick vertex v, drop some edges incident to v, add new incident edges */
static void kick_vertex_link(State *S, Rng *rng) {
    int n = S->T.n;
    int v = rng_int(rng, n);
    int cnt = S->T.vert_edge_cnt[v];
    /* Delete ~40% of active edges incident to v */
    for (int i = 0; i < cnt; i++) {
        int e = S->T.vert_edges[v][i];
        if (S->in_fam[e] && rng_int(rng, 5) < 2) del_edge(S, e);
    }
    /* Try adding several random edges incident to v */
    for (int t = 0; t < 12; t++) {
        int e = S->T.vert_edges[v][rng_int(rng, cnt)];
        if (!S->in_fam[e] && delta_viol_add(S, e) == 0) {
            if (delta_V_add(S, e) >= -1 || rng_int(rng, 3) == 0) add_edge(S, e);
        }
    }
}

/* Plateau walk at current V (for harvesting distinct V=0 or best-V families) */
static void plateau_walk(State *S, Harvest *H, Rng *rng, int steps,
                         int min_E, int require_full_support) {
    int M = S->T.M;
    int target_V = state_V(S);
    for (int s = 0; s < steps; s++) {
        if (H->found_pos) return;
        int move_type = rng_int(rng, 3);
        if (move_type == 0) {
            /* Try 0-delta or positive-delta add */
            int e = rng_int(rng, M);
            if (!S->in_fam[e]) {
                int dV = delta_V_add(S, e);
                if (state_V(S) + dV >= target_V && delta_viol_add(S, e) == 0) {
                    add_edge(S, e);
                    if (state_V(S) > target_V) target_V = state_V(S);
                    harvest_consider(H, S, min_E, require_full_support);
                }
            }
        } else if (move_type == 1 && S->E > min_E) {
            int e = S->active_edges[rng_int(rng, S->E)];
            int dV = delta_V_del(S, e);
            if (state_V(S) + dV >= target_V) {
                del_edge(S, e);
                if (require_full_support && S->support_sz < S->T.n) {
                    add_edge(S, e);
                } else {
                    if (state_V(S) > target_V) target_V = state_V(S);
                    harvest_consider(H, S, min_E, require_full_support);
                }
            }
        } else if (S->E > 0) {
            /* 1-for-1 plateau swap */
            int eo = S->active_edges[rng_int(rng, S->E)];
            int dV1 = delta_V_del(S, eo);
            del_edge(S, eo);
            int accepted = 0;
            for (int t = 0; t < 20; t++) {
                int ei = rng_int(rng, M);
                if (S->in_fam[ei] || ei == eo) continue;
                int dV = dV1 + delta_V_add(S, ei);
                if (state_V(S) - dV1 + dV >= target_V && delta_viol_add(S, ei) == 0) {
                    add_edge(S, ei);
                    if (!require_full_support || S->support_sz == S->T.n) {
                        accepted = 1;
                        if (state_V(S) > target_V) target_V = state_V(S);
                        harvest_consider(H, S, min_E, require_full_support);
                        break;
                    }
                    del_edge(S, ei);
                }
            }
            if (!accepted) add_edge(S, eo);
        }
    }
}

/* =========================================================================
 * EXPORTED C API FOR PYTHON CTYPES
 * ========================================================================= */

/* Standalone self-test & evaluator check: returns (E, shadow, D, viol, err_code) */
int eval_family(int n, const uint8_t *in_fam, int *out_stats) {
    State S;
    state_init(&S, n);
    load_edges(&S, in_fam);
    int err = verify_state_internal(&S);
    out_stats[0] = S.E;
    out_stats[1] = S.shadow_sz;
    out_stats[2] = S.d_sz;
    out_stats[3] = S.viol;
    out_stats[4] = state_V(&S);
    out_stats[5] = count_k5_blocks(&S);
    return err;
}

/* Stress-test all incremental delta queries against exact add/del + full recompute */
int stress_test_deltas(int n, uint64_t seed, int n_ops) {
    State S;
    state_init(&S, n);
    Rng rng;
    rng_seed(&rng, seed);
    int M = S.T.M;
    for (int i = 0; i < n_ops; i++) {
        int e = rng_int(&rng, M);
        int sh0 = S.shadow_sz, d0 = S.d_sz, v0 = S.viol, V0 = state_V(&S);
        if (!S.in_fam[e]) {
            int dsh = delta_shadow_add(&S, e);
            int dD = delta_D_add(&S, e);
            int dv = delta_viol_add(&S, e);
            int dV = delta_V_add(&S, e);
            add_edge(&S, e);
            if (S.shadow_sz - sh0 != dsh) return 101;
            if (S.d_sz - d0 != dD) return 102;
            if (S.viol - v0 != dv) return 103;
            if (state_V(&S) - V0 != dV) return 104;
        } else {
            int dsh = delta_shadow_del(&S, e);
            int dD = delta_D_del(&S, e);
            int dv = delta_viol_del(&S, e);
            int dV = delta_V_del(&S, e);
            del_edge(&S, e);
            if (S.shadow_sz - sh0 != dsh) return 201;
            if (S.d_sz - d0 != dD) return 202;
            if (S.viol - v0 != dv) return 203;
            if (state_V(&S) - V0 != dV) return 204;
        }
        if ((i & 255) == 0) {
            int err = verify_state_internal(&S);
            if (err != 0) return err;
        }
    }
    return verify_state_internal(&S);
}

/* Helper to copy Harvest out to caller arrays */
static int export_harvest(const Harvest *H, int M, int max_out,
                          uint8_t *out_fams, int *out_meta) {
    int k = H->count < max_out ? H->count : max_out;
    for (int i = 0; i < k; i++) {
        memcpy(out_fams + (size_t)i * (size_t)M, H->items[i].in_fam, (size_t)M);
        out_meta[4 * i + 0] = H->items[i].V;
        out_meta[4 * i + 1] = H->items[i].E;
        out_meta[4 * i + 2] = H->items[i].shadow_sz;
        out_meta[4 * i + 3] = H->items[i].d_sz;
    }
    return k;
}

/*
 * Algorithm 1: Penalty-Guided Simulated Annealing (with strategic oscillation,
 * 1-toggle, 1-for-1 swap, 2-for-1 / 1-for-2, K_5 block & vertex-link moves,
 * optional weighted-V exploration, optional anti-K5 pressure, and instant repair).
 */
int run_penalty_sa(
    int n,
    const uint8_t *init_fam,
    uint64_t seed,
    int total_steps,
    double t_start,
    double t_end,
    double lambda_base,
    double w_shadow,
    double w_D,
    double anti_k5_weight,
    int min_E,
    int require_full_support,
    int min_record_V,
    int max_out,
    uint8_t *out_fams,
    int *out_meta,
    int *out_summary /* [found_pos, best_V, steps_done, repairs_done] */
) {
    State S;
    state_init(&S, n);
    load_edges(&S, init_fam);
    Rng rng;
    rng_seed(&rng, seed);
    Harvest H;
    harvest_init(&H, min_record_V);

    int M = S.T.M;
    int repairs = 0;
    int cur_k5 = (anti_k5_weight > 0.0) ? count_k5_blocks(&S) : 0;

    if (S.viol == 0) harvest_consider(&H, &S, min_E, require_full_support);

    int period = total_steps / 8;
    if (period < 5000) period = 5000;
    double log_ratio = log(t_end / t_start);

    int step = 0;
    for (; step < total_steps; step++) {
        if (H.found_pos) break;

        /* Cyclic reheating temperature schedule */
        double frac = (double)(step % period) / (double)period;
        double temp = t_start * exp(log_ratio * frac);

        /* Strategic oscillation of avoidance penalty lambda:
         * oscillates between 0.55*lambda_base (tunneling) and 1.6*lambda_base (feasibility) */
        double osc = 1.0 + 0.45 * sin(2.0 * 3.141592653589793 * (double)step / (double)(period / 2));
        double lam = lambda_base * osc;

        /* Periodically recompute k5 count if anti_k5 enabled */
        if (anti_k5_weight > 0.0 && (step & 255) == 0) {
            cur_k5 = count_k5_blocks(&S);
        }

        int r = rng_int(&rng, 100);
        if (r < 72) {
            /* Single edge toggle */
            int e;
            if (S.viol > 0 && rng_int(&rng, 3) == 0 && S.E > 0) {
                /* Bias toward deleting an active edge to fix violations */
                e = S.active_edges[rng_int(&rng, S.E)];
            } else {
                e = rng_int(&rng, M);
            }
            if (!S.in_fam[e]) {
                int dsh = delta_shadow_add(&S, e);
                int dD = delta_D_add(&S, e);
                int dviol = delta_viol_add(&S, e);
                double dObj = (2.0 - w_shadow * dsh - w_D * dD) - lam * (double)dviol;
                if (dObj >= 0.0 || rng_double(&rng) < exp(dObj / temp)) {
                    add_edge(&S, e);
                }
            } else {
                if (S.E <= min_E && S.viol == 0) continue;
                int dsh = delta_shadow_del(&S, e);
                int dD = delta_D_del(&S, e);
                int dviol = delta_viol_del(&S, e);
                double dObj = (-2.0 - w_shadow * dsh - w_D * dD) - lam * (double)dviol;
                if (dObj >= 0.0 || rng_double(&rng) < exp(dObj / temp)) {
                    del_edge(&S, e);
                }
            }
        } else if (r < 92 && S.E > 0) {
            /* 1-for-1 swap (biased toward sharing a pair with eo) */
            int eo = S.active_edges[rng_int(&rng, S.E)];
            int ei;
            if (rng_int(&rng, 2) == 0) {
                int p = S.T.edge_p[eo][rng_int(&rng, 3)];
                ei = S.T.pair_edges[p][rng_int(&rng, S.T.pair_edge_cnt[p])];
            } else {
                ei = rng_int(&rng, M);
            }
            if (ei == eo || S.in_fam[ei]) continue;
            double obj0 = 2.0 * S.E - w_shadow * S.shadow_sz - w_D * S.d_sz - lam * S.viol;
            del_edge(&S, eo);
            add_edge(&S, ei);
            double obj1 = 2.0 * S.E - w_shadow * S.shadow_sz - w_D * S.d_sz - lam * S.viol;
            double dObj = obj1 - obj0;
            if (!(dObj >= 0.0 || rng_double(&rng) < exp(dObj / temp))) {
                del_edge(&S, ei);
                add_edge(&S, eo);
            }
        } else if (r < 98 && S.E >= 2) {
            /* 2-for-1 or 1-for-2 swap */
            double obj0 = 2.0 * S.E - w_shadow * S.shadow_sz - w_D * S.d_sz - lam * S.viol;
            if (rng_int(&rng, 2) == 0) {
                /* 1-for-2: del 1, add 2 */
                int eo = S.active_edges[rng_int(&rng, S.E)];
                int e1 = rng_int(&rng, M);
                int e2 = rng_int(&rng, M);
                if (e1 == e2 || e1 == eo || e2 == eo || S.in_fam[e1] || S.in_fam[e2]) continue;
                del_edge(&S, eo);
                add_edge(&S, e1);
                add_edge(&S, e2);
                double obj1 = 2.0 * S.E - w_shadow * S.shadow_sz - w_D * S.d_sz - lam * S.viol;
                double dObj = obj1 - obj0;
                if (!(dObj >= 0.0 || rng_double(&rng) < exp(dObj / temp))) {
                    del_edge(&S, e2);
                    del_edge(&S, e1);
                    add_edge(&S, eo);
                }
            } else if (S.E > min_E) {
                /* 2-for-1: del 2, add 1 */
                int i1 = rng_int(&rng, S.E);
                int i2 = rng_int(&rng, S.E);
                if (i1 == i2) continue;
                int e1 = S.active_edges[i1];
                int e2 = S.active_edges[i2];
                int ei = rng_int(&rng, M);
                if (ei == e1 || ei == e2 || S.in_fam[ei]) continue;
                del_edge(&S, e1);
                del_edge(&S, e2);
                add_edge(&S, ei);
                double obj1 = 2.0 * S.E - w_shadow * S.shadow_sz - w_D * S.d_sz - lam * S.viol;
                double dObj = obj1 - obj0;
                if (!(dObj >= 0.0 || rng_double(&rng) < exp(dObj / temp))) {
                    del_edge(&S, ei);
                    add_edge(&S, e2);
                    add_edge(&S, e1);
                }
            }
        } else {
            /* Rare structural move: anti-K5 nudge or K_5/vertex-link perturbation */
            if (anti_k5_weight > 0.0 && cur_k5 > 0 && S.E > min_E + 2) {
                /* Delete 2 random edges from high-codegree pairs to break K_5s */
                for (int t = 0; t < 2 && S.E > min_E; t++) {
                    int e = S.active_edges[rng_int(&rng, S.E)];
                    del_edge(&S, e);
                }
                cur_k5 = count_k5_blocks(&S);
            } else if (rng_int(&rng, 2) == 0) {
                State backup = S;
                kick_k5_inject(&S, &rng);
                int dV = state_V(&S) - state_V(&backup);
                if (dV < -3 && rng_double(&rng) > 0.25) S = backup;
            } else {
                State backup = S;
                kick_vertex_link(&S, &rng);
                int dV = state_V(&S) - state_V(&backup);
                if (dV < -3 && rng_double(&rng) > 0.25) S = backup;
            }
        }

        /* Check harvest / repair */
        if (S.viol == 0) {
            int V = state_V(&S);
            if (V >= H.best_V || V >= min_record_V || V > 0) {
                harvest_consider(&H, &S, min_E, require_full_support);
            }
        } else if (S.viol <= 5) {
            int V = state_V(&S);
            if (V > 0 || (V >= H.best_V + 1 && (step & 15) == 0)) {
                probe_repair_and_harvest(&S, &H, &rng, min_E, require_full_support);
                repairs++;
            }
        }

        /* Periodic polish with true (1,1) strict LS if weights were perturbed */
        if ((step + 1) % period == 0) {
            State tmp = S;
            if (tmp.viol > 0) greedy_repair(&tmp, &rng, min_E);
            strict_local_search(&tmp, &H, &rng, min_E, require_full_support, 1, 1);
            repairs++;
            if (H.found_pos) break;
        }
    }

    /* Final strict polish */
    if (!H.found_pos) {
        if (S.viol > 0) greedy_repair(&S, &rng, min_E);
        strict_local_search(&S, &H, &rng, min_E, require_full_support, 1, 1);
    }

    out_summary[0] = H.found_pos;
    out_summary[1] = H.best_V;
    out_summary[2] = step;
    out_summary[3] = repairs;
    return export_harvest(&H, M, max_out, out_fams, out_meta);
}

/*
 * Algorithm 2: Tabu Search with Adaptive Penalty & Aspiration.
 * Evaluates the ENTIRE single-edge neighborhood (all M moves) at every step!
 */
int run_tabu(
    int n,
    const uint8_t *init_fam,
    uint64_t seed,
    int total_steps,
    int base_tenure,
    double lambda_init,
    int min_E,
    int require_full_support,
    int min_record_V,
    int max_out,
    uint8_t *out_fams,
    int *out_meta,
    int *out_summary /* [found_pos, best_V, steps_done, repairs_done] */
) {
    State S;
    state_init(&S, n);
    load_edges(&S, init_fam);
    Rng rng;
    rng_seed(&rng, seed);
    Harvest H;
    harvest_init(&H, min_record_V);

    int M = S.T.M;
    int tabu_until[MAX_M];
    memset(tabu_until, 0, sizeof(tabu_until));

    double lam = lambda_init;
    int feas_streak = 0, infeas_streak = 0;
    int stale_steps = 0;
    int repairs = 0;
    int prev_best = -1000000;

    if (S.viol == 0) harvest_consider(&H, &S, min_E, require_full_support);

    int step = 0;
    for (; step < total_steps; step++) {
        if (H.found_pos) break;

        int best_e = -1;
        double best_sc = -1e18;
        int cur_V = state_V(&S);

        for (int e = 0; e < M; e++) {
            int is_tabu = (tabu_until[e] > step);
            int dV, dviol;
            if (!S.in_fam[e]) {
                dV = delta_V_add(&S, e);
                dviol = delta_viol_add(&S, e);
            } else {
                if (S.E <= min_E && S.viol == 0) continue;
                dV = delta_V_del(&S, e);
                dviol = delta_viol_del(&S, e);
            }
            int new_V = cur_V + dV;
            int new_viol = S.viol + dviol;

            /* Aspiration: always allow if strictly avoiding and beats best_V or V > 0 */
            if (is_tabu) {
                if (!(new_viol == 0 && (new_V > 0 || new_V > H.best_V))) continue;
            }
            double sc = (double)dV - lam * (double)dviol + 1e-4 * rng_double(&rng);
            if (sc > best_sc) {
                best_sc = sc;
                best_e = e;
            }
        }

        if (best_e < 0) {
            /* Fallback random edge */
            best_e = rng_int(&rng, M);
        }

        if (!S.in_fam[best_e]) add_edge(&S, best_e);
        else del_edge(&S, best_e);
        tabu_until[best_e] = step + base_tenure + rng_int(&rng, 5);

        /* Adaptive penalty */
        if (S.viol == 0) {
            feas_streak++;
            infeas_streak = 0;
            harvest_consider(&H, &S, min_E, require_full_support);
            if (feas_streak >= 15) {
                lam *= 0.85;
                if (lam < 1.2) lam = 1.2;
                feas_streak = 0;
            }
        } else {
            infeas_streak++;
            feas_streak = 0;
            if (S.viol <= 4 && state_V(&S) > 0) {
                probe_repair_and_harvest(&S, &H, &rng, min_E, require_full_support);
                repairs++;
            }
            if (infeas_streak >= 8) {
                lam *= 1.35;
                if (lam > 12.0) lam = 12.0;
                infeas_streak = 0;
            }
        }

        if (H.best_V > prev_best) {
            prev_best = H.best_V;
            stale_steps = 0;
        } else {
            stale_steps++;
        }

        /* Diversification kick if stale */
        if (stale_steps >= 400) {
            stale_steps = 0;
            /* First try strict LS polish from repaired copy */
            State tmp = S;
            if (tmp.viol > 0) greedy_repair(&tmp, &rng, min_E);
            strict_local_search(&tmp, &H, &rng, min_E, require_full_support, 1, 1);
            repairs++;
            if (H.found_pos) break;

            /* Structural kick */
            int kt = rng_int(&rng, 3);
            if (kt == 0) {
                kick_k5_inject(&S, &rng);
            } else if (kt == 1) {
                kick_vertex_link(&S, &rng);
            } else {
                /* Random 4-8 edge ruin + greedy add */
                int drops = 3 + rng_int(&rng, 6);
                for (int d = 0; d < drops && S.E > min_E; d++) {
                    del_edge(&S, S.active_edges[rng_int(&rng, S.E)]);
                }
                greedy_repair(&S, &rng, min_E);
            }
            memset(tabu_until, 0, sizeof(tabu_until));
            lam = lambda_init;
        }
    }

    if (!H.found_pos) {
        if (S.viol > 0) greedy_repair(&S, &rng, min_E);
        strict_local_search(&S, &H, &rng, min_E, require_full_support, 1, 1);
    }

    out_summary[0] = H.found_pos;
    out_summary[1] = H.best_V;
    out_summary[2] = step;
    out_summary[3] = repairs;
    return export_harvest(&H, M, max_out, out_fams, out_meta);
}

/*
 * Algorithm 3: Strictly-Avoiding Iterated Local Search (ILS) with rich kicks
 * (random ruin-recreate, K_5 block injection/deletion, vertex-link perturbation,
 * penalty-excursion + repair, and plateau walking to harvest V=0 families).
 */
int run_strict_ils(
    int n,
    const uint8_t *init_fam,
    uint64_t seed,
    int outer_iters,
    int min_E,
    int require_full_support,
    int min_record_V,
    int max_out,
    uint8_t *out_fams,
    int *out_meta,
    int *out_summary /* [found_pos, best_V, iters_done, plateau_steps] */
) {
    State S;
    state_init(&S, n);
    load_edges(&S, init_fam);
    Rng rng;
    rng_seed(&rng, seed);
    Harvest H;
    harvest_init(&H, min_record_V);

    if (S.viol > 0) greedy_repair(&S, &rng, min_E);
    strict_local_search(&S, &H, &rng, min_E, require_full_support, 1, 1);

    State best_S = S;
    int best_cur_V = state_V(&S);
    int plateau_total = 0;

    int it = 0;
    for (; it < outer_iters; it++) {
        if (H.found_pos) break;

        /* Plateau walk if at high V to collect distinct V=0 / best-V families */
        if (state_V(&S) >= best_cur_V - 1) {
            plateau_walk(&S, &H, &rng, 400, min_E, require_full_support);
            plateau_total += 400;
            if (H.found_pos) break;
        }

        State cand = (rng_int(&rng, 3) == 0) ? best_S : S;
        int kt = rng_int(&rng, 5);
        if (kt == 0) {
            /* Random ruin + greedy recreate */
            int drops = 2 + rng_int(&rng, 8);
            for (int d = 0; d < drops && cand.E > min_E; d++) {
                del_edge(&cand, cand.active_edges[rng_int(&rng, cand.E)]);
            }
            /* Add random valid edges */
            for (int t = 0; t < 20; t++) {
                int e = rng_int(&rng, cand.T.M);
                if (!cand.in_fam[e] && delta_viol_add(&cand, e) == 0) {
                    if (delta_V_add(&cand, e) >= -1) add_edge(&cand, e);
                }
            }
        } else if (kt == 1) {
            /* K_5 block injection */
            kick_k5_inject(&cand, &rng);
        } else if (kt == 2) {
            /* Vertex-link move */
            kick_vertex_link(&cand, &rng);
        } else if (kt == 3) {
            /* Penalty-guided escape: add 2..5 edges ignoring avoidance, run short ascent, then repair */
            int adds = 2 + rng_int(&rng, 4);
            for (int a = 0; a < adds; a++) {
                int best_e = -1, best_dV = -100;
                for (int t = 0; t < 30; t++) {
                    int e = rng_int(&rng, cand.T.M);
                    if (cand.in_fam[e]) continue;
                    int dV = delta_V_add(&cand, e);
                    if (dV > best_dV) { best_dV = dV; best_e = e; }
                }
                if (best_e >= 0) add_edge(&cand, best_e);
            }
            greedy_repair(&cand, &rng, min_E);
        } else {
            /* Delete a cluster around a random pair or vertex, then greedy rebuild */
            int p = rng_int(&rng, cand.T.P);
            for (int i = 0; i < cand.T.pair_edge_cnt[p]; i++) {
                int e = cand.T.pair_edges[p][i];
                if (cand.in_fam[e] && cand.E > min_E) del_edge(&cand, e);
            }
            greedy_repair(&cand, &rng, min_E);
        }

        strict_local_search(&cand, &H, &rng, min_E, require_full_support, 1, 1);
        int cV = state_V(&cand);
        if (cV >= state_V(&S) || (cV >= best_cur_V - 2 && rng_int(&rng, 3) == 0)) {
            S = cand;
        }
        if (cV > best_cur_V && (!require_full_support || cand.support_sz == n) && cand.E >= min_E) {
            best_cur_V = cV;
            best_S = cand;
        }
    }

    out_summary[0] = H.found_pos;
    out_summary[1] = H.best_V;
    out_summary[2] = it;
    out_summary[3] = plateau_total;
    return export_harvest(&H, S.T.M, max_out, out_fams, out_meta);
}

/*
 * Algorithm 4: Targeted V >= target_V violation minimization (SA + Tabu hybrid).
 * Directly minimizes viol(H) while heavily penalizing V(H) < target_V (default target_V = 1),
 * preventing relaxation to V = 0 basins. Immediately halts if viol == 0 and V >= 1.
 */
int run_min_viol_vpos(
    int n,
    const uint8_t *init_fam,
    uint64_t seed,
    int total_steps,
    int target_V,
    double v_deficit_weight,
    double t_start,
    double t_end,
    int max_out,
    uint8_t *out_fams,
    int *out_meta,
    int *out_summary /* [found_pos, min_viol_at_target, best_V_at_min_viol, steps_done] */
) {
    State S;
    state_init(&S, n);
    load_edges(&S, init_fam);
    Rng rng;
    rng_seed(&rng, seed);
    Harvest H;
    harvest_init(&H, 0);

    int M = S.T.M;
    int min_viol = 1000000;
    int best_V_at_min = -1000000;

    int period = total_steps / 8;
    if (period < 5000) period = 5000;
    double log_ratio = log(t_end / t_start);

    /* Helper macro for energy (lower is better) */
    #define VPOS_ENERGY(vv, vl) ((double)(vl) + v_deficit_weight * (double)((vv) < target_V ? (target_V - (vv)) : 0) - 0.05 * (double)((vv) > target_V ? ((vv) - target_V) : 0))

    int step = 0;
    for (; step < total_steps; step++) {
        int curV = state_V(&S);
        if (curV >= target_V) {
            if (S.viol < min_viol || (S.viol == min_viol && curV > best_V_at_min)) {
                min_viol = S.viol;
                best_V_at_min = curV;
            }
            if (S.viol == 0) {
                harvest_consider(&H, &S, 1, 0);
                if (H.found_pos) break;
            }
        } else if (S.viol == 0 && curV == 0 && S.E > 0) {
            harvest_consider(&H, &S, 1, 0);
        }

        double frac = (double)(step % period) / (double)period;
        double temp = t_start * exp(log_ratio * frac);
        double E0 = VPOS_ENERGY(curV, S.viol);

        int r = rng_int(&rng, 100);
        if (r < 72) {
            int e;
            if (S.viol > 0 && rng_int(&rng, 3) == 0 && S.E > 0) {
                e = S.active_edges[rng_int(&rng, S.E)];
            } else {
                e = rng_int(&rng, M);
            }
            if (!S.in_fam[e]) {
                int nV = curV + delta_V_add(&S, e);
                int nvl = S.viol + delta_viol_add(&S, e);
                double dE = VPOS_ENERGY(nV, nvl) - E0;
                if (dE <= 0.0 || rng_double(&rng) < exp(-dE / temp)) {
                    add_edge(&S, e);
                }
            } else {
                if (S.E <= 1) continue;
                int nV = curV + delta_V_del(&S, e);
                int nvl = S.viol + delta_viol_del(&S, e);
                double dE = VPOS_ENERGY(nV, nvl) - E0;
                if (dE <= 0.0 || rng_double(&rng) < exp(-dE / temp)) {
                    del_edge(&S, e);
                }
            }
        } else if (r < 95 && S.E > 0) {
            /* 1-for-1 swap */
            int eo = S.active_edges[rng_int(&rng, S.E)];
            int ei;
            if (rng_int(&rng, 2) == 0) {
                int p = S.T.edge_p[eo][rng_int(&rng, 3)];
                ei = S.T.pair_edges[p][rng_int(&rng, S.T.pair_edge_cnt[p])];
            } else {
                ei = rng_int(&rng, M);
            }
            if (ei == eo || S.in_fam[ei]) continue;
            del_edge(&S, eo);
            add_edge(&S, ei);
            double E1 = VPOS_ENERGY(state_V(&S), S.viol);
            double dE = E1 - E0;
            if (!(dE <= 0.0 || rng_double(&rng) < exp(-dE / temp))) {
                del_edge(&S, ei);
                add_edge(&S, eo);
            }
        } else if (S.E >= 2) {
            /* 1-for-2 or 2-for-1 move */
            if (rng_int(&rng, 2) == 0) {
                int eo = S.active_edges[rng_int(&rng, S.E)];
                int e1 = rng_int(&rng, M);
                int e2 = rng_int(&rng, M);
                if (e1 == e2 || e1 == eo || e2 == eo || S.in_fam[e1] || S.in_fam[e2]) continue;
                del_edge(&S, eo);
                add_edge(&S, e1);
                add_edge(&S, e2);
                double dE = VPOS_ENERGY(state_V(&S), S.viol) - E0;
                if (!(dE <= 0.0 || rng_double(&rng) < exp(-dE / temp))) {
                    del_edge(&S, e2);
                    del_edge(&S, e1);
                    add_edge(&S, eo);
                }
            } else {
                int i1 = rng_int(&rng, S.E);
                int i2 = rng_int(&rng, S.E);
                if (i1 == i2) continue;
                int e1 = S.active_edges[i1];
                int e2 = S.active_edges[i2];
                int ei = rng_int(&rng, M);
                if (ei == e1 || ei == e2 || S.in_fam[ei]) continue;
                del_edge(&S, e1);
                del_edge(&S, e2);
                add_edge(&S, ei);
                double dE = VPOS_ENERGY(state_V(&S), S.viol) - E0;
                if (!(dE <= 0.0 || rng_double(&rng) < exp(-dE / temp))) {
                    del_edge(&S, ei);
                    add_edge(&S, e2);
                    add_edge(&S, e1);
                }
            }
        }
    }
    #undef VPOS_ENERGY

    out_summary[0] = H.found_pos;
    out_summary[1] = min_viol;
    out_summary[2] = best_V_at_min;
    out_summary[3] = step;
    return export_harvest(&H, M, max_out, out_fams, out_meta);
}

