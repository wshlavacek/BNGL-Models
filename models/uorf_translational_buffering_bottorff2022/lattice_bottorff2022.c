/* Independent simulator for the uORF models of Bottorff et al. (2022).
 *
 * One mRNA is a line of nucleotides (numbered from 0). Each ribosome on it is one record: the
 * position of its A site, whether it is a scanning 40S or an elongating 80S, whether it holds a
 * ternary complex (TC), whether it has just terminated, and whether it is bonded to the
 * ribosome ahead (a collision). Free 40S, 60S and TC are counters. Direct Gillespie method;
 * no patterns, bonds or rules, so it shares nothing with NFsim or the BNGL file.
 *
 *   cc -O2 -o lattice lattice_bottorff2022.c -lm
 *   ./lattice T batches seed name=value ...
 * prints the simulated time, then the mean and standard error (from batches) of the rate of each
 * kind of event, /s, and of the time averages of four numbers of molecules.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define F 30 /* footprint of a 40S and of an 80S, nt */
#define MAXR 32
#define MAXE 400

typedef struct { int pos, is80, tc, term, bond; } Rib; /* bond: collided with the next one */

static double P_codons = 21, P_cap = 0.03, P_start = 0.5, P_start3 = 0, P_startm = 200,
              P_scan = 5, P_back = 0, P_elong = 5, P_stall = 0.001, P_term = 1, P_rec2 = 5,
              P_rec3 = 1000, P_recm = 1000, P_end = 1, P_front = 0, P_rear80 = 0, P_both80 = 0,
              P_both40 = 0, P_tcbind = 0.01, P_nssu = 100, P_nlsu = 100, P_ntc = 100;
static struct { const char *n; double *v; } par[] = {
    {"codons", &P_codons}, {"k_cap", &P_cap}, {"k_start_uorf2", &P_start},
    {"k_start_uorf3", &P_start3}, {"k_start_main", &P_startm}, {"k_scan", &P_scan},
    {"k_back", &P_back}, {"k_elong", &P_elong}, {"k_stall", &P_stall}, {"k_term", &P_term},
    {"k_recycle_uorf2", &P_rec2}, {"k_recycle_uorf3", &P_rec3}, {"k_recycle_main", &P_recm},
    {"k_end", &P_end}, {"k_front", &P_front}, {"k_rear80", &P_rear80}, {"k_both80", &P_both80},
    {"k_both40", &P_both40}, {"k_tc_bind", &P_tcbind}, {"n_ssu", &P_nssu}, {"n_lsu", &P_nlsu},
    {"n_tc", &P_ntc}};

enum { PROT, LOAD, INIT2, PASS2, INIT3, PASS3, TERM2, TERM3, ABORT, COLL, SCANNING, ELONGATING,
       COLLIDED, TCFREE, NOBS };
static const char *obsname[] = {"protein", "loading", "uorf2_init", "uorf2_pass", "uorf3_init",
                                "uorf3_pass", "uorf2_term", "uorf3_term", "abort", "collision",
                                "scanning", "elongating", "collided", "tc_free"};
static uint64_t s[4];
static uint64_t rot(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static double u01(void) {
    uint64_t r = rot(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rot(s[3], 45);
    return ((r >> 11) + 0.5) / 9007199254740992.0;
}
enum { E_CAP, E_TCFREE, E_TCM, E_SCAN, E_BACK, E_START, E_ELONG, E_TERM, E_RECYCLE, E_ABORT,
       E_HITF, E_HITB };

int main(int argc, char **argv) {
    if (argc < 4) return 2;
    double T = atof(argv[1]);
    int nb = atoi(argv[2]);
    uint64_t z = strtoull(argv[3], 0, 10);
    for (int i = 0; i < 4; i++) {
        z += 0x9e3779b97f4a7c15ULL;
        uint64_t x = z;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        s[i] = x ^ (x >> 31);
    }
    for (int a = 4; a < argc; a++) {
        char *eq = strchr(argv[a], '=');
        int ok = 0;
        for (size_t j = 0; eq && j < sizeof par / sizeof *par; j++)
            if (strlen(par[j].n) == (size_t)(eq - argv[a]) && !strncmp(par[j].n, argv[a], eq - argv[a]))
{
                char *end;
                *par[j].v = strtod(eq + 1, &end);
                ok = end != eq + 1 && !*end;
            }
        if (!ok) { fprintf(stderr, "bad parameter %s\n", argv[a]); return 2; }
    }
    const int s2 = 25, e2 = s2 + 3 * (int)P_codons, stall = e2 - 3, s3 = e2 + 6, e3 = e2 + 15,
              sm = e2 + 141, em = e2 + 186, L = e2 + 189, e1 = 23;
    if (P_codons < 1 || L / F + 2 > MAXR) { fprintf(stderr, "bad number of codons\n"); return 2; }
    Rib r[MAXR];
    int n = 0, blocked = 0;
    int ssu0 = (int)P_nssu, ssut = 0, lsu = (int)P_nlsu, tc = (int)P_ntc;
    double t = 0, tb = 0, dt = T / nb, sum[NOBS] = {0}, sq[NOBS] = {0};
    double c[NOBS] = {0}; /* events, or the time integral of a number, in this batch */
    int b = 0;
    while (b < nb) {
        double w[MAXE], tot = 0;
        int ev[MAXE], who[MAXE], m = 0;
#define ADD(e, i, k) do { double k_ = (k); if (k_ > 0) { w[m] = k_; ev[m] = e; who[m++] = i; tot += k_; } } while (0)
        if (!blocked && ssut > 0) ADD(E_CAP, 0, P_cap);
        ADD(E_TCFREE, 0, P_tcbind * ssu0 * tc);
        for (int i = 0; i < n; i++) {
            Rib *q = r + i, *a = i + 1 < n ? r + i + 1 : 0, *p = i ? r + i - 1 : 0;
            int x = q->pos, rear = p && p->bond, front = q->bond;
            int stop = x == e1 || x == e2 || x == e3 || x == em;
            if (q->is80) {
                double k = x == stall ? P_stall : P_elong;
                if (x == e2 || x == e3 || x == em) {
                    ADD(E_TERM, i, P_term);
                } else {
                    if (!front && (!a || a->pos > x + F + 2)) ADD(E_ELONG, i, k);
                    if (!front && a && a->pos == x + F) ADD(E_HITF, i, k);
                }
                continue;
            }
            if (!q->tc) ADD(E_TCM, i, P_tcbind * tc);
            if (!front && x < L - 1 && (!a || a->pos > x + F)) ADD(E_SCAN, i, P_scan);
            if (!front && a && a->pos == x + F && !stop) ADD(E_HITF, i, P_scan);
            if (!rear && x > 0 && (!p || p->pos < x - F)) ADD(E_BACK, i, P_back);
            if (!rear && p && p->pos == x - F && x > F && !stop) ADD(E_HITB, i, P_back);
            if (q->tc && lsu > 0 && !(rear && front)) {
                double k = x == s2 ? P_start : x == s3 ? P_start3 : x == sm ? P_startm : 0;
                ADD(E_START, i, k);
            }
            if (q->term && !q->tc) ADD(E_RECYCLE, i, x == e2 ? P_rec2 : x == e3 ? P_rec3 : x == em ? P_recm : 0);
            if (x == L - 1) ADD(E_ABORT, i, P_end);
            else if (front && rear) ADD(E_ABORT, i, p->is80 ? P_both80 : P_both40);
            else if (front) ADD(E_ABORT, i, P_front);
            else if (rear && p->is80) ADD(E_ABORT, i, P_rear80);
        }
        double now[NOBS] = {0}, next = t - log(u01()) / tot;
        for (int i = 0; i < n; i++) {
            now[r[i].is80 ? ELONGATING : SCANNING]++;
            now[COLLIDED] += r[i].bond;
        }
        now[TCFREE] = tc;
        while (b < nb && next >= tb + dt) {
            for (int o = 0; o < NOBS; o++) {
                double v = (c[o] + now[o] * (tb + dt - t)) / dt;
                sum[o] += v; sq[o] += v * v; c[o] = 0;
            }
            tb += dt; t = tb; b++;
        }
        if (b < nb)
            for (int o = SCANNING; o < NOBS; o++) c[o] += now[o] * (next - t);
        t = next;
        if (b >= nb) break;
        double y = u01() * tot;
        int j = 0;
        while (j < m - 1 && (y -= w[j]) > 0) j++;
        int i = who[j];
        Rib *q = r + i;
        switch (ev[j]) {
        case E_CAP:
            memmove(r + 1, r, n * sizeof *r);
            r[0] = (Rib){0, 0, 1, 0, 0};
            n++; blocked = 1; ssut--; c[LOAD]++;
            break;
        case E_TCFREE: ssu0--; tc--; ssut++; break;
        case E_TCM: q->tc = 1; tc--; break;
        case E_SCAN:
            if (q->pos == s2) c[PASS2]++;
            if (q->pos == s3) c[PASS3]++;
            if (i) r[i - 1].bond = 0;
            if (q->pos == F - 1) blocked = 0;
            q->pos++; q->term = 0;
            break;
        case E_BACK:
            q->bond = 0;
            if (q->pos == F) blocked = 1;
            q->pos--; q->term = 0;
            break;
        case E_START:
            if (q->pos == s2) c[INIT2]++;
            if (q->pos == s3) c[INIT3]++;
            q->is80 = 1; q->tc = 0; tc++; lsu--; q->bond = 0; q->term = 0;
            if (i) r[i - 1].bond = 0;
            break;
        case E_ELONG:
            if (i) r[i - 1].bond = 0;
            if (q->pos < F && q->pos + 3 >= F) blocked = 0;
            q->pos += 3;
            break;
        case E_TERM:
            q->is80 = 0; q->term = 1; lsu++;
            if (q->pos == em) c[PROT]++;
            if (q->pos == e2) c[TERM2]++;
            if (q->pos == e3) c[TERM3]++;
            break;
        case E_RECYCLE:
        case E_ABORT:
            if (ev[j] == E_ABORT && q->pos != L - 1) c[ABORT]++;
            if (q->tc) tc++;
            ssu0++;
            if (q->pos < F) blocked = 0;
            if (i) r[i - 1].bond = 0;
            memmove(q, q + 1, (n - i - 1) * sizeof *r);
            n--;
            break;
        case E_HITF: q->bond = 1; c[COLL]++; break;
        case E_HITB: r[i - 1].bond = 1; c[COLL]++; break;
        }
    }
    printf("time,%g\n", T);
    for (int o = 0; o < NOBS; o++) {
        double mu = sum[o] / nb, var = (sq[o] / nb - mu * mu) * nb / (nb - 1.0);
        printf("%s,%.8g,%.3g\n", obsname[o], mu, sqrt(var > 0 ? var / nb : 0));
    }
    return 0;
}
