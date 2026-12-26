/* Gillespie simulation of ribosomes on one mRNA of any length, without BioNetGen or NFsim.

   Written from the text and Eqs. 2-8 and 16-19 of Park and Subramaniam (2019). It is used for
   the published 650-codon mRNA, whose Markov chain is too large for independent_park2019.py.

     cc -O2 -o lattice lattice_park2019.c -lm
     ./lattice length first_stall n_stall k_init k_no k_back k_front k_both burn_in time seed

   Prints full-length proteins, aborted proteins and collisions per second. The last four rate
   constants are for abortive termination: not hit, hit from the back, from the front, both.

   With a twelfth argument, "as_coded", the start region is handled as in the authors' code,
   where one rule is off by one codon. A ribosome that aborts at codon 11 and has not been hit
   from the back marks the start region as clear, even if the next ribosome is already on it,
   and it cannot abort there while the region is clear. After the first such event ribosomes
   overlap near the start, and from then on the start region is out of step: a ribosome leaves
   codon 10 only when the region is marked as blocked. This happens only if ribosomes that have
   not been hit from the back can abort near the start: in SAT, and in CAT when traffic is
   dense.  */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FOOTPRINT 10
#define MAX_RIBOSOMES 256
#define K_ELONG 10.0
#define K_TERM 1.0
#define K_STALL 0.1

static uint64_t state;

static double uniform(void) { /* splitmix64, in [0, 1) */
    uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return ((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
}

/* The ribosome exactly one footprint ahead of ribosome i, or -1. It is the next one, unless
   ribosomes overlap (as_coded). */
static int ahead(const int *codon, int i) {
    for (int j = i - 1; j >= 0 && codon[j] <= codon[i] + FOOTPRINT; j--)
        if (codon[j] == codon[i] + FOOTPRINT) return j;
    return -1;
}

int main(int argc, char **argv) {
    int as_coded = argc == 13 && !strcmp(argv[12], "as_coded");
    if (argc != 12 && !as_coded) {
        fprintf(stderr, "usage: lattice length first_stall n_stall k_init k_no k_back k_front "
                        "k_both burn_in time seed [as_coded]\n");
        return 1;
    }
    int length = atoi(argv[1]), first = atoi(argv[2]), n_stall = atoi(argv[3]);
    double k_init = atof(argv[4]), k_abort[4];
    for (int i = 0; i < 4; i++) k_abort[i] = atof(argv[5 + i]);
    double burn_in = atof(argv[9]), end = burn_in + atof(argv[10]);
    state = strtoull(argv[11], NULL, 10);
    if (length > FOOTPRINT * MAX_RIBOSOMES) return 1;

    /* ribosome 0 leads; hit[i] is 1 if ribosome i has been hit from the back; clear is the
       authors' marker of the start region */
    int codon[MAX_RIBOSOMES], hit[MAX_RIBOSOMES], n = 0, clear = 1;
    double move[MAX_RIBOSOMES], abort_[MAX_RIBOSOMES], t = 0;
    long proteins = 0, aborted = 0, collisions = 0;

    for (;;) {
        int open = n == 0 || codon[n - 1] > (as_coded ? 1 : FOOTPRINT);
        double init = open && (clear || !as_coded) ? k_init : 0, total = init;
        for (int i = 0; i < n; i++) {
            int x = codon[i], back = hit[i], j = ahead(codon, i), front = j >= 0 && hit[j];
            double k = x == length ? K_TERM
                       : x >= first && x < first + n_stall ? n_stall * K_STALL : K_ELONG;
            move[i] = front ? 0 : k; /* step, collision or termination */
            abort_[i] = k_abort[back + 2 * front];
            if (as_coded) {
                int step_open = !(i > 0 && codon[i - 1] == x + 1) && !(clear && x == FOOTPRINT);
                if (j < 0 && !step_open) move[i] = 0; /* a collision needs neither */
                if (clear && x <= FOOTPRINT + 1 && !back) abort_[i] = 0;
            }
            total += move[i] + abort_[i];
        }
        t -= log(1 - uniform()) / total;
        if (t > end) break;
        int count = t > burn_in;

        double r = uniform() * total;
        if (r < init) {
            codon[n] = 1;
            hit[n++] = 0;
            clear = 0;
            continue;
        }
        r -= init;
        int i = 0, aborts = 0;
        for (; i < n; i++) {
            if (r < move[i]) break;
            r -= move[i];
            if (r < abort_[i]) {
                aborts = 1;
                break;
            }
            r -= abort_[i];
        }
        if (i == n) continue; /* rounding */

        int j = ahead(codon, i);
        if (!aborts && codon[i] < length) {
            if (j >= 0) {
                hit[j] = 1;
                collisions += count;
            } else {
                if (codon[i]++ == FOOTPRINT) clear = 1;
                hit[i] = 0;
            }
            continue;
        }
        if (aborts) aborted += count;
        else proteins += count;
        if (aborts && !hit[i] && codon[i] <= FOOTPRINT + 1) clear = 1;
        if (j >= 0) hit[j] = 0;
        for (n--; i < n; i++) {
            codon[i] = codon[i + 1];
            hit[i] = hit[i + 1];
        }
    }
    double time = end - burn_in;
    printf("%.10g %.10g %.10g\n", proteins / time, aborted / time, collisions / time);
    return 0;
}
