/* Exercise the real vendored graph implementation, without replacing any graph function. */
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include "graph.h"

int main(int argc, char **argv)
{
    if (argc != 3 && argc != 5) return 2;
    FILE *input = fopen(argv[1], "r");
    if (!input) return 3;
    uint64_t nv, na;
    if (fscanf(input, "%" SCNu64 " %" SCNu64, &nv, &na) != 2) return 4;
    asmg_t *g = calloc(1, sizeof(*g));
    g->n_vtx = g->m_vtx = nv;
    g->vtx = calloc(nv, sizeof(*g->vtx));
    for (uint64_t i = 0; i < nv; ++i) {
        uint64_t id, length, coverage, deleted;
        if (fscanf(input, "%" SCNu64 " %" SCNu64 " %" SCNu64 " %" SCNu64,
                   &id, &length, &coverage, &deleted) != 4) return 5;
        g->vtx[id].len = length;
        g->vtx[id].cov = coverage;
        g->vtx[id].del = deleted;
    }
    for (uint64_t i = 0; i < na; ++i) {
        uint64_t from, to, overlap, coverage;
        if (fscanf(input, "%" SCNu64 " %" SCNu64 " %" SCNu64 " %" SCNu64,
                   &from, &to, &overlap, &coverage) != 4) return 6;
        asmg_arc_add(g, from, to, 0, overlap, 0, coverage, from > (to ^ 1));
    }
    fclose(input);
    asmg_finalize(g, 0);
    if (argc == 5) {
        uint64_t from = strtoull(argv[3], 0, 10), to = strtoull(argv[4], 0, 10);
        asmg_arc_del(g, from, to, 1);
        asmg_arc_del(g, to ^ 1, from ^ 1, 1);
    }
    unsigned round;
    for (round = 0; round < 100; ++round)
        if (!asmg_drop_tip(g, INT32_MAX, 10000, atoi(argv[2]), 0, 0)) break;
    if (round == 100) return 7;
    printf("[");
    int first = 1;
    for (uint64_t i = 0; i < nv; ++i) if (g->vtx[i].del) {
        printf("%s%" PRIu64, first ? "" : ",", i);
        first = 0;
    }
    printf("]\n");
    asmg_destroy(g);
    return 0;
}
