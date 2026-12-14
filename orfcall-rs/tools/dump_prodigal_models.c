/*
 * Reproducible packer for Prodigal 2.6.3 metagenomic training models.
 *
 * Build against an unpacked Prodigal 2.6.3 source tree:
 *   gcc -O1 -I<PRODIGAL_SRC> tools/dump_prodigal_models.c \
 *       <PRODIGAL_SRC>/metagenomic.c <PRODIGAL_SRC>/training.c \
 *       -o dump_prodigal_models -lm
 *   ./dump_prodigal_models prodigal_meta50.bin
 *   gzip -9 -c prodigal_meta50.bin > data/prodigal_meta50.bin.gz
 *
 * License: GPL-3.0-only (derived from Prodigal 2.6.3, Copyright (C) 2007-2016
 * University of Tennessee / UT-Battelle, Code Author: Doug Hyatt).
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "metagenomic.h"

static void write_u8(FILE *f, uint8_t v) { fwrite(&v, 1, 1, f); }
static void write_u16(FILE *f, uint16_t v) { fwrite(&v, 2, 1, f); }
static void write_u32(FILE *f, uint32_t v) { fwrite(&v, 4, 1, f); }
static void write_i32(FILE *f, int32_t v) { fwrite(&v, 4, 1, f); }
static void write_f64s(FILE *f, const double *p, size_t n) {
  fwrite(p, sizeof(double), n, f);
}

int main(int argc, char **argv) {
  if (argc != 2) {
    fprintf(stderr, "Usage: %s <out.bin>\n", argv[0]);
    return 1;
  }

  struct _metagenomic_bin meta[NUM_META];
  for (int i = 0; i < NUM_META; i++) {
    memset(&meta[i], 0, sizeof(struct _metagenomic_bin));
    meta[i].tinf = (struct _training *)calloc(1, sizeof(struct _training));
    if (!meta[i].tinf) {
      fprintf(stderr, "Error: out of memory\n");
      return 1;
    }
  }
  initialize_metagenomic_bins(meta);

  FILE *out = fopen(argv[1], "wb");
  if (!out) {
    perror("fopen");
    return 1;
  }

  fwrite("PM50", 1, 4, out);
  write_u32(out, 1);
  write_u32(out, NUM_META);

  const size_t mot_lens[4] = {64, 256, 1024, 4096};
  for (int i = 0; i < NUM_META; i++) {
    struct _training *t = meta[i].tinf;
    uint16_t dlen = (uint16_t)strlen(meta[i].desc);
    write_u16(out, dlen);
    fwrite(meta[i].desc, 1, dlen, out);
    write_f64s(out, &t->gc, 1);
    write_i32(out, (int32_t)t->trans_table);
    write_u8(out, (uint8_t)t->uses_sd);
    write_f64s(out, &t->st_wt, 1);
    write_f64s(out, t->bias, 3);
    write_f64s(out, t->type_wt, 3);
    write_f64s(out, t->rbs_wt, 28);
    for (int r = 0; r < 32; r++) {
      write_f64s(out, t->ups_comp[r], 4);
    }
    write_f64s(out, &t->no_mot, 1);
    write_f64s(out, t->gene_dc, 4096);
    if (t->uses_sd == 0) {
      for (int l = 0; l < 4; l++) {
        for (int s = 0; s < 4; s++) {
          write_f64s(out, t->mot_wt[l][s], mot_lens[l]);
        }
      }
    }
  }

  fclose(out);
  for (int i = 0; i < NUM_META; i++) {
    free(meta[i].tinf);
  }
  return 0;
}
