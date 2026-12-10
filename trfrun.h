#ifndef TRFRUN_H
#define TRFRUN_H

#include <stdio.h>
#include "trfx.h"
#include "tr30dat.h"

void free_list(result_list_t *headptr);
int trf_print_bed(const result_list_t *head, bseq1_t *seq, FILE *fp);
void print_mask_file(result_t trf_result, bseq1_t *seq, FILE *masked_fp);
void print_data_file(result_t trf_result, bseq1_t *seq, const trf_opt_t *opt, FILE *data_file_fp, int i);
void print_ngs_file(result_t trf_result, bseq1_t *seq, FILE *dest_fp);
void free_result(result_t trf_result);
result_t trf(bseq1_t *pseq, result_t trf_result, const trf_opt_t *opt, readonly_vars_t *ro_vars);

#endif
