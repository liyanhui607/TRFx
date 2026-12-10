#ifndef TRFX_H
#define TRFX_H
#include <stdint.h>
#include <stdio.h>
#include <sys/types.h>
#include "bseq.h"
#include "misc.h"

typedef struct
{
	unsigned int max_wrap_length;
	signed char match;
	signed char mismatch;
	unsigned int indel;
	unsigned int pm;
	unsigned int pi;
	unsigned int min_score;
	unsigned int max_period;

	int gpu_min_pattern_len;

	int masked;
	int redund_off;
	int data_file;
	int ngs;
	char data_file_name[512];
	char ngs_file_name[512];
	char mask_file_name[512];
	int n_threads;
} trf_opt_t;

typedef struct
{
	unsigned int max_wrap_length;
	int alpha;
	int beta;
	int delta;
	int pm;
	int pi;
	int min_score;
	int max_period;

	int four_to_the[11];
	int min_distance_entries;
	int min_distance_window;
	signed char *sm;
	unsigned char *wait_data;
	short *sum_data;
	int nts;
	int *index;
	int tuple_size_vect[10];
} readonly_vars_t;



#endif
