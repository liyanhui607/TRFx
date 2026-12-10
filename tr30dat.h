#ifndef TR30DAT_H
#define TR30DAT_H
#include <stddef.h>
#include <stdlib.h>
#include <ctype.h>
#include <stdarg.h>
#include "trfx.h"
#include "trf_params.h"

#define TRUE 1
#define FALSE 0
#define MAXPERIOD 2000
#define MINBANDRADIUS 6
#define RECENTERCRITERION 3
#define MAXBANDWIDTH 150
#define MAXTUPLESIZES 10
#define DASH '-'
#define WITHCONSENSUS 1
#define WITHOUTCONSENSUS 0
#define SMALLDISTANCE 20
#define TAGSEP 50
#define GLOBAL 0
#define LOCAL 1
#define NUMBER_OF_PERIODS_TO_TEST 3
#define NUMBER_OF_PERIODS_INTO_SORTMULTIPLES 5
#define PERIOD_CACHE_SIZE 8
#define TUPBO_MAX_NTS 32
#define TUPBO_MAX_TUPLESZ 10

#define TRF_MAX(a, b) (((a) >= (b)) ? (a) : (b))
#define TRF_MIN(a, b) (((a) <= (b)) ? (a) : (b))
#define TRF_MAX3(a, b, c) (((a) >= (b)) ? (((a) >= (c)) ? (a) : (c)) : (((b) >= (c)) ? (b) : (c)))
#define match_ab(a, b) (ro_vars->sm[256 * ((a)) + (b)])

__attribute__((always_inline)) static inline int trf_max4(int a, int b, int c, int d)
{
	const int t1 = (a > b) ? a : b;
	const int t2 = (c > d) ? c : d;
	return (t1 > t2) ? t1 : t2;
}

#define fill_align_pair(c1, c2, l, i, j)              \
	ptrf_l_vars->align_pair.text_prime[l] = c1; \
	ptrf_l_vars->align_pair.text_secnd[l] = c2; \
	ptrf_l_vars->align_pair.index_prime[l] = i; \
	ptrf_l_vars->align_pair.index_secnd[l] = j

typedef struct result_list_t
{
	int count;
	int first;
	int last;
	int period;
	float copies;
	int size;
	int matches;
	int indels;
	int score;
	int a_count;
	int c_count;
	int g_count;
	int t_count;
	float entropy;
	char *pattern;
	struct result_list_t *next;
} result_list_t;

typedef struct
{
	result_list_t *result_list;
	result_list_t *result_list_tail;
} result_t;

typedef struct
{
	int length;
	int score;
	char *text_prime, *text_secnd;
	int *index_prime, *index_secnd;
} pair_align_t;

typedef struct
{
	char pattern[2 * (MAXPERIOD + 1)];
	int a[2 * (MAXPERIOD + 1)],
		c[2 * (MAXPERIOD + 1)],
		g[2 * (MAXPERIOD + 1)],
		t[2 * (MAXPERIOD + 1)],
		dash[2 * (MAXPERIOD + 1)],
		insert[2 * (MAXPERIOD + 1)],
		letters[2 * (MAXPERIOD + 1)],
		total[2 * (MAXPERIOD + 1)];
} cons_data_t;

typedef struct best_period_list_element_t
{
	int index_high;
	int index_low;
	int best1;
	int best2;
	int best3;
	int best4;
	int best5;
	struct best_period_list_element_t *next;
} best_period_list_element_t;

typedef struct
{
	int location;
	int size;
} distance_entry_t;

typedef struct
{
	unsigned char waiting_time_criteria;
	short k_run_sums_criteria;
	int lo_d_range, hi_d_range;
	int num_entries, num_matches;
	int low_index, high_index;
	int linked;
	int link_down, link_up;
	distance_entry_t *entry;
} distance_list_t;

typedef struct
{
	int index;
	int end;
	int score;
} distance_seen_array_element_t;

typedef struct
{
	int location, previous, code;
} history_entry_t;

typedef struct period_cache_t
{
	int cached_lower_index[PERIOD_CACHE_SIZE];
	int cached_length[PERIOD_CACHE_SIZE];
	int cached_top_periods[PERIOD_CACHE_SIZE][5];
	int lru_counter[PERIOD_CACHE_SIZE];
	int valid[PERIOD_CACHE_SIZE];
} period_cache_t;

typedef struct
{
	int **s_matrix;
	__attribute__((aligned(64))) int diag[MAXBANDWIDTH + 1];
	__attribute__((aligned(64))) int up[MAXBANDWIDTH + 1];
	int *band_center;
	unsigned char *sequence;
	int rows;
	int max_real_row;
	int max_row;
	int max_col;
	int max_score;

	char cacheline_pad0[64 - (sizeof(int) * 5) % 64];

	__attribute__((aligned(64))) unsigned char ec[2 * (MAXPERIOD + 1)];
	int seq_length;
	int class_length;
	int cons_class_length;
	double copy_number;
	int max_distance;
	int max_pattern_size;
	unsigned int max_wrap_length;
	int min_size;

	pair_align_t align_pair;
	cons_data_t *consensus;

	int output_count;
	int counter_in_seq;
	int top_tag;
	int *tag;
	distance_entry_t *distance_entries;
	distance_list_t *distance;
	distance_seen_array_element_t *distance_seen_array;
	int tup_max_dist[MAXTUPLESIZES + 1];
	int tuple_code[MAXTUPLESIZES + 1];
	int *tuple_hash[MAXTUPLESIZES + 1];
	int history_size[MAXTUPLESIZES + 1];
	int next_free_history_index[MAXTUPLESIZES + 1];
	history_entry_t *history_mat[MAXTUPLESIZES + 1];
	int *sort_multiples;
	int *statistics_distance;
	best_period_list_element_t best_period_list[1];
	int max_real_col;
	period_cache_t period_cache;

	int gpu_min_pattern_len;

} trf_local_vars_t;

__attribute__((format(printf, 1, 2))) static inline void trf_message(const char *format, ...)
{
	va_list argp;
	if (format == NULL)
		return;
	va_start(argp, format);
	va_end(argp);
}

extern unsigned char wait_data_80[];
extern short sum_data_80[];
extern unsigned char wait_data_75[];
extern short sum_data_75[];


void print_error(const char *error_text);
void init_sm(signed char match, signed char mismatch, readonly_vars_t *ro_vars);
void init_and_fill_coin_toss_stats2000_with_4_tuple_sizes(readonly_vars_t *ro_vars);
void init_index(readonly_vars_t *ro_vars);
void init_best_period_list(trf_local_vars_t *ptrf_l_vars);
void free_best_period_list(trf_local_vars_t *ptrf_l_vars);
void init_distance_seen_array(trf_local_vars_t *ptrf_l_vars);
void free_distance_seen_array(trf_local_vars_t *ptrf_l_vars);
distance_list_t *new_distance_list(trf_local_vars_t *ptrf_l_vars, readonly_vars_t *ro_vars);
void clear_distance_list(distance_list_t *objptr, trf_local_vars_t *ptrf_l_vars, readonly_vars_t *ro_vars);
void init_links(trf_local_vars_t *ptrf_l_vars);
void init_distance(trf_local_vars_t *ptrf_l_vars, readonly_vars_t *ro_vars);
result_t new_tupbo(trf_local_vars_t *restrict ptrf_l_vars, result_t trf_result,
				   readonly_vars_t *restrict ro_vars);
#endif
