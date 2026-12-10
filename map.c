
#include <stdlib.h>
#include <stdio.h>
#include "bseq.h"
#include "trfx.h"
#include "map.h"
#include "trfrun.h"
#include "tr30dat.h"
#include "kthread.h"

void init_readonly(readonly_vars_t *ro_vars, trf_opt_t *opt)
{
	ro_vars->max_wrap_length = opt->max_wrap_length;
	ro_vars->alpha = opt->match;
	ro_vars->beta = opt->mismatch;
	ro_vars->delta = opt->indel;
	ro_vars->pm = opt->pm;
	ro_vars->pi = opt->pi;
	ro_vars->min_score = opt->min_score;
	ro_vars->max_period = opt->max_period;
	ro_vars->four_to_the[0] = 1;
	for (int i = 1; i <= 10; ++i)
	{
		ro_vars->four_to_the[i] = ro_vars->four_to_the[i - 1] * 4;
	}
	ro_vars->min_distance_entries = 20;
	ro_vars->min_distance_window = 20;
	ro_vars->sm = NULL;
	ro_vars->wait_data = NULL;
	ro_vars->sum_data = NULL;
	ro_vars->nts = 3;
	ro_vars->index = NULL;

	for (int i = 0; i < 10; i++)
	{
		ro_vars->tuple_size_vect[i] = 0;
	}
}


typedef struct
{
	int64_t batch_size;
	int n_processed, n_threads;
	const trf_opt_t *opt;
	bseq_file_t *fp;
	readonly_vars_t *ro_vars;
	FILE *masked_fp;
	FILE *data_file_fp;
	FILE *ngs_file_fp;
} pipeline_t;

typedef struct
{
	const pipeline_t *p;
	int n_seq;
	bseq1_t *seq;
	result_t *trf_result;
} step_t;

static void worker_for(void *worker_data, long i, int tid)
{
	(void)tid;
	step_t *step = (step_t *)worker_data;
	step->trf_result[i].result_list = NULL;
	step->trf_result[i].result_list_tail = NULL;
	step->trf_result[i] = trf(&step->seq[i], step->trf_result[i], step->p->opt, step->p->ro_vars);
	if (NULL == step->trf_result[i].result_list)
	{
		return;
	}
}

static void *worker_pipeline(void *shared, int step, void *in)
{
	int i;
	pipeline_t *p = (pipeline_t *)shared;
	if (step == 0)
	{
		step_t *s;
		s = (step_t *)calloc(1, sizeof(step_t));
		if (s == NULL)
		{
			fprintf(stderr, "Error: Memory allocation failed for step_t\n");
			return NULL;
		}
		s->seq = bseq_read(p->fp, p->batch_size, &s->n_seq);

		if (s->seq)
		{
			s->p = p;
			s->trf_result = (result_t *)calloc(s->n_seq, sizeof(result_t));
			if (!s->trf_result)
			{
				fprintf(stderr, "Error: Memory allocation failed for trf_result\n");
				free(s->seq);
				free(s);
				return NULL;
			}
			return s;
		}
		else
			free(s);
	}
	else if (step == 1)
	{

		kt_for(p->n_threads, worker_for, in, ((step_t *)in)->n_seq);
		return in;
	}
	else if (step == 2)
	{
		step_t *s = (step_t *)in;
		for (i = 0; i < s->n_seq; ++i)
		{
			trf_print_bed(s->trf_result[i].result_list, &s->seq[i], stdout);
			if (p->opt->data_file)
			{
				print_data_file(s->trf_result[i], &s->seq[i], p->opt, p->data_file_fp, i);
			}

			if (p->opt->ngs)
			{
				print_ngs_file(s->trf_result[i], &s->seq[i], p->ngs_file_fp);
			}

			if (p->opt->masked)
			{
				print_mask_file(s->trf_result[i], &s->seq[i], p->masked_fp);
			}

			free_result(s->trf_result[i]);
			free(s->seq[i].seq);
			free(s->seq[i].name);
		}
		free(s->trf_result);
		free(s->seq);
		free(s);
	}
	return 0;
}

int trf_search_file(const char *fn, const trf_opt_t *opt, long batch_size, readonly_vars_t *ro_vars)
{
	pipeline_t pl = {
		.fp = bseq_open(fn),
		.opt = opt,
		.n_threads = opt->n_threads,
		.batch_size = batch_size,
		.ro_vars = ro_vars};

	if (opt->masked)
	{
		pl.masked_fp = fopen(opt->mask_file_name, "w");

		if (!pl.masked_fp)
		{
			fprintf(stderr, "Error: Failed to open file '%s'\n", "masked_file");
			return -1;
		}
	}

	if (opt->data_file)
	{
		pl.data_file_fp = fopen(opt->data_file_name, "w");

		if (!pl.data_file_fp)
		{
			fprintf(stderr, "Error: Failed to open file '%s'\n", "data_file");
			return -1;
		}
	}

	if (opt->ngs)
	{
		pl.ngs_file_fp = fopen(opt->ngs_file_name, "w");

		if (!pl.ngs_file_fp)
		{
			fprintf(stderr, "Error: Failed to open file '%s'\n", "data_file");
			return -1;
		}
	}

	if (!pl.fp)
	{
		fprintf(stderr, "Error: Failed to open file '%s'\n", fn);
		return -1;
	}

	const int n_stages = (opt->n_threads == 1) ? 1 : 2;
	kt_pipeline(n_stages, worker_pipeline, &pl, 3);
	bseq_close(pl.fp);

	if (opt->masked)
	{
		fclose(pl.masked_fp);
	}

	if (opt->data_file)
	{
		fclose(pl.data_file_fp);
	}

	if (opt->ngs)
	{
		fclose(pl.ngs_file_fp);
	}
	return 0;
}
