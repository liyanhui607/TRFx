#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>
#include "trfx.h"
#include "tr30dat.h"
#include "trfrun.h"

void free_list(result_list_t *headptr)
{
	result_list_t *nextptr;
	result_list_t *holdptr;
	nextptr = headptr;
	while (nextptr != NULL)
	{
		holdptr = nextptr;
		nextptr = nextptr->next;
		free(holdptr->pattern);
		free(holdptr);
	}
	return;
}

static int *new_tags(int length)
{
	int *p = (int *)calloc(length, sizeof(int));
	if (p == NULL)
	{
		print_error("out of mem");
		return NULL;
	}
	return (p);
}

static char *new_align_pair_text(int length)
{
	char *p = (char *)calloc(length, sizeof(char));
	if (p == NULL)
	{
		print_error("out of mem");
		return NULL;
	}
	return (p);
}

static int *new_align_pair_index(int length)
{
	int *p = (int *)calloc(length, sizeof(int));
	if (p == NULL)
	{
		print_error("out of mem");
		return NULL;
	}
	return (p);
}

int trf_print_bed(const result_list_t *head, bseq1_t *seq, FILE *fp)
{
	int n = 0, i, name_len;
	const result_list_t *p;
	for (i = 0; seq->name[i] != 0 && seq->name[i] != ' ' && seq->name[i] != '\t'; ++i)
	{
	}
	name_len = i;
	for (p = head; p; p = p->next)
	{
		fprintf(fp, "%.*s\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t%d\t%.2f\t%s\n", name_len, seq->name, p->first - 1, p->last,
				p->period, p->copies, p->matches * .01, p->indels * .01, p->score, p->entropy, p->pattern);
		++n;
	}
	return n;
}

void print_mask_file(result_t trf_result, bseq1_t *seq, FILE *masked_fp)
{
	int count, print_cr;
	int masker;
	result_list_t *list_pointer;

	if (masked_fp == NULL)
	{
		print_error("Unable to open output file for writing in MakeMaskedFile routine!");
		exit(-1);
	}

	fprintf(masked_fp, ">%s\n", seq->name);
	unsigned char *seq_data = seq->seq - 1;

	for (list_pointer = trf_result.result_list; list_pointer != NULL; list_pointer = list_pointer->next)
	{
		for (masker = list_pointer->first; masker <= list_pointer->last; masker++)
			seq_data[masker] = 'N';
	}
	print_cr = 0;
	for (count = 1; seq_data[count] != '\0'; count++)
	{
		fputc(seq_data[count], masked_fp);
		print_cr++;
		if (print_cr >= 60)
		{
			print_cr = 0;
			fputc('\n', masked_fp);
		}
	}
	fputc('\n', masked_fp);
	fputc('\n', masked_fp);

	return;
}

void print_data_file(result_t trf_result, bseq1_t *seq, const trf_opt_t *opt, FILE *data_file_fp, int i)
{
	{
		result_list_t *list_pointer;
		int char_count;
		const unsigned char *seq_data = seq->seq - 1;
		if (i == 0)
		{
			fprintf(data_file_fp, "Tandem Repeats Finder Program written by:\n\n");
			fprintf(data_file_fp, "Gary Benson\n");
			fprintf(data_file_fp, "Program in Bioinformatics\n");
			fprintf(data_file_fp, "Boston University\n");
			fprintf(data_file_fp, "Version %s\n", "4.10.0");
			i = 0;
		}

		fprintf(data_file_fp, "\n\nSequence: %s\n\n\n\nParameters: %d %d %d %d %d %d %d\n\n\n",
				seq->name, opt->match, -opt->mismatch, -opt->indel, opt->pm, opt->pi, opt->min_score, opt->max_period);

		for (list_pointer = trf_result.result_list; list_pointer != NULL; list_pointer = list_pointer->next)
		{
			fprintf(data_file_fp, "%d %d %d %.1f %d %d %d %d %d %d %d %d %.2f %s ",
					list_pointer->first, list_pointer->last, list_pointer->period,
					list_pointer->copies, list_pointer->size, list_pointer->matches,
					list_pointer->indels, list_pointer->score, list_pointer->a_count,
					list_pointer->c_count, list_pointer->g_count, list_pointer->t_count,
					list_pointer->entropy, list_pointer->pattern);
			for (char_count = list_pointer->first; char_count <= list_pointer->last; char_count++)
				fprintf(data_file_fp, "%c", seq_data[char_count]);

			fprintf(data_file_fp, "\n");
		}
	}
}

void print_ngs_file(result_t trf_result, bseq1_t *seq, FILE *dest_fp)
{
	if (trf_result.result_list == NULL)
	{
		return;
	}

	fprintf(dest_fp, "@%s\n", seq->name);
	const unsigned char *seq_data = seq->seq - 1;

	for (result_list_t *list_pointer = trf_result.result_list;
		 list_pointer != NULL;
		 list_pointer = list_pointer->next)
	{
		fprintf(dest_fp,
				"%d %d %d %.1f %d %d %d %d %d %d %d %d %.2f %s ",
				list_pointer->first, list_pointer->last, list_pointer->period,
				list_pointer->copies, list_pointer->size, list_pointer->matches,
				list_pointer->indels, list_pointer->score, list_pointer->a_count,
				list_pointer->c_count, list_pointer->g_count, list_pointer->t_count,
				list_pointer->entropy, list_pointer->pattern);

		for (int i = list_pointer->first; i <= list_pointer->last; i++)
		{
			fputc(seq_data[i], dest_fp);
		}

		const int flank_start = TRF_MAX(1, list_pointer->first - 50);
		const int flank_end = TRF_MIN(seq->l_seq, list_pointer->last + 50);

		fputc(' ', dest_fp);
		if (list_pointer->first == 1)
		{
			fputc('.', dest_fp);
		}
		else
		{
			for (int i = flank_start; i < list_pointer->first; i++)
			{
				fputc(seq_data[i], dest_fp);
			}
		}

		fputc(' ', dest_fp);
		if (list_pointer->last == seq->l_seq)
		{
			fputc('.', dest_fp);
		}
		else
		{
			for (int i = list_pointer->last + 1; i <= flank_end; i++)
			{
				fputc(seq_data[i], dest_fp);
			}
		}

		fputc('\n', dest_fp);
	}
}

void free_result(result_t trf_result)
{
	free_list(trf_result.result_list);
	trf_result.result_list = NULL;
	trf_result.result_list_tail = NULL;
}

static int interval_overlap(result_list_t *iptr, result_list_t *jptr)
{
	int beg, end, overlap;
	beg = (iptr->first > jptr->first) ? iptr->first : jptr->first;
	end = (iptr->last < jptr->last) ? iptr->last : jptr->last;
	overlap = end - beg + 1;
	return ((overlap > 0) ? overlap : 0);
}

static int is_redundant(result_list_t *iptr, result_list_t *jptr)
{

	if ((iptr->period > jptr->period) &&
		(iptr->period % jptr->period == 0) &&
		(iptr->score <= 1.1 * jptr->score))
		return 1;
	if ((iptr->period == jptr->period) &&
		(iptr->score <= jptr->score))
		return 1;

	return 0;
}

static result_list_t *remove_redundancy(result_list_t *headptr)
{
	result_list_t **ipp;
	result_list_t **jpp;
	result_list_t *iptr;
	result_list_t *jptr;
	long long i9;
	int overlap;
	int j_interval;

	if (headptr == NULL || headptr->next == NULL)
		return headptr;

	ipp = &headptr;
	iptr = *ipp;

	while (iptr != NULL)
	{

		i9 = 9LL * (long long)(iptr->last - iptr->first + 1);
		jpp = &iptr->next;
		jptr = *jpp;
		while (jptr != NULL)
		{
			overlap = interval_overlap(iptr, jptr);
			if (overlap == 0)
				break;
			if (10LL * overlap >= i9 && is_redundant(iptr, jptr))
			{
				result_list_t *dead = iptr;
				*ipp = dead->next;
				free(dead->pattern);
				free(dead);
				iptr = *ipp;
				if (iptr == NULL)
					return headptr;
				i9 = 9LL * (long long)(iptr->last - iptr->first + 1);
				jpp = &iptr->next;
				jptr = *jpp;
				continue;
			}
			j_interval = jptr->last - jptr->first + 1;
			if (10LL * overlap >= 9LL * j_interval && is_redundant(jptr, iptr))
			{
				result_list_t *dead = jptr;
				*jpp = dead->next;
				free(dead->pattern);
				free(dead);
				jptr = *jpp;
				continue;
			}
			jpp = &jptr->next;
			jptr = *jpp;
		}

		ipp = &iptr->next;
		iptr = *ipp;
	}
	return headptr;
}

static result_list_t *remove_by_size(result_list_t *headptr, int max_size)
{
	result_list_t *curr_ptr = NULL;
	result_list_t *prevptr = NULL;

	for (curr_ptr = headptr; curr_ptr != NULL;)
	{
		if (curr_ptr->period > max_size)
		{
			if (curr_ptr == headptr)
			{
				headptr = headptr->next;
				free(curr_ptr->pattern);
				free(curr_ptr);
				curr_ptr = headptr;
			}
			else
			{
				prevptr->next = curr_ptr->next;
				free(curr_ptr->pattern);
				free(curr_ptr);
				curr_ptr = prevptr->next;
			}
		}
		else
		{
			prevptr = curr_ptr;
			curr_ptr = curr_ptr->next;
		}
	}

	return headptr;
}

static result_list_t *sort_by_index_list(result_list_t *headptr)
{
	result_list_t *p, *q, *e, *tail;
	size_t insize, psize, qsize, i;
	int nmerges;
	if (headptr == NULL)
		return headptr;
	if (headptr->next == NULL)
		return headptr;
	insize = 1;
	for (;;)
	{
		p = headptr;
		headptr = NULL;
		tail = NULL;
		nmerges = 0;
		while (p != NULL)
		{
			nmerges++;
			q = p;
			psize = 0;
			for (i = 0; i < insize; i++)
			{
				psize++;
				q = q->next;
				if (q == NULL)
					break;
			}
			qsize = insize;
			while (psize > 0 || (qsize > 0 && q != NULL))
			{
				if (psize == 0)
				{
					e = q;
					q = q->next;
					qsize--;
				}
				else if (qsize == 0 || q == NULL)
				{
					e = p;
					p = p->next;
					psize--;
				}
				else if (p->first <= q->first)
				{
					e = p;
					p = p->next;
					psize--;
				}
				else
				{
					e = q;
					q = q->next;
					qsize--;
				}
				if (tail != NULL)
					tail->next = e;
				else
					headptr = e;
				tail = e;
			}
			p = q;
		}
		if (tail != NULL)
			tail->next = NULL;
		if (nmerges <= 1)
			return headptr;
		insize *= 2;
	}
}

static result_list_t *split_half(result_list_t *head)
{
	result_list_t *slow = head, *fast = head->next;
	while (fast && fast->next)
	{
		slow = slow->next;
		fast = fast->next->next;
	}
	result_list_t *second = slow->next;
	slow->next = NULL;
	return second;
}

static result_list_t *merge_asc(result_list_t *a, result_list_t *b)
{
	result_list_t dummy, *tail = &dummy;
	dummy.next = NULL;
	while (a && b)
	{
		if (a->count <= b->count)
		{
			tail->next = a;
			a = a->next;
		}
		else
		{
			tail->next = b;
			b = b->next;
		}
		tail = tail->next;
	}
	tail->next = a ? a : b;
	return dummy.next;
}

static result_list_t *merge_sort(result_list_t *head)
{
	if (!head || !head->next)
		return head;
	result_list_t *second = split_half(head);
	head = merge_sort(head);
	second = merge_sort(second);
	return merge_asc(head, second);
}

static result_list_t *sort_by_count_list(result_list_t *headptr)
{
	if (headptr == NULL)
		return headptr;
	if (headptr->next == NULL)
		return headptr;
	return merge_sort(headptr);
}

typedef struct
{
	int key;
	result_list_t *node;
} il_pair_t;

#define IL_RBITS 16
#define IL_RBUCK (1u << IL_RBITS)
#define IL_INSERT_THRESHOLD 256

static void il_insertion(il_pair_t *a, size_t n)
{
	size_t i, j;
	for (i = 1; i < n; i++)
	{
		il_pair_t x = a[i];
		for (j = i; j > 0 && a[j - 1].key > x.key; j--)
			a[j] = a[j - 1];
		a[j] = x;
	}
}

static void il_radix_pass(const il_pair_t *src, il_pair_t *dst, size_t n,
						  int shift, unsigned base, size_t *cnt)
{
	size_t i, b, sum;
	memset(cnt, 0, (IL_RBUCK + 1) * sizeof(size_t));
	for (i = 0; i < n; i++)
	{
		unsigned d = ((unsigned)((unsigned)src[i].key - base) >> shift) & (IL_RBUCK - 1);
		cnt[d]++;
	}
	sum = 0;
	for (b = 0; b < IL_RBUCK; b++)
	{
		size_t c = cnt[b];
		cnt[b] = sum;
		sum += c;
	}
	for (i = 0; i < n; i++)
	{
		unsigned d = ((unsigned)((unsigned)src[i].key - base) >> shift) & (IL_RBUCK - 1);
		dst[cnt[d]++] = src[i];
	}
}

static void il_radix(il_pair_t *a, il_pair_t *t, size_t n, size_t *cnt)
{
	size_t i;
	int min_v = a[0].key, max_v = a[0].key;
	for (i = 1; i < n; i++)
	{
		if (a[i].key < min_v)
			min_v = a[i].key;
		if (a[i].key > max_v)
			max_v = a[i].key;
	}
	{
		unsigned base = (unsigned)min_v;
		unsigned range = (unsigned)max_v - base;
		int passes = (range < IL_RBUCK) ? 1 : 2;
		il_pair_t *src = a, *dst = t;
		int p;
		for (p = 0; p < passes; p++)
		{
			il_radix_pass(src, dst, n, p * IL_RBITS, base, cnt);
			{
				il_pair_t *x = src;
				src = dst;
				dst = x;
			}
		}
		if (src != a)
			memcpy(a, src, n * sizeof(il_pair_t));
	}
}

static result_list_t *il_sort(result_list_t *h, int by_count)
{
	size_t n = 0, i;
	result_list_t *p;
	il_pair_t *a, *t;
	size_t *cnt = NULL;
	int sorted, prev;

	if (h == NULL || h->next == NULL)
		return h;

	for (p = h; p; p = p->next)
		n++;

	a = (il_pair_t *)malloc(n * sizeof(il_pair_t));
	t = (il_pair_t *)malloc(n * sizeof(il_pair_t));
	if (n >= IL_INSERT_THRESHOLD)
		cnt = (size_t *)malloc((IL_RBUCK + 1) * sizeof(size_t));

	if (a == NULL || t == NULL || (n >= IL_INSERT_THRESHOLD && cnt == NULL))
	{
		free(a);
		free(t);
		free(cnt);
		return by_count ? sort_by_count_list(h) : sort_by_index_list(h);
	}

	sorted = 1;
	i = 0;
	prev = by_count ? h->count : h->first;
	for (p = h; p; p = p->next, i++)
	{
		int k = by_count ? p->count : p->first;
		a[i].key = k;
		a[i].node = p;
		if (k < prev)
			sorted = 0;
		prev = k;
	}

	if (!sorted)
	{
		if (n < IL_INSERT_THRESHOLD)
			il_insertion(a, n);
		else
			il_radix(a, t, n, cnt);

		for (i = 0; i + 1 < n; i++)
			a[i].node->next = a[i + 1].node;
		a[n - 1].node->next = NULL;
		h = a[0].node;
	}

	free(a);
	free(t);
	free(cnt);
	return h;
}

static result_list_t *sort_by_index(result_list_t *headptr) { return il_sort(headptr, 0); }
static result_list_t *sort_by_count(result_list_t *headptr) { return il_sort(headptr, 1); }

result_t trf(bseq1_t *pseq, result_t trf_result, const trf_opt_t *opt, readonly_vars_t *ro_vars)
{
	__attribute__((aligned(64))) trf_local_vars_t trf_local_var = {0};
	trf_local_vars_t *ptrf_l_vars = &trf_local_var;
	int i;
	*ptrf_l_vars = (trf_local_vars_t){
		.output_count = 0,
		.counter_in_seq = 0,
		.min_size = 1,
	};

	ptrf_l_vars->gpu_min_pattern_len = opt->gpu_min_pattern_len;

	ptrf_l_vars->consensus = (cons_data_t *)calloc(1, sizeof(cons_data_t));
	if (!ptrf_l_vars->consensus)
	{
		print_error("Failed to allocate consensus  memory");
		exit(-1);
	}

	init_best_period_list(ptrf_l_vars);
	ptrf_l_vars->sequence = pseq->seq - 1;
	ptrf_l_vars->seq_length = pseq->l_seq;

	const int row = ptrf_l_vars->max_wrap_length = TRF_MIN(opt->max_wrap_length, (unsigned int)pseq->l_seq);
	int64_t total_bytes = (int64_t)(row + 1) * (MAXBANDWIDTH + 1) * sizeof(int);
	void *base_ptr = NULL;
	if (posix_memalign(&base_ptr, 64, total_bytes) != 0)
	{
		print_error("Failed to allocate aligned memory for S matrix ( bytes). "
					"Reduce max_wrap_length or MAXBANDWIDTH.");
		exit(-1);
	}

	ptrf_l_vars->s_matrix = (int **)malloc((row + 1) * sizeof(int *));
	if (!ptrf_l_vars->s_matrix)
	{
		print_error("Failed to allocate row pointer array for S matrix.");
		free(base_ptr);
		exit(-1);
	}

	for (int row_idx = 0; row_idx <= row; row_idx++)
	{
		ptrf_l_vars->s_matrix[row_idx] = (int *)base_ptr + row_idx * (MAXBANDWIDTH + 1);
	}
	ptrf_l_vars->s_matrix[0][0] = 1;

	ptrf_l_vars->align_pair.text_prime = new_align_pair_text(2 * row);
	ptrf_l_vars->align_pair.text_secnd = new_align_pair_text(2 * row);
	ptrf_l_vars->align_pair.index_prime = new_align_pair_index(2 * row);
	ptrf_l_vars->align_pair.index_secnd = new_align_pair_index(2 * row);
	ptrf_l_vars->max_distance = ro_vars->max_period;
	if (ptrf_l_vars->max_distance < 500)
	{
		ptrf_l_vars->max_distance = ptrf_l_vars->max_pattern_size = 500;
	}
	ptrf_l_vars->max_distance = ptrf_l_vars->max_pattern_size = TRF_MIN(ptrf_l_vars->max_distance, (int)(ptrf_l_vars->seq_length * .6));
	ptrf_l_vars->max_distance = ptrf_l_vars->max_pattern_size = TRF_MAX(ptrf_l_vars->max_distance, 200);
	ptrf_l_vars->distance = new_distance_list(ptrf_l_vars, ro_vars);
	ptrf_l_vars->tag = new_tags(ptrf_l_vars->max_distance / TAGSEP + 1);
	ptrf_l_vars->top_tag = (int)ceil(ptrf_l_vars->max_distance / TAGSEP);

	init_links(ptrf_l_vars);
	init_distance_seen_array(ptrf_l_vars);
	init_distance(ptrf_l_vars, ro_vars);
	ptrf_l_vars->statistics_distance = (int *)calloc(4 * ptrf_l_vars->max_distance, sizeof(int));
	if (ptrf_l_vars->statistics_distance == NULL)
	{
		print_error("Unable to allocate memory for ptrf_l_vars->statistics_distance array");
		exit(-3);
	}
	clear_distance_list(ptrf_l_vars->distance, ptrf_l_vars, ro_vars);
	trf_result = new_tupbo(ptrf_l_vars, trf_result, ro_vars);

	free(ptrf_l_vars->s_matrix[0]);
	free(ptrf_l_vars->s_matrix);
	free(ptrf_l_vars->statistics_distance);
	free(ptrf_l_vars->align_pair.text_prime);
	free(ptrf_l_vars->align_pair.text_secnd);
	free(ptrf_l_vars->align_pair.index_prime);
	free(ptrf_l_vars->align_pair.index_secnd);
	free(ptrf_l_vars->tag);
	free_distance_seen_array(ptrf_l_vars);
	free(ptrf_l_vars->distance_entries);
	free(ptrf_l_vars->distance);
	free(ptrf_l_vars->consensus);
	ptrf_l_vars->consensus = NULL;

	for (i = 1; i <= ro_vars->nts; i++)
	{
		free(ptrf_l_vars->tuple_hash[i]);
		free(ptrf_l_vars->history_mat[i]);
	}
	free(ptrf_l_vars->sort_multiples);

	// TRFclean
	trf_result.result_list = remove_by_size(trf_result.result_list, ro_vars->max_period);
	trf_result.result_list = sort_by_index(trf_result.result_list);
	if (!opt->redund_off)
	{
		trf_result.result_list = remove_redundancy(trf_result.result_list);
	}
	trf_result.result_list = sort_by_count(trf_result.result_list);

	free_best_period_list(ptrf_l_vars);
	return trf_result;
}
