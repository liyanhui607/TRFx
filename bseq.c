#include <zlib.h>
#include <ctype.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include "bseq.h"
#include "kseq.h"
KSEQ_INIT(gzFile, gzread)

struct bseq_file_s
{
	int is_eof;
	gzFile fp;
	kseq_t *ks;
};

bseq_file_t *bseq_open(const  char *fn)
{
	bseq_file_t *fp;
	gzFile f;
	f = fn && strcmp(fn, "-") ? gzopen(fn, "r") : gzdopen(fileno(stdin), "r");
	if (f == 0)
		return 0;
	fp = (bseq_file_t *)calloc(1, sizeof(bseq_file_t));
	if (fp == NULL)
	{
		gzclose(f);
		return 0;
	}
	fp->fp = f;
	fp->ks = kseq_init(fp->fp);
	return fp;
}

void bseq_close(bseq_file_t *fp)
{
	kseq_destroy(fp->ks);
	gzclose(fp->fp);
	free(fp);
}

static unsigned char *remove_spaces(const unsigned char *input, int *new_length)
{
	if (input == NULL)
	{
		return NULL;
	}

	int length = 0;
	for (const unsigned char *p = input; *p != '\0'; p++)
	{
		if (*p != ' ')
		{
			length++;
		}
	}

	unsigned char *result = (unsigned char *)malloc((length + 1) * sizeof(unsigned char));
	if (result == NULL)
	{
		return NULL;
	}

	int i = 0;
	for (const unsigned char *p = input; *p != '\0'; p++)
	{
		if (*p == ' ')
			continue;
		if (isalpha(*p))
		{
			if (*p >= 'A' && *p <= 'Z')
			{
				result[i++] = *p;
			}
			else if (*p >= 'a' && *p <= 'z')
			{
				result[i++] = *p - 32;
			}
		}
	}
	result[i] = '\0';
	if (new_length)
	{
		*new_length = i;
	}

	return result;
}

bseq1_t *bseq_read(bseq_file_t *fp, int64_t chunk_size, int *n_seq)
{
	int64_t size = 0;
	int m, n;
	bseq1_t *seqs;
	kseq_t *ks = fp->ks;
	m = n = 0;
	seqs = 0;
	while (kseq_read(ks) >= 0)
	{
		bseq1_t *s;
		assert(ks->seq.l <= INT32_MAX);
		if (n >= m)
		{
			m = m ? m << 1 : 256;
			seqs = (bseq1_t *)realloc(seqs, m * sizeof(bseq1_t));
			if (seqs == NULL)
			{
				fprintf(stderr, "Error: memory allocation failed in bseq_read\n");
				exit(1);
			}
		}
		s = &seqs[n];
		if (ks->comment.l > 0)
		{
			size_t nl = (size_t)ks->name.l;
			size_t cl = (size_t)ks->comment.l;
			unsigned char *full = (unsigned char *)malloc(nl + cl + 2);
			if (full == NULL)
			{
				fprintf(stderr, "Error: memory allocation failed in bseq_read\n");
				exit(1);
			}
			memcpy(full, ks->name.s, nl);
			full[nl] = ' ';
			memcpy(full + nl + 1, ks->comment.s, cl);
			full[nl + cl + 1] = '\0';
			s->name = full;
		}
		else
		{
			s->name = (unsigned char *)strdup((char *)ks->name.s);
			if (s->name == NULL)
			{
				fprintf(stderr, "Error: memory allocation failed in bseq_read\n");
				exit(1);
			}
		}
		s->seq = remove_spaces(ks->seq.s, &s->l_seq);
		size += seqs[n++].l_seq;
		if (size >= chunk_size)
			break;
	}
	if (n == 0)
		fp->is_eof = 1;
	*n_seq = n;
	return seqs;
}

int bseq_eof(bseq_file_t *fp)
{
	return fp->is_eof;
}
