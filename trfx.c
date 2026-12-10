#include <unistd.h>
#include <stdlib.h>
#include <stdio.h>
#include <sys/resource.h>
#include <sys/stat.h>
#include "trfx.h"
#include "map.h"
#include "tr30dat.h"
#include "misc.h"
#include "bseq.h"
#include "trf_gpu.h"
#define TRFX_VERSION "TRFx1.0"

static void lift_rlimit(void)
{
#ifdef __linux__
	struct rlimit r;
	getrlimit(RLIMIT_AS, &r);
	r.rlim_cur = r.rlim_max;
	setrlimit(RLIMIT_AS, &r);
#endif
}

static int64_t get_file_size(const char *file_name) {
	struct stat st;
	if (stat(file_name, &st) == 0) {
		return st.st_size;
	} else {
		fprintf(stderr, "Warning: Unable to get file size for %s\n", file_name);
		return 0;
	}
}

static int64_t get_available_memory(void) {
	long pages = sysconf(_SC_PHYS_PAGES);
	long page_size = sysconf(_SC_PAGE_SIZE);

	if (pages == -1 || page_size == -1) {
		fprintf(stderr, "Error: Unable to determine system memory\n");
		return 0;
	}
	return (int64_t)(pages * page_size);
}

static int64_t get_optimal_batch_size(const char *file_name) {
	int64_t free_mem = get_available_memory();
	int64_t max_mem = 1000 * 1024 * 1024 * 1024L;
	int64_t min_batch = 100 * 1024 *1024;
	int64_t safe_batch = (free_mem * 0.5);

	if (free_mem == 0) {
		fprintf(stderr, "Warning: Unable to determine available memory, using default\n");
		safe_batch = max_mem;
	}

	int64_t file_size = get_file_size(file_name);
	if (file_size > 0) {
	} else {
		fprintf(stderr, "Warning: Unable to determine file size, using max_mem\n");
		file_size = max_mem;
	}

	int64_t batch_size = safe_batch;
	if (file_size < batch_size) batch_size = file_size;
	if (max_mem < batch_size) batch_size = max_mem;

	if (batch_size < min_batch) {
		batch_size = min_batch;
	}

	return batch_size;
}

static void usage_mod(trf_opt_t opt)
{
	fprintf(stderr, "Usage: trfx [options] <in.fa>\n");
	fprintf(stderr, "Options:\n");
	fprintf(stderr, "  Parameters:\n");
	fprintf(stderr, "    -a INT     Match = matching weight [%d]\n", opt.match);
	fprintf(stderr, "    -b INT     Mismatch = mismatching penalty [%d]\n", -opt.mismatch);
	fprintf(stderr, "    -g INT     Delta = indel penalty [%d]\n", -opt.indel);
	fprintf(stderr, "    -k INT     PM = match probability (whole number; 75 or 80) [%d]\n", opt.pm);
	fprintf(stderr, "    -i INT     PI = indel probability (whole number; 10 or 20) [%d]\n", opt.pi);
	fprintf(stderr, "    -s INT     Minscore = minimum alignment score to report [%d]\n", opt.min_score);
	fprintf(stderr, "    -p INT     MaxPeriod = maximum period size to report, within [1,2000] [%d]\n", opt.max_period);
	fprintf(stderr, "    -l INT     maximum TR length expected (in millions) [%d]\n", (int)(opt.max_wrap_length*1e-6+.499));
	fprintf(stderr, "    -t INT     number of threads [%d]\n", opt.n_threads);
	fprintf(stderr, "  more output formats:\n");
	fprintf(stderr, "    -n         output in the TRF NGS format\n");
	fprintf(stderr, "    -d         output in the TRF dat format\n");
	fprintf(stderr, "    -m         output masked sequence file \n");
	fprintf(stderr, "    -r         don't eliminate redundancy  \n");
	fprintf(stderr, "    -v         print versioning information\n");
	fprintf(stderr, "Notes:\n");
	fprintf(stderr, "  * BED output format (NB: length of pattern may differ from period):\n");
	fprintf(stderr, "      ctg start end period copyNum fracMatch fracGap score entroy pattern\n");
	fprintf(stderr, "  * TRF NGS output format:\n");
	fprintf(stderr, "      start end period copyNum patLen %%Match %%Gap score %%A %%C %%G %%T entroy pattern seq\n");
	fprintf(stderr, "  * Larger -l: faster but using more memory\n");
	fprintf(stderr, "  * Smaller -b: more sensitive but slower\n");
}

int main(int argc, char *argv[])
{
	lift_rlimit();
	trf_realtime0 = real_time();
	trf_opt_t opt = {
		.gpu_min_pattern_len = 4000,
		.max_wrap_length = 12000000,
		.match = 2,
		.mismatch = -7,
		.indel = -7,
		.pm = 80,
		.pi = 10,
		.min_score = 30,
		.max_period = 500,
		.masked = 0,
		.redund_off = 0,
		.data_file = 0,
		.ngs = 0,
		.n_threads = 8,
		.ngs_file_name = "",
		.data_file_name = "",
		.mask_file_name = ""
	};

	int c;
	while ((c = getopt(argc, argv, "VvA:a:B:b:G:g:I:i:S:s:P:p:L:l:K:k:Z:z:T:t:MmNnDdRr")) >= 0) {
		switch (c) {

			case 'A': opt.match = atoi(optarg); break;
			case 'a': opt.match = atoi(optarg); break;
			case 'B': opt.mismatch = -atoi(optarg); break;
			case 'b': opt.mismatch = -atoi(optarg); break;
			case 'G': opt.indel = -atoi(optarg); break;
			case 'g': opt.indel = -atoi(optarg); break;
			case 'K': opt.pm = atoi(optarg); break;
			case 'k': opt.pm = atoi(optarg); break;
			case 'I': opt.pi = atoi(optarg); break;
			case 'i': opt.pi = atoi(optarg); break;
			case 'S': opt.min_score = atoi(optarg); break;
			case 's': opt.min_score = atoi(optarg); break;
			case 'P': opt.max_period = atoi(optarg); break;
			case 'p': opt.max_period = atoi(optarg); break;
			case 'T': opt.n_threads = atoi(optarg); break;
			case 't': opt.n_threads = atoi(optarg); break;
			case 'L': opt.max_wrap_length = atoi(optarg) * 1000000; break;
			case 'l': opt.max_wrap_length = atoi(optarg) * 1000000; break;
			case 'Z': opt.gpu_min_pattern_len = atoi(optarg); break;
			case 'M': opt.masked = 1; break;
			case 'm': opt.masked = 1; break;
			case 'N': opt.ngs = 1; break;
			case 'n': opt.ngs = 1; break;
			case 'R': opt.redund_off = 1; break;
			case 'r': opt.redund_off = 1; break;
			case 'D': opt.data_file = 1; break;
			case 'd': opt.data_file = 1; break;
			case 'V': puts(TRFX_VERSION); return 0;
			case 'v':
				puts(TRFX_VERSION);
				return 0;
		}
	}

	if (optind  >= argc) {
		usage_mod(opt);
		exit(1);
	}

	const char *input_file_name = argv[optind];
	char  tmp_str[50];
	int written = snprintf(tmp_str, sizeof(tmp_str), "%d.%d.%d.%d.%d.%d.%d",
						   opt.match, -opt.mismatch, -opt.indel,
						   opt.pm, opt.pi, opt.min_score, opt.max_period);
	if (written < 0 || (size_t)written >= sizeof(tmp_str))
	{
		fprintf(stderr, "Error: parameter string too long\n");
		exit(1);
	}
	written = snprintf(opt.mask_file_name, sizeof(opt.mask_file_name), "%s.%s.mask", input_file_name, tmp_str);
	if (written < 0 || (size_t)written >= sizeof(opt.mask_file_name))
	{
		fprintf(stderr, "Error: output path too long\n");
		exit(1);
	}
	written = snprintf(opt.data_file_name, sizeof(opt.data_file_name), "%s.%s.dat", input_file_name, tmp_str);
	if (written < 0 || (size_t)written >= sizeof(opt.data_file_name))
	{
		fprintf(stderr, "Error: output path too long\n");
		exit(1);
	}
	written = snprintf(opt.ngs_file_name, sizeof(opt.ngs_file_name), "%s.%s.ngs", input_file_name, tmp_str);
	if (written < 0 || (size_t)written >= sizeof(opt.ngs_file_name))
	{
		fprintf(stderr, "Error: output path too long\n");
		exit(1);
	}
	int64_t batch_size = get_optimal_batch_size(input_file_name);
	fprintf(stderr, "Current batch_size:  (%.2f GB)\n", batch_size / 1024.0 / 1024 / 1024);

	readonly_vars_t ro_vars;
	init_readonly(&ro_vars, &opt);
	init_sm(opt.match, opt.mismatch, &ro_vars);
	init_and_fill_coin_toss_stats2000_with_4_tuple_sizes(&ro_vars);
	init_index(&ro_vars);
	for (int i = optind; i < argc; ++i) {
		trf_search_file(argv[i], &opt, batch_size, &ro_vars);
	}

	free(ro_vars.sm);
	free(ro_vars.index);
	fprintf(stderr, "[M::%s] Version: %s\n", __func__, TRFX_VERSION);
	fprintf(stderr, "[M::%s] CMD:", __func__);
	for (int i = 0; i < argc; ++i) {
		fprintf(stderr, " %s", argv[i]);
	}
	fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec\n",
			__func__, real_time() - trf_realtime0, cpu_time());

	return 0;
}
