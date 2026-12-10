#ifndef MAP_H
#define MAP_H

#include "trfx.h"

#ifdef __cplusplus
extern "C"
{
#endif

	int trf_search_file(const char *fn, const trf_opt_t *opt, long batch_size, readonly_vars_t *ro_vars);
	void init_readonly(readonly_vars_t *ro_vars, trf_opt_t *opt);

#ifdef __cplusplus
}
#endif

#endif
