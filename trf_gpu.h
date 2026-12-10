#ifndef TRF_GPU_H
#define TRF_GPU_H

#ifdef __cplusplus
extern "C"
{
#endif

int has_actual_gpu(void);
int get_top_periods_cuda(unsigned char *h_pattern, int length, int *top_array, int h_index[256], int max_distance);

#ifdef __cplusplus
}
#endif

#endif
