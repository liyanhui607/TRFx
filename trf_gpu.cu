#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <cuda_runtime.h>
#include "trf_gpu.h"
#include "trf_params.h"

__global__ void update_counts_kernel(int **d_history, int *d_num, int *d_counts);

extern "C" int has_actual_gpu(void)
{
	int count = 0;
	return (cudaGetDeviceCount(&count) == cudaSuccess) && (count > 0);
}

static int cuda_failed(cudaError_t err, const char *where)
{
	if (err != cudaSuccess)
	{
		fprintf(stderr, "CUDA error: %s (code %d)\n", where, (int)err);
		return 1;
	}
	return 0;
}


__global__ void update_counts_kernel(int **d_history, int *d_num, int *d_counts)
{
	extern __shared__ int s_counts[];
	int mer2 = blockIdx.x;
	if (mer2 >= 16)
		return;

	for (int i = threadIdx.x; i < 6000; i += blockDim.x)
	{
		s_counts[i] = 0;
	}
	__syncthreads();

	int num = d_num[mer2];
	for (int idx = threadIdx.x; idx < num; idx += blockDim.x)
	{
		int current = d_history[mer2][idx];
		int j = idx - 1;

		while (j >= 0)
		{
			int dist = current - d_history[mer2][j];
			if (dist >= 6000)
				break;
			atomicAdd(&s_counts[dist], 1);
			--j;
		}
	}
	__syncthreads();

	for (int i = threadIdx.x; i < 6000; i += blockDim.x)
	{
		if (s_counts[i] > 0)
		{
			atomicAdd(&d_counts[i], s_counts[i]);
		}
	}
}

#define CUDA_FAIL() \
	do { \
		for (int cleanup_i = 0; cleanup_i < 16; ++cleanup_i) { \
			free(h_history[cleanup_i]); \
			if (temp_host[cleanup_i]) cudaFree(temp_host[cleanup_i]); \
		} \
		if (d_history) cudaFree(d_history); \
		if (d_num) cudaFree(d_num); \
		if (d_counts) cudaFree(d_counts); \
		free(h_counts); \
		free(h_counts2); \
		free(h_num); \
		return 1; \
	} while (0)

extern "C" int get_top_periods_cuda(unsigned char *h_pattern, int length, int *top_array, int h_index[256], int max_distance)
{
	int *h_counts = (int *)calloc(length, sizeof(int));
	double *h_counts2 = (double *)calloc(length, sizeof(double));
	int *h_num = (int *)calloc(16, sizeof(int));

	if (!h_counts || !h_counts2 || !h_num)
	{
		free(h_counts);
		free(h_counts2);
		free(h_num);
		return 1;
	}

	for (int i = 0; i <= length - 2; ++i)
	{
		int c1 = h_index[h_pattern[i]];
		int c2 = h_index[h_pattern[i + 1]];
		if (c1 < 0 || c2 < 0)
			continue;
		int tuple_id = (c1 << 2) + c2;
		h_num[tuple_id]++;
	}

	int *h_history[16];
	for (int i = 0; i < 16; ++i)
	{
		int alloc_size = h_num[i] > 0 ? h_num[i] : 1;
		h_history[i] = (int *)malloc(alloc_size * sizeof(int));
		if (!h_history[i])
		{
			for (int j = 0; j < i; ++j)
				free(h_history[j]);
			free(h_counts);
			free(h_counts2);
			free(h_num);
			return 1;
		}
	}

	memset(h_num, 0, 16 * sizeof(int));
	for (int i = 0; i <= length - 2; ++i)
	{
		int c1 = h_index[h_pattern[i]];
		int c2 = h_index[h_pattern[i + 1]];
		if (c1 < 0 || c2 < 0)
			continue;
		int tuple_id = (c1 << 2) + c2;
		h_history[tuple_id][h_num[tuple_id]++] = i;
	}

	int **d_history = NULL;
	int *temp_host[16] = {0};
	int *d_num = NULL, *d_counts = NULL;

	if (cuda_failed(cudaMalloc(&d_history, 16 * sizeof(int *)), "cudaMalloc d_history"))
		CUDA_FAIL();

	for (int i = 0; i < 16; ++i)
	{
		int copy_size = h_num[i] * sizeof(int);
		if (h_num[i] > 0)
		{
			if (cuda_failed(cudaMalloc(&temp_host[i], copy_size), "cudaMalloc temp_host"))
				CUDA_FAIL();
			if (cuda_failed(cudaMemcpy(temp_host[i], h_history[i], copy_size, cudaMemcpyHostToDevice), "cudaMemcpy history"))
				CUDA_FAIL();
		}
		else
		{
			if (cuda_failed(cudaMalloc(&temp_host[i], sizeof(int)), "cudaMalloc temp_host empty"))
				CUDA_FAIL();
		}
		if (cuda_failed(cudaMemcpy(&d_history[i], &temp_host[i], sizeof(int *), cudaMemcpyHostToDevice), "cudaMemcpy d_history"))
			CUDA_FAIL();
	}

	if (cuda_failed(cudaMalloc(&d_num, 16 * sizeof(int)), "cudaMalloc d_num"))
		CUDA_FAIL();
	if (cuda_failed(cudaMemcpy(d_num, h_num, 16 * sizeof(int), cudaMemcpyHostToDevice), "cudaMemcpy d_num"))
		CUDA_FAIL();

	if (cuda_failed(cudaMalloc(&d_counts, length * sizeof(int)), "cudaMalloc d_counts"))
		CUDA_FAIL();
	if (cuda_failed(cudaMemset(d_counts, 0, length * sizeof(int)), "cudaMemset d_counts"))
		CUDA_FAIL();

	update_counts_kernel<<<16, 256, 6000 * sizeof(int)>>>(d_history, d_num, d_counts);
	if (cuda_failed(cudaDeviceSynchronize(), "update_counts_kernel"))
		CUDA_FAIL();

	if (cuda_failed(cudaMemcpy(h_counts, d_counts, length * sizeof(int), cudaMemcpyDeviceToHost), "cudaMemcpy h_counts"))
		CUDA_FAIL();

	double xy_sum = 0.0, x_sum = 0.0, y_sum = 0.0, x2_sum = 0.0;
	const int valid_length = length - 2;
	for (int i = 1; i <= valid_length; ++i)
	{
		xy_sum += i * h_counts[i];
		x_sum += i;
		y_sum += h_counts[i];
		x2_sum += i * i;
	}

	const double n = valid_length;
	const double denominator = n * x2_sum - x_sum * x_sum;
	const double slope = denominator != 0 ? (n * xy_sum - x_sum * y_sum) / denominator : 0.0;

	for (int i = 1; i <= valid_length; ++i)
	{
		h_counts2[i] = h_counts[i] - i * slope;
	}

	const int end = (valid_length < max_distance) ? valid_length : max_distance;
	for (int t = 0; t < NUMBER_OF_PERIODS; ++t)
	{
		double top_val = -1.0;
		int top_ind = 0;

		for (int i = 1; i <= end; ++i)
		{
			if (h_counts2[i] > top_val)
			{
				top_val = h_counts2[i];
				top_ind = i;
			}
		}

		if (top_ind > 0)
		{
			top_array[t] = top_ind;
			h_counts2[top_ind] = -1.0;
		}
		else
		{
			top_array[t] = 0;
		}
	}

	for (int i = 0; i < 16; ++i)
	{
		free(h_history[i]);
		if (temp_host[i])
			cudaFree(temp_host[i]);
	}

	if (d_history)
		cudaFree(d_history);
	if (d_num)
		cudaFree(d_num);
	if (d_counts)
		cudaFree(d_counts);

	free(h_counts);
	free(h_counts2);
	free(h_num);

	return 0;
}

#undef CUDA_FAIL
