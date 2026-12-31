#ifndef CUDA_DIFF2_KERNELS_CUH_
#define CUDA_DIFF2_KERNELS_CUH_

#include <cuda_runtime.h>
#include <vector>
#include <iostream>
#include <fstream>
#include "src/acc/acc_projector.h"
#include "src/acc/acc_projectorkernel_impl.h"
#include "src/acc/cuda/cuda_settings.h"
#include "src/acc/cuda/cuda_kernels/cuda_device_utils.cuh"


/*
 *   	DIFFERNECE-BASED KERNELS
 */

/*
 * Assuming block_sz % prefetch_fraction == 0 and prefetch_fraction < block_sz
 * Assuming block_sz % eulers_per_block == 0
 * Assuming eulers_per_block * 3 < block_sz
 */
template<bool REF3D, bool DATA3D, int block_sz, int eulers_per_block, int prefetch_fraction>
__global__ void cuda_kernel_diff2_coarse(
		XFLOAT *g_eulers,
		XFLOAT *trans_x,
		XFLOAT *trans_y,
		XFLOAT *trans_z,
		XFLOAT *g_real,
		XFLOAT *g_imag,
		AccProjectorKernel projector,
		XFLOAT *g_corr,
		XFLOAT *g_diff2s,
		int translation_num,
		int image_size
		)
{
	int tid = threadIdx.x;

	//Prefetch euler matrices
	__shared__ XFLOAT s_eulers[eulers_per_block * 9];

	int max_block_pass_euler( ceilfracf(eulers_per_block*9, block_sz) * block_sz);

	for (int i = tid; i < max_block_pass_euler; i += block_sz)
		if (i < eulers_per_block * 9)
			s_eulers[i] = g_eulers[blockIdx.x * eulers_per_block * 9 + i];


	//Setup variables
	__shared__ XFLOAT s_ref_real[block_sz/prefetch_fraction * eulers_per_block];
	__shared__ XFLOAT s_ref_imag[block_sz/prefetch_fraction * eulers_per_block];

	__shared__ XFLOAT s_real[block_sz];
	__shared__ XFLOAT s_imag[block_sz];
	__shared__ XFLOAT s_corr[block_sz];

	XFLOAT diff2s[eulers_per_block] = {0.f};

	XFLOAT tx = trans_x[tid%translation_num];
	XFLOAT ty = trans_y[tid%translation_num];
	XFLOAT tz = trans_z[tid%translation_num];

	//Step through data
	int max_block_pass_pixel( ceilfracf(image_size,block_sz) * block_sz );

	for (int init_pixel = 0; init_pixel < max_block_pass_pixel; init_pixel += block_sz/prefetch_fraction)
	{
		__syncthreads();

		//Prefetch block-fraction-wise
		if(init_pixel + tid/prefetch_fraction < image_size)
		{
			int x,y,z,xy;
			if(DATA3D)
			{
				z =  floorfracf(init_pixel + tid/prefetch_fraction, projector.imgX*projector.imgY);
				xy = (init_pixel + tid/prefetch_fraction) % (projector.imgX*projector.imgY);
				x =             xy  % projector.imgX;
				y = floorfracf( xy,   projector.imgX);
				if (z > projector.maxR)
					z -= projector.imgZ;
			}
			else
			{
				x =           ( init_pixel + tid/prefetch_fraction) % projector.imgX;
				y = floorfracf( init_pixel + tid/prefetch_fraction  , projector.imgX);
			}
			if (y > projector.maxR)
				y -= projector.imgY;

//			#pragma unroll
			for (int i = tid%prefetch_fraction; i < eulers_per_block; i += prefetch_fraction)
			{
				if(DATA3D) // if DATA3D, then REF3D as well.
					projector.project3Dmodel(
						x,y,z,
						s_eulers[i*9  ],
						s_eulers[i*9+1],
						s_eulers[i*9+2],
						s_eulers[i*9+3],
						s_eulers[i*9+4],
						s_eulers[i*9+5],
						s_eulers[i*9+6],
						s_eulers[i*9+7],
						s_eulers[i*9+8],
						s_ref_real[eulers_per_block * (tid/prefetch_fraction) + i],
						s_ref_imag[eulers_per_block * (tid/prefetch_fraction) + i]);
				else if(REF3D)
					projector.project3Dmodel(
						x,y,
						s_eulers[i*9  ],
						s_eulers[i*9+1],
						s_eulers[i*9+3],
						s_eulers[i*9+4],
						s_eulers[i*9+6],
						s_eulers[i*9+7],
						s_ref_real[eulers_per_block * (tid/prefetch_fraction) + i],
						s_ref_imag[eulers_per_block * (tid/prefetch_fraction) + i]);
				else
					projector.project2Dmodel(
						x,y,
						s_eulers[i*9  ],
						s_eulers[i*9+1],
						s_eulers[i*9+3],
						s_eulers[i*9+4],
						s_ref_real[eulers_per_block * (tid/prefetch_fraction) + i],
						s_ref_imag[eulers_per_block * (tid/prefetch_fraction) + i]);
			}
		}

		//Prefetch block-wise
		if (init_pixel % block_sz == 0 && init_pixel + tid < image_size)
		{
			s_real[tid] = g_real[init_pixel + tid];
			s_imag[tid] = g_imag[init_pixel + tid];
			s_corr[tid] = g_corr[init_pixel + tid] / 2;
		}

		__syncthreads();

		if (tid/translation_num < block_sz/translation_num) // NOTE int division A/B==C/B !=> A==C
		for (int i = tid / translation_num;
				i < block_sz/prefetch_fraction;
				i += block_sz/translation_num)
		{
			if((init_pixel + i) >= image_size) break;

			int x,y,z,xy;
			if(DATA3D)
			{
				z =  floorfracf( init_pixel + i   ,  projector.imgX*projector.imgY); //TODO optimize index extraction.
				xy =           ( init_pixel + i ) % (projector.imgX*projector.imgY);
				x =             xy  % projector.imgX;
				y = floorfracf( xy,   projector.imgX);
				if (z > projector.maxR)
					z -= projector.imgZ;
			}
			else
			{
				x =           ( init_pixel + i ) % projector.imgX;
				y = floorfracf( init_pixel + i   , projector.imgX);
			}
			if (y > projector.maxR)
				y -= projector.imgY;

			XFLOAT real, imag;

			if(DATA3D)
				translatePixel(x, y, z, tx, ty, tz, s_real[i + init_pixel % block_sz], s_imag[i + init_pixel % block_sz], real, imag);
			else
				translatePixel(x, y,    tx, ty,     s_real[i + init_pixel % block_sz], s_imag[i + init_pixel % block_sz], real, imag);


			#pragma unroll
			for (int j = 0; j < eulers_per_block; j ++)
			{
				XFLOAT diff_real =  s_ref_real[eulers_per_block * i + j] - real;
				XFLOAT diff_imag =  s_ref_imag[eulers_per_block * i + j] - imag;
				diff2s[j] += (diff_real * diff_real + diff_imag * diff_imag) * s_corr[i + init_pixel % block_sz];
			}
		}
	}

	//Set global
	#pragma unroll
	for (int i = 0; i < eulers_per_block; i ++)
		cuda_atomic_add(&g_diff2s[(blockIdx.x * eulers_per_block + i) * translation_num + tid % translation_num], diff2s[i]);
}


template<bool REF3D, bool DATA3D, int block_sz, int chunk_sz>
__global__ void cuda_kernel_diff2_fine(
		XFLOAT * __restrict__ g_eulers,
		XFLOAT * __restrict__ g_imgs_real,
		XFLOAT * __restrict__ g_imgs_imag,
		XFLOAT * __restrict__ trans_x,
		XFLOAT * __restrict__ trans_y,
		XFLOAT * __restrict__ trans_z,
		AccProjectorKernel projector,
		XFLOAT * __restrict__ g_corr_img,
		XFLOAT * __restrict__ g_diff2s,
		unsigned image_size,
		XFLOAT sum_init,
		unsigned long orientation_num,
		unsigned long translation_num,
		unsigned long todo_blocks,
		unsigned long * __restrict__ d_rot_idx,
		unsigned long * __restrict__ d_trans_idx,
		unsigned long * __restrict__ d_job_idx,
		unsigned long * __restrict__ d_job_num
		)
{
	unsigned long bid = blockIdx.x;
	unsigned tid = threadIdx.x;

	unsigned trans_num = (unsigned)d_job_num[bid];
	if (trans_num == 0) return;

	constexpr int num_warps = block_sz / 32;
	__shared__ XFLOAT warp_sums[chunk_sz][num_warps];
	__shared__ XFLOAT s_tx[chunk_sz];
	__shared__ XFLOAT s_ty[chunk_sz];
	__shared__ XFLOAT s_tz[chunk_sz];

	unsigned long job_idx = d_job_idx[bid];
	unsigned long ix = d_rot_idx[job_idx];
	unsigned long trans_idx_base = d_trans_idx[job_idx];

	if (tid < trans_num)
	{
		unsigned long iy = trans_idx_base + tid;
		s_tx[tid] = __ldg(&trans_x[iy]);
		s_ty[tid] = __ldg(&trans_y[iy]);
		if (DATA3D)
			s_tz[tid] = __ldg(&trans_z[iy]);
	}

	XFLOAT e0 = __ldg(&g_eulers[ix*9  ]);
	XFLOAT e1 = __ldg(&g_eulers[ix*9+1]);
	XFLOAT e2 = DATA3D ? __ldg(&g_eulers[ix*9+2]) : (XFLOAT)0.0;
	XFLOAT e3 = __ldg(&g_eulers[ix*9+3]);
	XFLOAT e4 = __ldg(&g_eulers[ix*9+4]);
	XFLOAT e5 = DATA3D ? __ldg(&g_eulers[ix*9+5]) : (XFLOAT)0.0;
	XFLOAT e6 = (DATA3D || REF3D) ? __ldg(&g_eulers[ix*9+6]) : (XFLOAT)0.0;
	XFLOAT e7 = (DATA3D || REF3D) ? __ldg(&g_eulers[ix*9+7]) : (XFLOAT)0.0;
	XFLOAT e8 = DATA3D ? __ldg(&g_eulers[ix*9+8]) : (XFLOAT)0.0;

	__syncthreads();

	XFLOAT sum[chunk_sz];
	#pragma unroll
	for (int itrans = 0; itrans < chunk_sz; itrans++)
		sum[itrans] = (XFLOAT)0.0;

	unsigned imgX = (unsigned)projector.imgX;
	int imgY = projector.imgY;
	unsigned imgXY = imgX * (unsigned)imgY;
	int imgZ = projector.imgZ;
	int maxR = projector.maxR;

	auto accumulate_pixel = [&](unsigned pixel, int x, int y, int z) {
		if (y > maxR)
		{
			if (y >= imgY - maxR)
				y -= imgY;
			else
				x = maxR;
		}

		XFLOAT ref_real, ref_imag;
		if (DATA3D)
			projector.project3Dmodel(x, y, z, e0, e1, e2, e3, e4, e5, e6, e7, e8, ref_real, ref_imag);
		else if (REF3D)
			projector.project3Dmodel(x, y, e0, e1, e3, e4, e6, e7, ref_real, ref_imag);
		else
			projector.project2Dmodel(x, y, e0, e1, e3, e4, ref_real, ref_imag);

		XFLOAT img_real = __ldg(&g_imgs_real[pixel]);
		XFLOAT img_imag = __ldg(&g_imgs_imag[pixel]);
		XFLOAT corr_half = (XFLOAT)0.5 * __ldg(&g_corr_img[pixel]);

		#pragma unroll
		for (int itrans = 0; itrans < chunk_sz; itrans++)
		{
			if (itrans < (int)trans_num)
			{
				XFLOAT shifted_real, shifted_imag;
				if (DATA3D)
					translatePixel(x, y, z, s_tx[itrans], s_ty[itrans], s_tz[itrans], img_real, img_imag, shifted_real, shifted_imag);
				else
					translatePixel(x, y, s_tx[itrans], s_ty[itrans], img_real, img_imag, shifted_real, shifted_imag);

				XFLOAT diff_real = ref_real - shifted_real;
				XFLOAT diff_imag = ref_imag - shifted_imag;
				sum[itrans] += (diff_real * diff_real + diff_imag * diff_imag) * corr_half;
			}
		}
	};

	if (REF3D && !DATA3D)
	{
		// 2D-tiled traversal (16 x block_sz/16, 8x4 warp sub-tiles) keeps all warps
		// in a compact 3D texture footprint for L1/TEX cache locality.
		constexpr int tileW = 16;
		constexpr int tileH = block_sz / 16;
		unsigned warp_id_t = tid >> 5;
		unsigned lane_t = tid & 31u;
		int tx_off = (int)(((warp_id_t & 1u) << 3) | (lane_t & 7u));
		int ty_off = (int)(((warp_id_t >> 1) << 2) | (lane_t >> 3));
		for (int y0 = 0; y0 < imgY; y0 += tileH)
		{
			int raw_y = y0 + ty_off;
			for (int x0 = 0; x0 < (int)imgX; x0 += tileW)
			{
				int raw_x = x0 + tx_off;
				if (raw_x < (int)imgX && raw_y < imgY)
				{
					unsigned pixel = (unsigned)raw_y * imgX + (unsigned)raw_x;
					if (pixel < image_size)
						accumulate_pixel(pixel, raw_x, raw_y, 0);
				}
				__syncthreads();
			}
		}
	}
	else
	{
		for (unsigned pixel = tid; pixel < image_size; pixel += block_sz)
		{
			int x, y, z = 0;
			if (DATA3D)
			{
				z = (int)(pixel / imgXY);
				unsigned xy = pixel - (unsigned)z * imgXY;
				y = (int)(xy / imgX);
				x = (int)(xy - (unsigned)y * imgX);
				if (z > maxR)
				{
					if (z >= imgZ - maxR)
						z -= imgZ;
					else
						x = maxR;
				}
			}
			else
			{
				y = (int)(pixel / imgX);
				x = (int)(pixel - (unsigned)y * imgX);
			}
			accumulate_pixel(pixel, x, y, z);
		}
	}

	unsigned lane = tid & 31u;
	unsigned warp_id = tid >> 5;

	#pragma unroll
	for (int itrans = 0; itrans < chunk_sz; itrans++)
	{
		if (itrans < (int)trans_num)
		{
			XFLOAT val = sum[itrans];
			#pragma unroll
			for (int offset = 16; offset > 0; offset >>= 1)
				val += __shfl_down_sync(0xffffffffu, val, offset);
			if (lane == 0)
				warp_sums[itrans][warp_id] = val;
		}
	}

	__syncthreads();

	for (unsigned itrans = warp_id; itrans < trans_num; itrans += num_warps)
	{
		XFLOAT val = (lane < (unsigned)num_warps) ? warp_sums[itrans][lane] : (XFLOAT)0.0;
		#pragma unroll
		for (int offset = 16; offset > 0; offset >>= 1)
			val += __shfl_down_sync(0xffffffffu, val, offset);
		if (lane == 0)
			g_diff2s[job_idx + itrans] += val + sum_init;
	}
}



/*
 *   	CROSS-CORRELATION-BASED KERNELS
 */

template<bool REF3D, bool DATA3D, int block_sz>
__global__ void cuda_kernel_diff2_CC_coarse(
		XFLOAT *g_eulers,
		XFLOAT *g_imgs_real,
		XFLOAT *g_imgs_imag,
		XFLOAT *g_trans_x,
		XFLOAT *g_trans_y,
		XFLOAT *g_trans_z,
		AccProjectorKernel projector,
		XFLOAT *g_corr_img,
		XFLOAT *g_diff2s,
		unsigned translation_num,
		int image_size,
		XFLOAT exp_local_sqrtXi2
		)
{

	int iorient = blockIdx.x;
	int itrans =  blockIdx.y;
	int tid = threadIdx.x;

    __shared__ XFLOAT s_weight[block_sz];
    s_weight[tid] = (XFLOAT)0.0;
	__shared__ XFLOAT s_norm[block_sz];
	s_norm[tid] = (XFLOAT)0.0;

	XFLOAT real, imag, ref_real, ref_imag;

	XFLOAT e0,e1,e2,e3,e4,e5,e6,e7,e8;
	e0 = __ldg(&g_eulers[iorient*9  ]);
	e1 = __ldg(&g_eulers[iorient*9+1]);
	e2 = __ldg(&g_eulers[iorient*9+2]);
	e3 = __ldg(&g_eulers[iorient*9+3]);
	e4 = __ldg(&g_eulers[iorient*9+4]);
	e5 = __ldg(&g_eulers[iorient*9+5]);
	e6 = __ldg(&g_eulers[iorient*9+6]);
	e7 = __ldg(&g_eulers[iorient*9+7]);
	e8 = __ldg(&g_eulers[iorient*9+8]);

	__syncthreads();

	unsigned pixel_pass_num( ceilfracf(image_size,block_sz) );
	for (unsigned pass = 0; pass < pixel_pass_num; pass++)
	{
		unsigned pixel = (pass * block_sz) + tid;

		if(pixel < image_size)
		{
			int x,y,z,xy;
			if(DATA3D)
			{
				z =  floorfracf(pixel, projector.imgX*projector.imgY);
				xy = pixel % (projector.imgX*projector.imgY);
				x =             xy  % projector.imgX;
				y = floorfracf( xy,   projector.imgX);
				if (z > projector.maxR)
				{
					if (z >= projector.imgZ - projector.maxR)
						z = z - projector.imgZ;
					else
						x = projector.maxR;
				}
			}
			else
			{
				x =             pixel % projector.imgX;
				y = floorfracf( pixel , projector.imgX);
			}
			if (y > projector.maxR)
			{
				if (y >= projector.imgY - projector.maxR)
					y = y - projector.imgY;
				else
					x = projector.maxR;
			}

			if(DATA3D)
				projector.project3Dmodel(
					x,y,z,
					e0,e1,e2,e3,e4,e5,e6,e7,e8,
					ref_real, ref_imag);
			else if(REF3D)
				projector.project3Dmodel(
					x,y,
					e0,e1,e3,e4,e6,e7,
					ref_real, ref_imag);
			else
				projector.project2Dmodel(
					x,y,
					e0,e1,e3,e4,
					ref_real, ref_imag);

			if(DATA3D)
				translatePixel(x, y, z, g_trans_x[itrans], g_trans_y[itrans], g_trans_z[itrans], g_imgs_real[pixel], g_imgs_imag[pixel], real, imag);
			else
				translatePixel(x, y,    g_trans_x[itrans], g_trans_y[itrans],                    g_imgs_real[pixel], g_imgs_imag[pixel], real, imag);

			s_weight[tid] += (ref_real * real     + ref_imag * imag)      * __ldg(&g_corr_img[pixel]);
			s_norm[tid]   += (ref_real * ref_real + ref_imag * ref_imag ) * __ldg(&g_corr_img[pixel]);
		}
		__syncthreads();
	}


	for(int j=(block_sz/2); j>0; j/=2)
	{
		if(tid<j)
		{
			s_weight[tid] += s_weight[tid+j];
			s_norm[tid]   += s_norm[tid+j];
		}
		__syncthreads();
	}
#ifdef ACC_DOUBLE_PRECISION
    cuda_atomic_add(&g_diff2s[iorient * translation_num + itrans], - ( s_weight[0] / (block_sz * sqrt(s_norm[0]))) );
    //g_diff2s[iorient * translation_num + itrans] += - ( s_weight[0] / sqrt(s_norm[0]));
#else
    cuda_atomic_add(&g_diff2s[iorient * translation_num + itrans], - ( s_weight[0] / (block_sz * sqrtf(s_norm[0]))) );
    //g_diff2s[iorient * translation_num + itrans] += - ( s_weight[0] / sqrtf(s_norm[0]));

#endif
}

template<bool REF3D, bool DATA3D, int block_sz,int chunk_sz>
__global__ void cuda_kernel_diff2_CC_fine(
		XFLOAT * __restrict__ g_eulers,
		XFLOAT * __restrict__ g_imgs_real,
		XFLOAT * __restrict__ g_imgs_imag,
		XFLOAT * __restrict__ g_trans_x,
		XFLOAT * __restrict__ g_trans_y,
		XFLOAT * __restrict__ g_trans_z,
		AccProjectorKernel projector,
		XFLOAT * __restrict__ g_corr_img,
		XFLOAT * __restrict__ g_diff2s,
		unsigned image_size,
		XFLOAT sum_init,
		XFLOAT exp_local_sqrtXi2,
		unsigned long orientation_num,
		unsigned long translation_num,
		unsigned long todo_blocks,
		unsigned long * __restrict__ d_rot_idx,
		unsigned long * __restrict__ d_trans_idx,
		unsigned long * __restrict__ d_job_idx,
		unsigned long * __restrict__ d_job_num
		)
{
	unsigned long bid = (unsigned long)blockIdx.y * gridDim.x + blockIdx.x;
	if (bid >= todo_blocks) return;

	unsigned tid = threadIdx.x;
	unsigned trans_num = (unsigned)d_job_num[bid];
	if (trans_num == 0) return;

	constexpr int num_warps = block_sz / 32;
	__shared__ XFLOAT warp_sums[chunk_sz][num_warps];
	__shared__ XFLOAT warp_sums_cc[num_warps];
	__shared__ XFLOAT s_tx[chunk_sz];
	__shared__ XFLOAT s_ty[chunk_sz];
	__shared__ XFLOAT s_tz[chunk_sz];

	unsigned long job_idx = d_job_idx[bid];
	unsigned long ix = d_rot_idx[job_idx];
	unsigned long trans_idx_base = d_trans_idx[job_idx];

	if (tid < trans_num)
	{
		unsigned long iy = trans_idx_base + tid;
		s_tx[tid] = __ldg(&g_trans_x[iy]);
		s_ty[tid] = __ldg(&g_trans_y[iy]);
		if (DATA3D)
			s_tz[tid] = __ldg(&g_trans_z[iy]);
	}

	XFLOAT e0 = __ldg(&g_eulers[ix*9  ]);
	XFLOAT e1 = __ldg(&g_eulers[ix*9+1]);
	XFLOAT e2 = DATA3D ? __ldg(&g_eulers[ix*9+2]) : (XFLOAT)0.0;
	XFLOAT e3 = __ldg(&g_eulers[ix*9+3]);
	XFLOAT e4 = __ldg(&g_eulers[ix*9+4]);
	XFLOAT e5 = DATA3D ? __ldg(&g_eulers[ix*9+5]) : (XFLOAT)0.0;
	XFLOAT e6 = (DATA3D || REF3D) ? __ldg(&g_eulers[ix*9+6]) : (XFLOAT)0.0;
	XFLOAT e7 = (DATA3D || REF3D) ? __ldg(&g_eulers[ix*9+7]) : (XFLOAT)0.0;
	XFLOAT e8 = DATA3D ? __ldg(&g_eulers[ix*9+8]) : (XFLOAT)0.0;

	__syncthreads();

	XFLOAT sum[chunk_sz];
	#pragma unroll
	for (int itrans = 0; itrans < chunk_sz; itrans++)
		sum[itrans] = (XFLOAT)0.0;
	XFLOAT sum_cc = (XFLOAT)0.0;

	unsigned imgX = (unsigned)projector.imgX;
	int imgY = projector.imgY;
	unsigned imgXY = imgX * (unsigned)imgY;
	int imgZ = projector.imgZ;
	int maxR = projector.maxR;

	auto accumulate_pixel = [&](unsigned pixel, int x, int y, int z) {
		if (y > maxR)
		{
			if (y >= imgY - maxR)
				y -= imgY;
			else
				x = maxR;
		}

		XFLOAT ref_real, ref_imag;
		if (DATA3D)
			projector.project3Dmodel(x, y, z, e0, e1, e2, e3, e4, e5, e6, e7, e8, ref_real, ref_imag);
		else if (REF3D)
			projector.project3Dmodel(x, y, e0, e1, e3, e4, e6, e7, ref_real, ref_imag);
		else
			projector.project2Dmodel(x, y, e0, e1, e3, e4, ref_real, ref_imag);

		XFLOAT img_real = __ldg(&g_imgs_real[pixel]);
		XFLOAT img_imag = __ldg(&g_imgs_imag[pixel]);
		XFLOAT corr = __ldg(&g_corr_img[pixel]);
		XFLOAT ref_real_c = ref_real * corr;
		XFLOAT ref_imag_c = ref_imag * corr;

		sum_cc += ref_real_c * ref_real + ref_imag_c * ref_imag;

		#pragma unroll
		for (int itrans = 0; itrans < chunk_sz; itrans++)
		{
			if (itrans < (int)trans_num)
			{
				XFLOAT shifted_real, shifted_imag;
				if (DATA3D)
					translatePixel(x, y, z, s_tx[itrans], s_ty[itrans], s_tz[itrans], img_real, img_imag, shifted_real, shifted_imag);
				else
					translatePixel(x, y, s_tx[itrans], s_ty[itrans], img_real, img_imag, shifted_real, shifted_imag);

				sum[itrans] += ref_real_c * shifted_real + ref_imag_c * shifted_imag;
			}
		}
	};

	if (REF3D && !DATA3D)
	{
		// 2D-tiled traversal (16 x block_sz/16, 8x4 warp sub-tiles) keeps all warps
		// in a compact 3D texture footprint for L1/TEX cache locality.
		constexpr int tileW = 16;
		constexpr int tileH = block_sz / 16;
		unsigned warp_id_t = tid >> 5;
		unsigned lane_t = tid & 31u;
		int tx_off = (int)(((warp_id_t & 1u) << 3) | (lane_t & 7u));
		int ty_off = (int)(((warp_id_t >> 1) << 2) | (lane_t >> 3));
		for (int y0 = 0; y0 < imgY; y0 += tileH)
		{
			int raw_y = y0 + ty_off;
			for (int x0 = 0; x0 < (int)imgX; x0 += tileW)
			{
				int raw_x = x0 + tx_off;
				if (raw_x < (int)imgX && raw_y < imgY)
				{
					unsigned pixel = (unsigned)raw_y * imgX + (unsigned)raw_x;
					if (pixel < image_size)
						accumulate_pixel(pixel, raw_x, raw_y, 0);
				}
				__syncthreads();
			}
		}
	}
	else
	{
		for (unsigned pixel = tid; pixel < image_size; pixel += block_sz)
		{
			int x, y, z = 0;
			if (DATA3D)
			{
				z = (int)(pixel / imgXY);
				unsigned xy = pixel - (unsigned)z * imgXY;
				y = (int)(xy / imgX);
				x = (int)(xy - (unsigned)y * imgX);
				if (z > maxR)
				{
					if (z >= imgZ - maxR)
						z -= imgZ;
					else
						x = maxR;
				}
			}
			else
			{
				y = (int)(pixel / imgX);
				x = (int)(pixel - (unsigned)y * imgX);
			}
			accumulate_pixel(pixel, x, y, z);
		}
	}

	unsigned lane = tid & 31u;
	unsigned warp_id = tid >> 5;

	#pragma unroll
	for (int offset = 16; offset > 0; offset >>= 1)
		sum_cc += __shfl_down_sync(0xffffffffu, sum_cc, offset);
	if (lane == 0)
		warp_sums_cc[warp_id] = sum_cc;

	#pragma unroll
	for (int itrans = 0; itrans < chunk_sz; itrans++)
	{
		if (itrans < (int)trans_num)
		{
			XFLOAT val = sum[itrans];
			#pragma unroll
			for (int offset = 16; offset > 0; offset >>= 1)
				val += __shfl_down_sync(0xffffffffu, val, offset);
			if (lane == 0)
				warp_sums[itrans][warp_id] = val;
		}
	}

	__syncthreads();

	for (unsigned itrans = warp_id; itrans < trans_num; itrans += num_warps)
	{
		XFLOAT val = (lane < (unsigned)num_warps) ? warp_sums[itrans][lane] : (XFLOAT)0.0;
		XFLOAT val_cc = (lane < (unsigned)num_warps) ? warp_sums_cc[lane] : (XFLOAT)0.0;
		#pragma unroll
		for (int offset = 16; offset > 0; offset >>= 1)
		{
			val += __shfl_down_sync(0xffffffffu, val, offset);
			val_cc += __shfl_down_sync(0xffffffffu, val_cc, offset);
		}
		if (lane == 0)
		{
#ifdef ACC_DOUBLE_PRECISION
			g_diff2s[job_idx + itrans] += -val / sqrt(val_cc);
#else
			g_diff2s[job_idx + itrans] += -val / sqrtf(val_cc);
#endif
		}
	}
}
#endif /* CUDA_DIFF2_KERNELS_CUH_ */
