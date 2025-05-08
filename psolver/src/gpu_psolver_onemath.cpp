///@file
///    File which implements FFT solver via the oneMath / oneMKL library
///@author
///    Copyright (C) 2022-2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#include "gpu_psolver_onemath.hpp"
#include "scope_guard.hpp"

#include <algorithm>

#define TILE_DIM 8

namespace dfti = oneapi::math::dft;

// transpose
template <typename T>
void dpcpp_transpose(T const *const __restrict__ idata, T *const __restrict__ odata,
                     const std::size_t width, const std::size_t height, sycl::queue queue) {
    auto grid = sycl::range<3>(1, 1 + (height - 1) / TILE_DIM, 1 + (width - 1) / TILE_DIM);
    auto threads = sycl::range<3>(1, TILE_DIM, TILE_DIM);

    queue.submit([&](sycl::handler &cgh) {
        auto tile = sycl::local_accessor<T, 2>(sycl::range<2>(TILE_DIM, TILE_DIM + 1), cgh);

        cgh.parallel_for(sycl::nd_range<3>(grid * threads, threads), [=](sycl::nd_item<3> it) {
            const auto xIndex = it.get_group(2) * TILE_DIM + it.get_local_id(2);
            const auto yIndex = it.get_group(1) * TILE_DIM + it.get_local_id(1);
            const auto xIndex1 = it.get_group(1) * TILE_DIM + it.get_local_id(2);
            const auto yIndex1 = it.get_group(2) * TILE_DIM + it.get_local_id(1);

            if (xIndex < width && yIndex < height) {
                const auto index_in = xIndex + yIndex * width;
                tile[it.get_local_id(1)][it.get_local_id(2)] = idata[index_in];
            }

            it.barrier(sycl::access::fence_space::local_space);

            if (xIndex1 < height && yIndex1 < width) {
                const auto index_out = xIndex1 + yIndex1 * height;
                odata[index_out] = tile[it.get_local_id(2)][it.get_local_id(1)];
            }
        });
    });
}

// transpose spread operation without using TILE_DIM
void dpcpp_transpose_spread(std::complex<double> const *const __restrict__ idata,
                            std::complex<double> *const __restrict__ odata, const int width,
                            const int height, const int bign_h, const sycl::nd_item<3> &item_ct1,
                            const sycl::local_accessor<std::complex<double>, 2> &tile) {

    const size_t xIndex = item_ct1.get_global_id(2);
    const size_t yIndex = item_ct1.get_global_id(1);
    const size_t xIndex1 =
        item_ct1.get_group(1) * item_ct1.get_local_range(2) + item_ct1.get_local_id(2);
    const size_t yIndex1 =
        item_ct1.get_group(2) * item_ct1.get_local_range(1) + item_ct1.get_local_id(1);

    if (xIndex < width && yIndex < height) {
        const size_t index_in = xIndex + (yIndex) * static_cast<size_t>(width);
        tile[item_ct1.get_local_id(1)][item_ct1.get_local_id(2)] = idata[index_in];
    }

    item_ct1.barrier(sycl::access::fence_space::local_space);

    if (xIndex1 < height && yIndex1 < width) {
        size_t index_out = xIndex1 + (yIndex1) * static_cast<size_t>(height);
        const size_t div =
            index_out /
            static_cast<size_t>(
                bign_h); // rescaling to new height bign_h, giving position in width direction?
        const size_t mod = index_out % static_cast<size_t>(bign_h); // position in height direction?
        index_out = div * static_cast<size_t>(bign_h << 1) + mod;   //= div * 2 * bign_h + mod

        odata[index_out + static_cast<size_t>(bign_h)] =
            tile[item_ct1.get_local_id(2)][item_ct1.get_local_id(1)];
        odata[index_out] = 0.0;
    }
}

// transpose together with inverse spread operation
void dpcpp_transpose_spread_i(std::complex<double> const *const __restrict__ idata,
                              std::complex<double> *const __restrict__ odata, const int width,
                              const int height, const int bign_h, const sycl::nd_item<3> &item_ct1,
                              const sycl::local_accessor<std::complex<double>, 2> &tile) {

    const size_t xIndex = item_ct1.get_group(2) * TILE_DIM + item_ct1.get_local_id(2);
    const size_t yIndex = item_ct1.get_group(1) * TILE_DIM + item_ct1.get_local_id(1);
    const size_t xIndex1 = item_ct1.get_group(1) * TILE_DIM + item_ct1.get_local_id(2);
    const size_t yIndex1 = item_ct1.get_group(2) * TILE_DIM + item_ct1.get_local_id(1);

    if (xIndex < width && yIndex < height) {
        size_t index_in = xIndex + (yIndex) * static_cast<size_t>(width);
        const size_t div = index_in / static_cast<size_t>(bign_h);
        const size_t mod = index_in % static_cast<size_t>(bign_h);
        index_in = div * static_cast<size_t>(bign_h << 1) + mod;
        tile[item_ct1.get_local_id(1)][item_ct1.get_local_id(2)] = idata[index_in];
    }

    item_ct1.barrier(sycl::access::fence_space::local_space);

    if (xIndex1 < height && yIndex1 < width) {
        const size_t index_out = xIndex1 + (yIndex1) * static_cast<size_t>(height);
        odata[index_out] = tile[item_ct1.get_local_id(2)][item_ct1.get_local_id(1)];
    }
}

void dpcpp_spread(double const *const __restrict__ src, const unsigned int spitch,
                  double *const __restrict__ dst, const unsigned int dpitch,
                  const sycl::nd_item<3> &item_ct1) {
    const unsigned int tid = item_ct1.get_local_id(2);

    if (tid < dpitch) {
        const unsigned int bid =
            item_ct1.get_group(1) * item_ct1.get_group_range(2) + item_ct1.get_group(2);
        dst[bid * dpitch + tid] = (tid >= spitch) ? src[bid * spitch + tid - spitch] : 0.0;
    }
}

void dpcpp_spread_3d(const int move_x, const int move_y, const int move_z, const int NX,
                     const int NY, const int NZ, double const *const __restrict__ src,
                     double *const __restrict__ dst, const sycl::nd_item<3> &item_ct1) {
    const size_t xid_src = item_ct1.get_global_id(2);
    const size_t yid_src = item_ct1.get_global_id(1);
    const size_t zid_src = item_ct1.get_global_id(0);
    const size_t xid_dst = xid_src + move_x;
    const size_t yid_dst = yid_src + move_y;
    const size_t zid_dst = zid_src + move_z;

    // get linear ids and inseert
    const size_t linearid_src =
        xid_src + yid_src * item_ct1.get_global_range(2) +
        zid_src * item_ct1.get_global_range(2) * item_ct1.get_global_range(1);
    const size_t linearid_dst = xid_dst + yid_dst * NX + zid_dst * NX * NY;

    dst[linearid_dst] = src[linearid_src];
}

void dpcpp_spread_i_3d(const int move_x, const int move_y, const int move_z, const int NX,
                       const int NY, const int NZ, double const *const __restrict__ src,
                       double *const __restrict__ dst, const sycl::nd_item<3> &item_ct1) {
    const size_t xid_dst = item_ct1.get_global_id(2);
    const size_t yid_dst = item_ct1.get_global_id(1);
    const size_t zid_dst = item_ct1.get_global_id(0);
    const size_t xid_src = xid_dst + move_x;
    const size_t yid_src = yid_dst + move_y;
    const size_t zid_src = zid_dst + move_z;

    // get linear ids and inseert
    const size_t linearid_src = xid_src + yid_src * NX + zid_src * NX * NY;
    const size_t linearid_dst =
        xid_dst + yid_dst * item_ct1.get_global_range(2) +
        zid_dst * item_ct1.get_global_range(2) * item_ct1.get_global_range(1);

    dst[linearid_dst] = src[linearid_src];
}

// inverse spread operation
void dpcpp_spread_i(double const *const __restrict__ src, const unsigned int spitch,
                    double *const __restrict__ dst, const unsigned int dpitch,
                    const sycl::nd_item<3> &item_ct1) {
    const unsigned int tid = item_ct1.get_local_id(2);

    if (tid < dpitch) {

        const unsigned int bid =
            item_ct1.get_group(1) * item_ct1.get_group_range(2) + item_ct1.get_group(2);

        dst[bid * spitch + tid] = src[bid * dpitch + tid];
    }
}

// spread operation for 2nd dim
void dpcpp_spread_y(std::complex<double> const *const __restrict__ src,
                    std::complex<double> *const __restrict__ dst,
                    const sycl::nd_item<3> &item_ct1) {
    const size_t tid =
        (item_ct1.get_group(1) * item_ct1.get_group_range(2) + item_ct1.get_group(2)) *
            item_ct1.get_local_range(2) +
        item_ct1.get_local_id(2);
    const size_t tid1 =
        (item_ct1.get_group(1) * item_ct1.get_group_range(2) * 2 + item_ct1.get_group(2)) *
            item_ct1.get_local_range(2) +
        item_ct1.get_local_id(2);

    dst[tid1 + item_ct1.get_local_range(2) * item_ct1.get_group_range(2)] = src[tid];
    dst[tid1] = 0.0;
}

// inverse spread operation for 2nd dim
void dpcpp_spread_y_i(std::complex<double> const *const __restrict__ src,
                      std::complex<double> *const __restrict__ dst,
                      const sycl::nd_item<3> &item_ct1) {
    const size_t tid =
        (item_ct1.get_group(1) * item_ct1.get_group_range(2) + item_ct1.get_group(2)) *
            item_ct1.get_local_range(2) +
        item_ct1.get_local_id(2);
    const size_t tid1 =
        (item_ct1.get_group(1) * item_ct1.get_group_range(2) * 2 + item_ct1.get_group(2)) *
            item_ct1.get_local_range(2) +
        item_ct1.get_local_id(2);

    dst[tid] = src[tid1];
}

void dpcpp_multiply_kernel_linear(const size_t n, std::complex<double> *const __restrict__ d_data,
                                  double const *const __restrict__ d_kernel, const double scal,
                                  const sycl::item<1> &item_ct1) {
    const size_t tj = item_ct1.get_id(0);

    if (tj >= n)
        return;

    d_data[tj] *= d_kernel[tj] * scal;
}

// /************ 3D Poisson Solver for general boundary *************/

gpu_psolver_onemath::gpu_psolver_onemath(std::array<int, 3u> const &N,
                                         std::array<int, 3u> const &geo, sycl::queue q)
    : plan0_(N[0]), plan1_(N[1]), plan2_(N[2]), N_(N), geo_(geo), queue_{std::move(q)} {
    const int ysize = N[1] / 2 + geo[1] * N[1] / 2;
    const int zsize = N[2] / 2 + geo[2] * N[2] / 2;
    const auto N0c = N[0] / 2 + 1;

    plan0_.set_value(dfti::config_param::NUMBER_OF_TRANSFORMS, ysize * zsize);
    plan0_.set_value(dfti::config_param::PLACEMENT, dfti::config_value::NOT_INPLACE);
    plan0_.set_value(dfti::config_param::FWD_DISTANCE, N[0]);
    plan0_.set_value(dfti::config_param::BWD_DISTANCE, N0c);
    plan0_.set_value(dfti::config_param::WORKSPACE_PLACEMENT,
                     dfti::config_value::WORKSPACE_EXTERNAL);
    plan0_.commit(queue_);

    plan1_.set_value(dfti::config_param::NUMBER_OF_TRANSFORMS, N0c * zsize);
    plan1_.set_value(dfti::config_param::PLACEMENT, dfti::config_value::NOT_INPLACE);
    plan1_.set_value(dfti::config_param::FWD_DISTANCE, N[1]);
    plan1_.set_value(dfti::config_param::BWD_DISTANCE, N[1]);
    plan1_.set_value(dfti::config_param::WORKSPACE_PLACEMENT,
                     dfti::config_value::WORKSPACE_EXTERNAL);
    plan1_.commit(queue_);

    plan2_.set_value(dfti::config_param::NUMBER_OF_TRANSFORMS, N0c * N[1]);
    plan2_.set_value(dfti::config_param::PLACEMENT, dfti::config_value::NOT_INPLACE);
    plan2_.set_value(dfti::config_param::FWD_DISTANCE, N[2]);
    plan2_.set_value(dfti::config_param::BWD_DISTANCE, N[2]);
    plan2_.set_value(dfti::config_param::WORKSPACE_PLACEMENT,
                     dfti::config_value::WORKSPACE_EXTERNAL);
    plan2_.commit(queue_);

    std::int64_t bytes0 = 0, bytes1 = 0, bytes2 = 0;
    plan0_.get_value(dfti::config_param::WORKSPACE_EXTERNAL_BYTES, &bytes0);
    plan1_.get_value(dfti::config_param::WORKSPACE_EXTERNAL_BYTES, &bytes1);
    plan2_.get_value(dfti::config_param::WORKSPACE_EXTERNAL_BYTES, &bytes2);
    workspace_bytes_ = std::max(std::max(bytes0, bytes1), bytes2);
    constexpr auto ws_element_size = sizeof(typename decltype(workspace_)::element_type);
    workspace_bytes_ = (1 + (workspace_bytes_ - 1) / ws_element_size) * ws_element_size;
}

auto gpu_psolver_onemath::kernel_length() -> std::size_t {
    const auto n0 = N_[0] / 2 + 1;
    return n0 * N_[1] * N_[2];
}

auto gpu_psolver_onemath::get_workspace_size() -> workspace_size {
    const std::size_t kernel_size = kernel_length() * sizeof(double);
    return {kernel_size, kernel_size + workspace_bytes_};
}

void gpu_psolver_onemath::set_kernel(double const *kernel) {
    const std::size_t length = kernel_length();
    if (!kernel_) {
        kernel_ = std::shared_ptr<double>(sycl::malloc_device<double>(length, queue_),
                                          [=](double *ptr) { sycl::free(ptr, queue_); });
    }

    auto tmp = std::shared_ptr<double>(sycl::malloc_device<double>(length, queue_),
                                       [=](double *ptr) { sycl::free(ptr, queue_); });
    queue_.copy(kernel, tmp.get(), length);
    const auto n0 = N_[0] / 2 + 1;
    dpcpp_transpose(tmp.get(), kernel_.get(), n0 * N_[1], N_[2], queue_);
}

void gpu_psolver_onemath::set_preallocated(bool enabled) {
    if (enabled) {
        if (!workspace_) {
            using f64 = typename decltype(workspace_)::element_type;
            workspace_ = std::shared_ptr<f64>(
                sycl::malloc_device<f64>(workspace_bytes_ / sizeof(f64), queue_),
                [=](f64 *ptr) { sycl::free(ptr, queue_); });
            plan0_.set_workspace(workspace_.get());
            plan1_.set_workspace(workspace_.get());
            plan2_.set_workspace(workspace_.get());
        }
    } else {
        if (workspace_) {
            plan0_.set_workspace(nullptr);
            plan1_.set_workspace(nullptr);
            plan2_.set_workspace(nullptr);
            workspace_ = nullptr;
        }
    }
}

void gpu_psolver_onemath::execute(std::complex<double> *d_data, std::complex<double> *d_data2,
                                  double scal) {
    // Safe preallocation state
    const bool is_preallocated = bool(workspace_);
    // Allocate workspace
    set_preallocated(true);
    // Reset preallocated to initial state after the function is finished
    [[maybe_unused]] auto cleanup = scope_guard([&] { set_preallocated(is_preallocated); });

    double const *d_kernel = kernel_.get();

    const int NX = N_[0];
    const int NY = N_[1];
    const int NZ = N_[2];

    if (NX > 1024)
        throw std::invalid_argument("NX > 1024 exceeds max wg size in "
                                    "dpcpp_3d_psolver_general. Report Bug to developers.");

    const int geo1 = geo_[0];
    const int geo2 = geo_[1];
    const int geo3 = geo_[2];

    const int ysize = NY / 2 + geo2 * NY / 2;
    const int zsize = NZ / 2 + geo3 * NZ / 2;

    // transpose kernel parameters
    sycl::range<3> grid(1, (ysize * zsize + TILE_DIM - 1) / TILE_DIM,
                        (NX / 2 + 1 + TILE_DIM - 1) / TILE_DIM);
    sycl::range<3> threads(1, TILE_DIM, TILE_DIM);

    // spread kernel parameters
    sycl::range<3> nblocks(1, ysize, zsize);

    std::complex<double> *dst = d_data;
    std::complex<double> *src = d_data2;

    try {
        // X transform
        if (geo1 == 0) {
            std::swap(src, dst);

            queue_.parallel_for(
                sycl::nd_range<3>(nblocks * sycl::range<3>(1, 1, NX), sycl::range<3>(1, 1, NX)),
                [=](sycl::nd_item<3> item_ct1) {
                    dpcpp_spread((double *)src, NX / 2, (double *)dst, NX, item_ct1);
                });
        }

        // x transpose
        dfti::compute_forward(plan0_, (double *)dst, (double *)src);

        if (geo2 == 0) {

            queue_.submit([&](sycl::handler &cgh) {
                sycl::local_accessor<std::complex<double>, 2> tile_acc_ct1(
                    sycl::range<2>(TILE_DIM, TILE_DIM), cgh);
                cgh.parallel_for<class psolver_general_gpu_transpose_spread_1>(
                    sycl::nd_range<3>(grid * threads, threads),
                    [=](sycl::nd_item<3> item_ct1) //[[intel::reqd_sub_group_size(32)]]
                    {
                        dpcpp_transpose_spread(src, dst, NX / 2 + 1, ysize * zsize, NY / 2,
                                               item_ct1, tile_acc_ct1);
                    });
            });
        } else {
            dpcpp_transpose(src, dst, NX / 2 + 1, ysize * zsize, queue_);
        }

        // Y transform
        dfti::compute_forward(plan1_, (std::complex<double> *)dst, (std::complex<double> *)src);

        // Z transform, on entire cube
        grid[2] = (NY + TILE_DIM - 1) / TILE_DIM;
        grid[1] = ((NX / 2 + 1) * zsize + TILE_DIM - 1) / TILE_DIM;

        if (geo3 == 0) {
            queue_.submit([&](sycl::handler &cgh) {
                sycl::local_accessor<std::complex<double>, 2> tile_acc_ct1(
                    sycl::range<2>(TILE_DIM, TILE_DIM), cgh);
                cgh.parallel_for<class psolver_general_gpu_transpose_spread_2>(
                    sycl::nd_range<3>(grid * threads, threads),
                    [=](sycl::nd_item<3> item_ct1) //[[intel::reqd_sub_group_size(32)]]
                    {
                        dpcpp_transpose_spread(src, dst, NY, (NX / 2 + 1) * NZ / 2, NZ / 2,
                                               item_ct1, tile_acc_ct1);
                    });
            });
        } else {
            dpcpp_transpose(src, dst, NY, (NX / 2 + 1) * NZ, queue_);
        }

        // z transpose
        dfti::compute_forward(plan2_, (std::complex<double> *)dst, (std::complex<double> *)src);

        // multiply with kernel
        queue_.parallel_for<class psolver_general_gpu_multiply_kernel_linear>(
            NY * NZ * (NX / 2 + 1), [=](auto item_ct1) {
                dpcpp_multiply_kernel_linear((NX / 2 + 1) * NY * NZ, src, d_kernel, scal, item_ct1);
            });

        // inverse transform

        // Z transform, on entire cube
        // z transpose
        dfti::compute_backward(plan2_, (std::complex<double> *)src, (std::complex<double> *)dst);

        grid[2] = (zsize * (NX / 2 + 1) + TILE_DIM - 1) / TILE_DIM;
        grid[1] = (NY + TILE_DIM - 1) / TILE_DIM;
        if (geo3 == 0) {
            queue_.submit([&](sycl::handler &cgh) {
                sycl::local_accessor<std::complex<double>, 2> tile_acc_ct1(
                    sycl::range<2>(TILE_DIM, TILE_DIM), cgh);
                cgh.parallel_for<class psolver_general_gpu_transpose_spread_i_1>(
                    sycl::nd_range<3>(grid * threads, threads), [=](sycl::nd_item<3> item_ct1) {
                        dpcpp_transpose_spread_i(dst, src, NZ / 2 * (NX / 2 + 1), NY, NZ / 2,
                                                 item_ct1, tile_acc_ct1);
                    });
            });
        } else {
            dpcpp_transpose(dst, src, NZ * (NX / 2 + 1), NY, queue_);
        }

        // y transform
        dfti::compute_backward(plan1_, (std::complex<double> *)src, (std::complex<double> *)dst);

        grid[2] = (ysize * zsize + TILE_DIM - 1) / TILE_DIM;
        grid[1] = (NX / 2 + 1 + TILE_DIM - 1) / TILE_DIM;

        if (geo2 == 0) {
            queue_.submit([&](sycl::handler &cgh) {
                sycl::local_accessor<std::complex<double>, 2> tile_acc_ct1(
                    sycl::range<2>(TILE_DIM, TILE_DIM), cgh);
                cgh.parallel_for<class psolver_general_gpu_transpose_spread_i_2>(
                    sycl::nd_range<3>(grid * threads, threads), [=](sycl::nd_item<3> item_ct1) {
                        dpcpp_transpose_spread_i(dst, src, ysize * zsize, NX / 2 + 1, NY / 2,
                                                 item_ct1, tile_acc_ct1);
                    });
            });
        } else {
            dpcpp_transpose(dst, src, ysize * zsize, NX / 2 + 1, queue_);
        }

        // X transform
        dfti::compute_backward(plan0_, (double *)src, (double *)dst);

        nblocks[2] = zsize;
        nblocks[1] = ysize;
        if (geo1 == 0) {
            queue_.parallel_for<class psolver_general_gpu_spread_i>(
                sycl::nd_range<3>(nblocks * sycl::range<3>(1, 1, NX / 2),
                                  sycl::range<3>(1, 1, NX / 2)),
                [=](sycl::nd_item<3> item_ct1) {
                    dpcpp_spread_i((double *)dst, NX / 2, (double *)src, NX, item_ct1);
                });
        }
    } catch (std::exception &e) {
        std::cout << "ERROR: in gpu_psolver_onemath::execute\n";
        std::cout << e.what() << std::endl;
        exit(1);
    }
}
