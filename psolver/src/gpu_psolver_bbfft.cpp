///@file
///    Psolver: bbfft implementation
///@author
///    Copyright (C) 2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

#include "gpu_psolver_bbfft.hpp"

#include <bbfft/configuration.hpp>
#include <bbfft/sycl/make_plan.hpp>
#include <bbfft/tensor_indexer.hpp>

using namespace bbfft;

gpu_psolver_bbfft::gpu_psolver_bbfft(std::array<int, 3u> const &N, std::array<int, 3u> const &geo,
                                     sycl::queue q)
    : user_data_(sycl::malloc_device<multiply_user_data>(1, q),
                 [=](multiply_user_data *ptr) { sycl::free(ptr, q); }),
      N_(N), queue_(std::move(q)) {
    constexpr bool inplace = false;

    const std::size_t NX = N[0];
    const std::size_t NY = N[1];
    const std::size_t NZ = N[2];

    const int geo1 = geo[0];
    const int geo2 = geo[1];
    const int geo3 = geo[2];

    const std::size_t ysize = NY / 2 + geo2 * NY / 2;
    const std::size_t zsize = NZ / 2 + geo3 * NZ / 2;

    // x forward
    {
        char const load_template[] = R"OpenCL(
double load(global double* in, size_t offset, global void* user_data) {
    uint n = offset / %lu %% %lu;
    if (n < %lu)
        return 0.0;
    else
    {
        uint k = offset / %lu;
        return in[offset-((k+1) * %lu)];
    }
})OpenCL";
        char load[1024];
        std::size_t length =
            snprintf(load, sizeof(load), load_template, 1UL, NX, NX / 2, NX * 1, NX / 2);
        configuration cfg = {
            1, {1, NX, ysize * zsize}, precision::f64, direction::forward, transform_type::r2c};
        cfg.set_strides_default(inplace);
        if (geo1 == 0) {
            // only need load function if we have
            // geo1 == 0, otherwise no padding
            cfg.callbacks = {load, length, "load", nullptr};
        }
        plan_[0] = make_plan(cfg, queue_);
    }

    // x backward
    {
        char const store_template[] = R"OpenCL(
void store(global double* out, size_t offset, double value, global void* user_data) {
    uint n = offset / %lu %% %lu;
    if (n < %lu) {
        uint k = offset / %lu;
        out[offset - (k * %lu)] = value;
    }
})OpenCL";
        char store[1024];
        std::size_t length =
            snprintf(store, sizeof(store), store_template, 1UL, NX, NX / 2, 1 * NX, NX / 2);
        configuration cfg = {
            1, {1, NX, ysize * zsize}, precision::f64, direction::backward, transform_type::c2r};
        cfg.set_strides_default(inplace);
        if (geo1 == 0) {
            // only need load function if we have
            // geo1 == 0, otherwise no padding
            cfg.callbacks = {store, length, nullptr, "store"};
        }
        plan_[1] = make_plan(cfg, queue_);
    }

    // y forward
    {
        char const load_template[] = R"OpenCL(
double2 load(global double2* in, size_t offset, global void* user_data) {
    uint n = offset / %lu %% %lu;
    if (n < %lu)
        return (double2)0;
    else {
        uint k = offset / %lu;
        return in[offset- (k+1)*%lu];
    }
})OpenCL";
        char load[1024];
        std::size_t length = snprintf(load, sizeof(load), load_template, NX / 2 + 1, NY, NY / 2,
                                      (NX / 2 + 1) * NY, (NX / 2 + 1) * (NY / 2));
        configuration cfg = {
            1, {NX / 2 + 1, NY, zsize}, precision::f64, direction::forward, transform_type::c2c};
        cfg.set_strides_default(inplace);
        if (geo2 == 0) {
            // only need load function if we have
            // geo2 == 0, otherwise no padding
            cfg.callbacks = {load, length, "load", nullptr};
        }
        plan_[2] = make_plan(cfg, queue_);
    }

    // y backward
    {
        char const store_template[] = R"OpenCL(
void store(global double2* out, size_t offset, double2 value, global void* user_data) {
    uint n = offset / %lu %% %lu;
    if (n < %lu) {
        uint k = offset / %lu;
        out[offset - k*%lu] = value;
    }
})OpenCL";
        char store[1024];
        std::size_t length = snprintf(store, sizeof(store), store_template, NX / 2 + 1, NY, NY / 2,
                                      (NX / 2 + 1) * NY, (NX / 2 + 1) * (NY / 2));
        configuration cfg = {
            1, {NX / 2 + 1, NY, zsize}, precision::f64, direction::backward, transform_type::c2c};
        cfg.set_strides_default(inplace);
        if (geo2 == 0) {
            // only need load function if we have
            // geo2 == 0, otherwise no padding
            cfg.callbacks = {store, length, nullptr, "store"};
        }
        plan_[3] = make_plan(cfg, queue_);
    }

    // z forward
    {
        char const loadstore_template[] = R"OpenCL(
double2 load(global double2* in, size_t offset, global void* user_data) {
    uint n = offset / %lu %% %lu;
    if (n < %lu)
        return (double2)0;
    else
        return in[offset- %lu];
}
struct multiply_user_data {
    double scal;
    global double* d_kernel;
};
void store(global double2* out, size_t offset, double2 value, global void* user_data) {
    global struct multiply_user_data* ud = (global double2*) user_data;
    out[offset] = ud->scal * ud->d_kernel[offset] * value;
})OpenCL";
        char loadstore[1024];
        std::size_t length = snprintf(loadstore, sizeof(loadstore), loadstore_template,
                                      (NX / 2 + 1) * NY, NZ, NZ / 2, (NZ / 2) * (NX / 2 + 1) * NY);
        configuration cfg = {
            1, {(NX / 2 + 1) * NY, NZ, 1}, precision::f64, direction::forward, transform_type::c2c};
        cfg.set_strides_default(inplace);
        cfg.callbacks = {loadstore, length, nullptr, "store",
                         mem{user_data_.get(), mem_type::usm_pointer}};
        if (geo3 == 0) {
            // only need load function if we have geo3 ==
            // 0, otherwise no padding
            cfg.callbacks.load_function = "load";
        }
        plan_[4] = make_plan(cfg, queue_);
    }

    // z backward
    {
        char const store_template[] = R"OpenCL(
void store(global double2* out, size_t offset, double2 value, global void* user_data) {
    uint n = offset / %lu %% %lu;
    if (n < %lu)
        out[offset] = value;
})OpenCL";
        char store[1024];
        std::size_t length =
            snprintf(store, sizeof(store), store_template, (NX / 2 + 1) * NY, NZ, NZ / 2);
        configuration cfg = {1,
                             {(NX / 2 + 1) * NY, NZ, 1},
                             precision::f64,
                             direction::backward,
                             transform_type::c2c};
        cfg.set_strides_default(inplace);
        if (geo3 == 0) {
            // only need load function if we have
            // geo3 == 0, otherwise no padding
            cfg.callbacks = {store, length, nullptr, "store"};
        }
        plan_[5] = make_plan(cfg, queue_);
    }
}

auto gpu_psolver_bbfft::buffer_length() -> std::size_t {
    const auto n0 = N_[0] / 2 + 1;
    return n0 * N_[1] * N_[2];
}

auto gpu_psolver_bbfft::get_workspace_size() -> workspace_size {
    const std::size_t length = buffer_length();
    const std::size_t kernel_size = length * sizeof(double);
    return {kernel_size, kernel_size};
}

void gpu_psolver_bbfft::set_kernel(double const *kernel) {
    const std::size_t length = buffer_length();
    if (!kernel_) {
        kernel_ = std::shared_ptr<double>(sycl::malloc_device<double>(length, queue_),
                                          [=](double *ptr) { sycl::free(ptr, queue_); });
    }

    queue_.copy(kernel, kernel_.get(), length);
}

void gpu_psolver_bbfft::set_preallocated(bool) {}

void gpu_psolver_bbfft::execute(std::complex<double> *const d_data,
                                std::complex<double> *const d_data2, const double scal) {
    auto src = mem{d_data, mem_type::usm_pointer};
    auto dst = mem{d_data2, mem_type::usm_pointer};
    auto user_data = multiply_user_data{scal, kernel_.get()};

    try {
        queue_.copy(&user_data, user_data_.get(), 1);

        // x transform. Note that this pads with 0 on the fly in geo1==0 case.
        plan_[0].execute(src, dst);

        // Y transform
        plan_[2].execute(dst, src);

        // z transpose and scale with the Fourier-space Green's function
        plan_[4].execute(src, dst);

        // inverse transform
        // z transpose
        plan_[5].execute(dst, src);

        // y transpose
        plan_[3].execute(src, dst);

        // X transform
        plan_[1].execute(dst, src); // the wait here is required for the
                                    // GPU version. It crashes otherwise

        queue_.wait();
    } catch (std::exception &e) {
        std::cout << "ERROR: in gpu_psolver_bbfft::execute\n";
        std::cout << e.what() << std::endl;
        exit(1);
    }
}
