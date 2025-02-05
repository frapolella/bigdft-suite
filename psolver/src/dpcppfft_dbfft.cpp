///@file
///    File which implements FFT solver via the Double-Batched FFT Library
///    Note that all functions should start with 'dpcpp'.
///    Also note that iso_c_binding is used on these functions, i.e.,
///    no trailing underscores are utilized in the function names.
///@author
///    Copyright (C) 2022-2025 Intel
///    This file is distributed under the terms of the
///    GNU General Public License, see ~/COPYING file
///    or http://www.gnu.org/copyleft/gpl.txt .

// only compile sycl code if the correct compiler is used
#if defined(SYCL_LANGUAGE_VERSION)

#include "dpcppfft.hpp"

#include "bbfft/configuration.hpp"
#include "bbfft/sycl/make_plan.hpp"
#include "bbfft/tensor_indexer.hpp"

extern "C" {
void dpcpp_fft_destroy_dbfft(void **plans);
void dpcpp_3d_psolver_generate_dbfftplans(const int N[3], void **plan,
                                          int *const __restrict__ switch_alg, const int geo[3]);
void dpcpp_3d_psolver_general_dbfft(const int N[3], void **plan, Complex *const d_data,
                                    Complex *const d_data2,
                                    double const *const __restrict__ d_kernel, const int switch_alg,
                                    const int geo[3], const double scal);
void dpcpp_3d_psolver_general_noplan_dbfft(const int N[3], Complex *const d_data,
                                           Complex *const d_data2,
                                           double const *const __restrict__ d_kernel,
                                           const int geo[3], const double scal);
}

struct multiply_user_data {
    double scal = 0.0;
    const double *d_kernel = nullptr;
};

struct dbfft_plans {
    std::array<bbfft::plan<sycl::event>, 6> plan;
    multiply_user_data *user_data = nullptr;
};

void dpcpp_fft_destroy_dbfft(void **plans) {
    auto p = reinterpret_cast<dbfft_plans *>(plans[0]);
    sycl::free(p->user_data, *Q);
    delete p;
    plans[0] = nullptr;
}

dbfft_plans initDbfftPlans(const unsigned long NX, const unsigned long NY, const unsigned long NZ,
                           const unsigned long ysize, const unsigned long zsize, const int geo1,
                           const int geo2, const int geo3) {
    using namespace bbfft;
    auto plans = dbfft_plans{};
    plans.user_data = sycl::malloc_device<multiply_user_data>(1, *Q);
    constexpr bool inplace = false;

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
        if (geo1 == 0)
            cfg.callbacks = {load, length, "load", nullptr}; // only need load function if we have
                                                             // geo1 == 0, otherwise no padding
        plans.plan[0] = make_plan(cfg, *Q);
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
        if (geo1 == 0)
            cfg.callbacks = {store, length, nullptr, "store"}; // only need load function if we have
                                                               // geo1 == 0, otherwise no padding
        plans.plan[1] = make_plan(cfg, *Q);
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
        if (geo2 == 0)
            cfg.callbacks = {load, length, "load", nullptr}; // only need load function if we have
                                                             // geo2 == 0, otherwise no padding
        plans.plan[2] = make_plan(cfg, *Q);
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
        if (geo2 == 0)
            cfg.callbacks = {store, length, nullptr, "store"}; // only need load function if we have
                                                               // geo2 == 0, otherwise no padding
        plans.plan[3] = make_plan(cfg, *Q);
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
                         mem{plans.user_data, mem_type::usm_pointer}};
        if (geo3 == 0) {
            cfg.callbacks.load_function = "load"; // only need load function if we have geo3 ==
                                                  // 0, otherwise no padding
        }
        plans.plan[4] = make_plan(cfg, *Q);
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
        if (geo3 == 0)
            cfg.callbacks = {store, length, nullptr, "store"}; // only need load function if we have
                                                               // geo3 == 0, otherwise no padding
        plans.plan[5] = make_plan(cfg, *Q);
    }

    return plans;
}

void dpcpp_3d_psolver_generate_dbfftplans(const int N[3], void **plan,
                                          int *const __restrict__ switch_alg, const int geo[3]) {
    *switch_alg = 0;

    plan[0] = new dbfft_plans;

    const int NX = N[0];
    const int NY = N[1];
    const int NZ = N[2];

    const int geo1 = geo[0];
    const int geo2 = geo[1];
    const int geo3 = geo[2];

    const int ysize = NY / 2 + geo2 * NY / 2;
    const int zsize = NZ / 2 + geo3 * NZ / 2;

    *reinterpret_cast<dbfft_plans *>(plan[0]) =
        initDbfftPlans(NX, NY, NZ, ysize, zsize, geo1, geo2, geo3);
}

void dpcpp_3d_psolver_general_dbfft(const int N[3], void **plan, Complex *const d_data,
                                    Complex *const d_data2,
                                    double const *const __restrict__ d_kernel, const int switch_alg,
                                    const int geo[3], const double scal) {
    using namespace bbfft;

    if (switch_alg)
        throw std::invalid_argument("switch alg was not implemented in sycl algorithm.");

    auto dst = mem{d_data, mem_type::usm_pointer};
    auto src = mem{d_data2, mem_type::usm_pointer};
    auto user_data = multiply_user_data{scal, d_kernel};
    auto plans = reinterpret_cast<dbfft_plans *>(plan[0]);

    try {
        Q->copy(&user_data, plans->user_data, 1);

        // x transform. Note that this pads with 0 on the fly in geo1==0 case.
        plans->plan[0].execute(dst, src);

        // Y transform
        plans->plan[2].execute(src, dst);

        // z transpose and scale with the Fourier-space Green's function
        plans->plan[4].execute(dst, src);

        // inverse transform
        // z transpose
        plans->plan[5].execute(src, dst);

        // y transpose
        plans->plan[3].execute(dst, src);

        // X transform
        plans->plan[1].execute(src, dst); // the wait here is required for the
                                          // GPU version. It crashes otherwise

        Q->wait();
    } catch (std::exception &e) {
        std::cout << "ERROR: in dpcpp_3d_psolver_general_bfft\n";
        std::cout << e.what() << std::endl;
        exit(1);
    }
}

void dpcpp_3d_psolver_general_noplan_dbfft(const int N[3], Complex *const d_data,
                                           Complex *const d_data2,
                                           double const *const __restrict__ d_kernel,
                                           const int geo[3], const double scal) {
    using namespace bbfft;
    auto loc_plans = dbfft_plans{}; // x_fwd, x_backw, y_fwd, y_backw, z_fwd, z_backw.
    std::cout << "WARNING: calling noplan dbfft\n";

    const int NX = N[0];
    const int NY = N[1];
    const int NZ = N[2];

    const int geo1 = geo[0];
    const int geo2 = geo[1];
    const int geo3 = geo[2];

    const int ysize = NY / 2 + geo2 * NY / 2;
    const int zsize = NZ / 2 + geo3 * NZ / 2;

    auto dst = mem{d_data, mem_type::usm_pointer};
    auto src = mem{d_data2, mem_type::usm_pointer};
    auto user_data = multiply_user_data{scal, d_kernel};

    try {
        loc_plans = initDbfftPlans(NX, NY, NZ, ysize, zsize, geo1, geo2, geo3);

        Q->copy(&user_data, loc_plans.user_data, 1);

        // x transform. Note that this pads with 0 on the fly in geo1==0 case.
        loc_plans.plan[0].execute(dst, src);

        // Y transform
        loc_plans.plan[2].execute(src, dst);

        // z transpose and multiply with Fourier-space Green's function
        loc_plans.plan[4].execute(dst, src);

        // inverse transform
        // z transpose
        loc_plans.plan[5].execute(src, dst);

        // y transpose
        loc_plans.plan[3].execute(dst, src);

        // X transform
        loc_plans.plan[1].execute(src,
                                  dst); // the wait here is required for the
                                        // GPU version. It crashes otherwise

        Q->wait();

        sycl::free(loc_plans.user_data, *Q);
    } catch (std::exception &e) {
        std::cout << "ERROR: in dpcpp_3d_psolver_general_bfft\n";
        std::cout << e.what() << std::endl;
        exit(1);
    }
}

#else

#include <complex>
#include <stdexcept>

using Complex = std::complex<double>;

extern "C" {
void dpcpp_fft_destroy_dbfft(void **plans) {
    throw std::runtime_error("Calling dpc++ function but code was not compiled with dpc++.");
}
void dpcpp_3d_psolver_generate_dbfftplans(const int N[3], void **plan,
                                          int *const __restrict__ switch_alg, const int geo[3]) {
    throw std::runtime_error("Calling dpc++ function but code was not compiled with dpc++.");
}
void dpcpp_3d_psolver_general_dbfft(const int N[3], void **plan, Complex *const d_data,
                                    Complex *const d_data2,
                                    double const *const __restrict__ d_kernel, const int switch_alg,
                                    const int geo[3], const double scal) {
    throw std::runtime_error("Calling dpc++ function but code was not compiled with dpc++.");
}
void dpcpp_3d_psolver_general_noplan_dbfft(const int N[3], Complex *const d_data,
                                           Complex *const d_data2,
                                           double const *const __restrict__ d_kernel,
                                           const int geo[3], const double scal) {
    throw std::runtime_error("Calling dpc++ function but code was not compiled with dpc++.");
}
}

#endif
