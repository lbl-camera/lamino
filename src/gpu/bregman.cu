/* -------------------------------------------------------------------------------
 * Tomocam Copyright (c) 2018
 *
 * The Regents of the University of California, through Lawrence Berkeley
 * National Laboratory (subject to receipt of any required approvals from the
 * U.S. Dept. of Energy). All rights reserved.
 *
 * If you have questions about your rights to use or distribute this software,
 * please contact Berkeley Lab's Innovation & Partnerships Office at
 * IPO@lbl.gov.
 *
 * NOTICE. This Software was developed under funding from the U.S. Department of
 * Energy and the U.S. Government consequently retains certain rights. As such,
 * the U.S. Government has been granted for itself and others acting on its
 * behalf a paid-up, nonexclusive, irrevocable, worldwide license in the Software
 * to reproduce, distribute copies to the public, prepare derivative works, and
 * perform publicly and display publicly, and to permit other to do so.
 *---------------------------------------------------------------------------------
 */

#include <thrust/iterator/zip_iterator.h>
#include <thrust/transform.h>

#include "gpu/bregman.h"
#include "gpu/device_array.h"
#include "gpu/device_array_ops.h"
#include "gpu/gpu_opt.h"
#include "gpu/vec_array.h"

namespace tomocam::gpu::opt {

    constexpr double EPSILON = 1e-8;

    // isotropic TV shrinkage functor
    template <typename T>
    struct ShrinkFn {
        T lambda;
        T mu;
        ShrinkFn(T lambda, T mu) : lambda(lambda), mu(mu) {}

        template <typename Tuple>
        __host__ __device__ T operator()(const Tuple &t) const {
            using namespace cuda::std;
            T dx = thrust::get<0>(t);
            T b = thrust::get<1>(t);
            T sk = thrust::get<2>(t);
            T val = (dx + b) / (sk + (T)EPSILON);
            return max(T(0), sk - lambda / mu) * val;
        }
    };

    template <typename T>
    DeviceArray<T> shrink(const DeviceArray<T> &dx, const DeviceArray<T> &b,
                          const DeviceArray<T> &sk, T lambda, T mu) {
        DeviceArray<T> d(b.dims());
        auto zip = thrust::zip_iterator(
            thrust::make_tuple(dx.begin(), b.begin(), sk.begin()));
        thrust::transform(zip, zip + dx.size(), d.begin(), ShrinkFn(lambda, mu));
        return d;
    }

    /// compute sk = sqrt(∑(dx[i] + b[i])^2) for i=1,2,3
    template <typename T>
    struct AddSquareFn {
        __host__ __device__ T operator()(T dx, T b) const {
            return (dx + b) * (dx + b);
        }
    };
    template <typename T>
    DeviceArray<T> compute_sk(const std::array<VecArray<T>, 3> &dx,
                              const std::array<VecArray<T>, 3> &b) {
        auto dims = dx[0][0].dims();
        DeviceArray<T> sk(dims);
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j) {
                DeviceArray<T> temp(dims);
                thrust::transform(dx[i][j].begin(), dx[i][j].end(), b[i][j].begin(),
                                  temp.begin(), AddSquareFn<T>());
                sk += temp;
            }
        }
        return array::sqrt(sk);
    }

    // explicit template instantiations for float and double; used by the TV
    // shrinkage of regularized_admm (regularized_admm.cu)
    template DeviceArray<float> compute_sk(const std::array<VecArray<float>, 3> &dx,
                                           const std::array<VecArray<float>, 3> &b);
    template DeviceArray<double>
    compute_sk(const std::array<VecArray<double>, 3> &dx,
               const std::array<VecArray<double>, 3> &b);

    template DeviceArray<float> shrink(const DeviceArray<float> &dx,
                                       const DeviceArray<float> &b,
                                       const DeviceArray<float> &sk, float lambda,
                                       float mu);
    template DeviceArray<double> shrink(const DeviceArray<double> &dx,
                                        const DeviceArray<double> &b,
                                        const DeviceArray<double> &sk, double lambda,
                                        double mu);
} // namespace tomocam::gpu::opt
