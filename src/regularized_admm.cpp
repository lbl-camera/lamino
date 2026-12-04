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

#include <algorithm>
#include <cmath>
#include <execution>
#include <format>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "array.h"
#include "array_ops.h"
#include "bregman.h"
#include "optimize.h"

namespace tomocam::opt {

    constexpr double MAG_EPSILON = 1e-12;
    constexpr double TV_EPSILON = 1e-8;

    namespace {
        // Number of voxels in the support mask (mask > 0.5). The mask must have
        // the volume dims; voxels outside it are padding and are left
        // unconstrained.
        template <typename T>
        size_t support_size(const Array<T> &mask, const dims_t &dims) {
            if (mask.dims() != dims) {
                throw std::invalid_argument(
                    "constant-magnitude mask must have the volume dimensions");
            }
            size_t n =
                static_cast<size_t>(std::count_if(mask.begin(), mask.end(), [](T v) {
                    return v > static_cast<T>(0.5);
                }));
            if (n == 0) {
                throw std::invalid_argument("constant-magnitude mask is empty");
            }
            return n;
        }

        // copy of x0, zeroed outside the support if zero_outside
        template <typename T>
        VecArray<T> initial_guess(const VecArray<T> &x0, const Array<T> &mask,
                                  bool zero_outside) {
            VecArray<T> x = clone(x0);
            if (zero_outside) {
                for (size_t i = 0; i < 3; ++i) { x[i] *= mask; }
            }
            return x;
        }

        template <typename T>
        T mean_magnitude(const VecArray<T> &v, const Array<T> &mask, size_t count) {
            size_t n = v[0].size();
            const T *px = v[0].begin(), *py = v[1].begin(), *pz = v[2].begin();
            const T *pm = mask.begin();
            std::vector<size_t> idx(n);
            std::iota(idx.begin(), idx.end(), 0);
            double sum = std::transform_reduce(
                std::execution::par_unseq, idx.begin(), idx.end(), 0.0,
                std::plus<double>(), [=](size_t i) {
                    if (!(pm[i] > T(0.5))) return 0.0;
                    double x = px[i], y = py[i], z = pz[i];
                    return std::sqrt(x * x + y * y + z * z);
                });
            return static_cast<T>(sum / static_cast<double>(count));
        }

        // Project v onto |z| = M0 inside the mask. A voxel with |v| <= eps keeps
        // its previous value (the projection is not unique there); with no
        // z_prev it becomes zero. Outside the mask z = v, or 0 if zero_outside.
        template <typename T>
        VecArray<T>
        project_magnitude(const VecArray<T> &v, T M0, const Array<T> &mask,
                          const VecArray<T> *z_prev = nullptr,
                          bool zero_outside = false, double eps = MAG_EPSILON) {
            VecArray<T> rv = clone(v);
            size_t n = rv[0].size();
            T *px = rv[0].begin(), *py = rv[1].begin(), *pz = rv[2].begin();
            const T *pm = mask.begin();
            const T *qx = z_prev ? (*z_prev)[0].begin() : nullptr;
            const T *qy = z_prev ? (*z_prev)[1].begin() : nullptr;
            const T *qz = z_prev ? (*z_prev)[2].begin() : nullptr;
            std::vector<size_t> idx(n);
            std::iota(idx.begin(), idx.end(), 0);
            std::for_each(std::execution::par_unseq, idx.begin(), idx.end(),
                          [=](size_t i) {
                              if (!(pm[i] > T(0.5))) {
                                  if (zero_outside) { px[i] = py[i] = pz[i] = T(0); }
                                  return;
                              }
                              double x = px[i], y = py[i], z = pz[i];
                              double mag = std::sqrt(x * x + y * y + z * z);
                              if (mag > eps) {
                                  double s = M0 / mag;
                                  px[i] = static_cast<T>(x * s);
                                  py[i] = static_cast<T>(y * s);
                                  pz[i] = static_cast<T>(z * s);
                              } else if (qx) {
                                  px[i] = qx[i];
                                  py[i] = qy[i];
                                  pz[i] = qz[i];
                              } else {
                                  px[i] = py[i] = pz[i] = T(0);
                              }
                          });
            return rv;
        }
    } // namespace

    template <typename T>
    T mean_magnitude(const VecArray<T> &v) {
        auto mask = Array<T>::ones(v[0].dims());
        return mean_magnitude(v, mask, mask.size());
    }

    template <typename T>
    VecArray<T> project_magnitude(const VecArray<T> &v, T M0) {
        return project_magnitude(v, M0, Array<T>::ones(v[0].dims()));
    }

    template <typename T>
    VecArray<T> project_sphere(const VecArray<T> &v, T Ms, const VecArray<T> &z_prev,
                               T eps) {
        return project_magnitude(v, Ms, Array<T>::ones(v[0].dims()), &z_prev, false,
                                 static_cast<double>(eps));
    }

    template <typename T>
    VecArray<T> regularized_admm(const Function<T> &A, const VecArray<T> &yT,
                                 const VecArray<T> &x0, T lambda_tv, T mu,
                                 size_t outer_max, size_t inner_max, T tol, T xtol,
                                 const Array<T> &mask, Logger *logger,
                                 const MagOptions<T> &mag, AdmmHistory<T> *history) {

        if (x0[0].dims() != yT[0].dims()) {
            throw std::invalid_argument(
                "yT is not the raw data, but backprojected data, so it should have "
                "the same dimensions as x0");
        }
        if (mag.rho < T(0) || lambda_tv < T(0)) {
            throw std::invalid_argument(
                "regularized_admm: rho and lambda_tv must be >= 0");
        }
        const bool use_tv = lambda_tv > T(0);
        auto dims = x0[0].dims();
        const size_t nmask = support_size(mask, dims);
        const Array<T> no_support;
        const T eps = static_cast<T>(MAG_EPSILON);

        VecArray<T> x = initial_guess(x0, mask, mag.zero_outside);
        VecArray<T> x_old = clone(x);

        // magnitude splitting: z = x, dual b, penalty rho
        const T rho = mag.rho > T(0) ? mag.rho : mu;
        T M0 = (!mag.estimate_Ms && mag.Ms > T(0)) ? mag.Ms
                                                   : mean_magnitude(x0, mask, nmask);
        if (logger)
            logger->log(std::format("Initial constant magnitude Ms: {:.6e}, "
                                    "rho: {:.6e}\n",
                                    M0, rho));
        // z0 = P(x0); zero vectors in the mask get the default direction +x
        VecArray<T> dflt = {Array<T>::ones(dims) * M0, Array<T>::zeros(dims),
                            Array<T>::zeros(dims)};
        VecArray<T> z = project_magnitude(x, M0, mask, &dflt, mag.zero_outside);
        VecArray<T> z_old;
        VecArray<T> b = {Array<T>::zeros(dims), Array<T>::zeros(dims),
                         Array<T>::zeros(dims)};
        if (mag.zero_outside) {
            // z0 is 0 outside the mask, so start with the matching multiplier
            for (size_t i = 0; i < 3; ++i) { b[i] = x[i] - z[i]; }
        }

        // TV splitting: d = grad x, dual bt (3x3 matrices)
        std::array<std::array<Array<T>, 3>, 3> d, bt;
        if (use_tv) {
            for (size_t i = 0; i < 3; ++i) {
                for (size_t j = 0; j < 3; ++j) {
                    d[i][j] = Array<T>::zeros(dims);
                    bt[i][j] = Array<T>::zeros(dims);
                }
            }
        }

        // Ap = (A^TA + mu [tv] ∇^T∇ + rho I) u
        Function<T> Ap = [&](const VecArray<T> &u) {
            auto du = A(u);
            for (size_t i = 0; i < 3; ++i) {
                if (use_tv) {
                    auto lap = laplacian<T>(u[i]);
                    lap *= mu;
                    du[i] += lap;
                }
                auto ui = u[i].clone();
                ui *= rho;
                du[i] += ui;
            }
            return du;
        };

        auto sumsq = [](const Array<T> &a) {
            return std::transform_reduce(a.begin(), a.end(), T(0), std::plus<T>(),
                                         [](T v) { return v * v; });
        };
        auto norm = [](const VecArray<T> &v) { return std::sqrt(dot(v, v)); };

        for (size_t iter = 0; iter < outer_max; ++iter) {

            // rhs := R^T y + rho (z - b) + mu [tv] ∇^T(d - bt)
            VecArray<T> rhs = clone(yT);
            for (size_t i = 0; i < 3; ++i) {
                auto t = z[i] - b[i];
                t *= rho;
                rhs[i] += t;
                if (use_tv) { rhs[i] += divergence(d[i] - bt[i]) * mu; }
            }

            // x-update
            x = cgsolver<T>(Ap, rhs, x_old, inner_max, tol, tol,
                            mag.zero_outside ? mask : no_support, T(0), nullptr);

            // z-update: project (x + b) onto {|z| = M0 inside the mask}. M0 is the
            // mean magnitude of (x + b) over the mask unless it is held fixed.
            // Outside the mask z = x + b (b stays zero there: padding is free)
            // or z = 0 if zero_outside.
            if (history) { z_old = clone(z); }
            {
                auto v = x + b;
                if (mag.estimate_Ms || mag.Ms <= T(0)) {
                    M0 = mean_magnitude(v, mask, nmask);
                }
                z = project_magnitude(v, M0, mask, &z, mag.zero_outside);
                for (size_t i = 0; i < 3; ++i) {
                    b[i] += x[i];
                    b[i] -= z[i];
                }
            }

            // d-update: isotropic TV shrinkage of (grad x + bt)
            T primal_tv = 0, dual_tv = 0;
            std::array<std::array<Array<T>, 3>, 3> grad_x;
            if (use_tv) {
                std::array<std::array<Array<T>, 3>, 3> d_old;
                if (history) {
                    for (size_t i = 0; i < 3; ++i) {
                        for (size_t j = 0; j < 3; ++j) {
                            d_old[i][j] = d[i][j].clone();
                        }
                    }
                }
                for (size_t i = 0; i < 3; ++i) { grad_x[i] = grad_u(x[i]); }

                auto sk = Array<T>::ones(dims) * static_cast<T>(TV_EPSILON);
                for (size_t i = 0; i < 3; ++i) {
                    for (size_t j = 0; j < 3; ++j) {
                        sk += (grad_x[i][j] + bt[i][j]) * (grad_x[i][j] + bt[i][j]);
                    }
                }
                std::transform(std::execution::par_unseq, sk.begin(), sk.end(),
                               sk.begin(), [](T val) { return std::sqrt(val); });

                for (size_t i = 0; i < 3; ++i) {
                    for (size_t j = 0; j < 3; ++j) {
                        auto temp = (grad_x[i][j] + bt[i][j]) / sk;
                        std::transform(
                            std::execution::par_unseq, temp.begin(), temp.end(),
                            sk.begin(), d[i][j].begin(),
                            [lambda_tv, mu](T val, T sk_val) {
                                return std::max(sk_val - lambda_tv / mu, T(0)) * val;
                            });
                        bt[i][j] += grad_x[i][j] - d[i][j];
                    }
                }

                if (history) {
                    // primal ||grad x - d||, dual mu ||grad^T (d_new - d_old)||
                    T p2 = 0, d2 = 0;
                    for (size_t i = 0; i < 3; ++i) {
                        for (size_t j = 0; j < 3; ++j) {
                            auto r = grad_x[i][j] - d[i][j];
                            p2 += sumsq(r);
                        }
                        auto q = divergence(d[i] - d_old[i]);
                        d2 += sumsq(q);
                    }
                    primal_tv = std::sqrt(p2);
                    dual_tv = mu * std::sqrt(d2);
                }
            }

            // convergence: relative change of x and ||x - z||
            auto dx = x - x_old;
            T xnorm = norm(x) + eps;
            T rel_dx = norm(dx) / (norm(x_old) + eps);
            T rel_r = norm(x - z) / xnorm;
            bool converged = rel_dx < xtol && rel_r < xtol;
            if (logger) {
                logger->log(
                    std::format("Outer iter: {}, Ms: {:.6e}, "
                                "||dx||/||x||: {:.6e}, ||x-z||/||x||: {:.6e}\n",
                                iter, M0, rel_dx, rel_r));
            }

            if (history) {
                AdmmIter<T> h;
                h.iter = iter;
                h.primal_tv = primal_tv / xnorm;
                h.dual_tv = dual_tv / xnorm;
                h.primal_mag = rel_r;
                h.dual_mag = rho * norm(z - z_old) / xnorm;
                h.Ms = M0;
                // objective terms at x: 0.5<x,A^TAx> - <x,A^Ty>, TV
                auto Ax = A(x);
                h.data_shifted = T(0.5) * dot(x, Ax) - dot(x, yT);
                T tv = 0;
                if (!use_tv) {
                    for (size_t i = 0; i < 3; ++i) { grad_x[i] = grad_u(x[i]); }
                }
                auto s = Array<T>::zeros(dims);
                for (size_t i = 0; i < 3; ++i) {
                    for (size_t j = 0; j < 3; ++j) {
                        s += grad_x[i][j] * grad_x[i][j];
                    }
                }
                for (auto it = s.begin(); it != s.end(); ++it) {
                    tv += std::sqrt(*it);
                }
                h.tv = lambda_tv * tv;
                history->iters.push_back(h);
            }

            x_old = clone(x);
            if (converged) { break; }
        }

        if (history) {
            history->Ms = M0;
            history->m = clone(x);
            history->b_z = clone(b);
        }
        // return the feasible variable
        return z;
    }

    template VecArray<float>
    regularized_admm(const Function<float> &, const VecArray<float> &,
                     const VecArray<float> &, float, float, size_t, size_t, float,
                     float, const Array<float> &, Logger *,
                     const MagOptions<float> &, AdmmHistory<float> *);
    template VecArray<double>
    regularized_admm(const Function<double> &, const VecArray<double> &,
                     const VecArray<double> &, double, double, size_t, size_t,
                     double, double, const Array<double> &, Logger *,
                     const MagOptions<double> &, AdmmHistory<double> *);
    template VecArray<float> project_sphere(const VecArray<float> &, float,
                                            const VecArray<float> &, float);
    template VecArray<double> project_sphere(const VecArray<double> &, double,
                                             const VecArray<double> &, double);

    template float mean_magnitude(const VecArray<float> &);
    template double mean_magnitude(const VecArray<double> &);
    template VecArray<float> project_magnitude(const VecArray<float> &, float);
    template VecArray<double> project_magnitude(const VecArray<double> &, double);

} // namespace tomocam::opt
