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
#ifndef TOMOCAM_RECON_PARAMS_H
#define TOMOCAM_RECON_PARAMS_H

#include <array>
#include <cstddef>
#include <format>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include "array.h"
#include "logger.h"
#include "padding.h"

namespace tomocam {

    template <typename T>
    struct Dataset_t {
        Array<T> projs;
        std::vector<T> angles;
        T gamma;
        T beta = T(0);
        std::vector<std::array<T, 2>> shifts;
    };

    struct ReconParams {
        // true: constant magnitude |m| = Ms inside the mask with TV (ADMM);
        // false: unregularized CG
        bool const_mag = false;
        std::array<size_t, 3> recon_dims = {0, 0, 0};
        std::string mask_file = ""; // binary support for const_mag; "" = all voxels
        // size {n1, n2, n3} of the centred mask window; parse_recon_params defaults
        // it to recon_dims ({0, 0, 0} is also treated as recon_dims)
        std::array<size_t, 3> mask_dims = {0, 0, 0};
        size_t maxIters = 100;
        size_t innerIters = 1;
        // const_mag: number of CG iterations used to initialise the non-convex
        // ADMM instead of the raw backprojection (0: off)
        size_t warm_start_iters = 50;
        // run the whole GPU reconstruction (operators and solver) in double
        // precision; the projections are read in float and converted
        bool recon_double = false;
        // const_mag options; defaults keep rho = mu, Ms estimated every
        // iteration, padding left free
        float lambda = 0.1f; // TV weight, 0 switches TV off
        float mu = 10.0f;    // TV split penalty (and magnitude penalty if rho = 0)
        float rho = 0.0f;    // magnitude split penalty, 0: use mu
        float Ms = 0.0f;
        bool estimate_Ms = true;
        bool zero_outside = false;
        float tol = 1e-5f;
        float xtol = 1e-5f;
        float PAD_FACTOR = DEFAULT_PAD_FACTOR;
        LogMode logMode = LogMode::STDOUT;
        std::string logfile = "";

        void print(std::ostream &os) const {
            os << "Reconstruction Parameters:\n";
            os << "  max_iters: " << maxIters << "\n";
            os << std::format("  recon_dims: [{}, {}, {}]\n", recon_dims[0],
                              recon_dims[1], recon_dims[2]);
            if (!mask_file.empty()) os << "  mask: " << mask_file << "\n";
            if (mask_dims != recon_dims)
                os << std::format("  mask_dims: [{}, {}, {}]\n", mask_dims[0],
                                  mask_dims[1], mask_dims[2]);
            os << "  precision: " << (recon_double ? "double" : "float") << "\n";
            os << "  tol: " << tol << "\n";
            os << "  xtol: " << xtol << "\n";
            if (!const_mag) {
                os << "  solver: unregularized CG\n";
                return;
            }
            os << "  warm_start_iters: " << warm_start_iters
               << (warm_start_iters > 0 ? "" : " (off)") << "\n";
            os << "  solver: constant magnitude + TV (ADMM)\n";
            os << "    inner_iters: " << innerIters << "\n";
            os << "    lambda: " << lambda << (lambda > 0 ? "" : " (TV off)")
               << "\n";
            os << "    mu: " << mu << "\n";
            os << "    rho: " << rho << (rho > 0 ? "" : " (= mu)") << "\n";
            os << "    estimate_Ms: " << (estimate_Ms ? "on" : "off");
            if (!estimate_Ms) os << " (Ms = " << Ms << ")";
            os << "\n";
            os << "    zero_outside: " << (zero_outside ? "on" : "off") << "\n";
        }
    };
} // namespace tomocam

#endif // TOMOCAM_RECON_PARAMS_H
