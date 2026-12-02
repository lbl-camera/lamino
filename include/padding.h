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

#ifndef PADDING__H
#define PADDING__H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <system_error>

#include "array.h"
#include "dtypes.h"

namespace tomocam {
    enum class PadType { LEFT, RIGHT, SYMMETRIC };

    // ~sqrt(2): shared by forward/adjoint tools and ReconParams so the padded
    // volume and detector grid sizes agree between simulation and recon
    inline constexpr float DEFAULT_PAD_FACTOR = 1.4142f;

    template <typename T>
    size_t n_pad(size_t n, T factor) {
        auto n2 = static_cast<size_t>(n * factor);
        return 2 * ((n2 - n) / 2);
    }

    // Padded size shared by the volume and the detector (polar) grid. It is
    // always odd: PolarGrid samples q at (k + 0.5) * 2pi/N - pi, which only
    // contains q = 0 and is Hermitian-symmetric for odd N. With even N the
    // forward projection picks up a cos(pi x / N) modulation and a large
    // imaginary part, and A^T A (Toeplitz) no longer matches the forward model.
    template <typename T>
    size_t padded_dim(size_t n, T factor) {
        size_t N = n + n_pad(n, factor);
        if (N % 2 == 0) { N -= 1; }
        if (N < n) {
            throw std::invalid_argument(
                "padded_dim: odd padded size " + std::to_string(N) +
                " is smaller than input size " + std::to_string(n));
        }
        return N;
    }

    // Amplitude convention of projection data. The `forward` program writes the
    // projection of a box of (unpadded) thickness n1_box as
    //     y = (sum of m along the beam) / padded_dim(n1_box),
    // whereas tomocam::forward() on a volume `vol` sampled on a g2 x g3 polar grid
    // returns  (sum of m along the beam) * g2 * g3 / (vol.n1 * vol.n2 * vol.n3)
    // (the polar-grid ifft2 is unnormalised). Hence
    //     y = forward(m) / projection_scale(n1_box, vol, g2, g3).
    // `forward` divides its output by this factor, and the solvers multiply the
    // data by it, so that a reconstruction of `forward` data has the amplitude of
    // the original magnetisation, independent of padding, grid and data range.
    template <typename T>
    T projection_scale(size_t n1_box, const dims_t &vol, size_t g2, size_t g3) {
        const double n1_conv = static_cast<double>(
            padded_dim(n1_box, static_cast<double>(DEFAULT_PAD_FACTOR)));
        const double voxels = static_cast<double>(vol.n1) *
                              static_cast<double>(vol.n2) *
                              static_cast<double>(vol.n3);
        return static_cast<T>(static_cast<double>(g2) * static_cast<double>(g3) *
                              n1_conv / voxels);
    }

    // Largest odd size <= n. Volume n2/n3 must be odd so the NUFFT mode window
    // [-(N-1)/2, (N-1)/2] is centred on the same origin as the polar grid.
    inline size_t odd_dim(size_t n) { return n % 2 == 0 ? n - 1 : n; }

    // Solver volume n2/n3 for detector size d and requested recon size r: never
    // smaller than the (odd) detector, grows to r when r exceeds the detector.
    inline size_t recon_vol_dim(size_t d, size_t r) {
        return std::max(odd_dim(d), odd_dim(r));
    }

    // Solver volume n1 (beam/thickness direction) for requested recon size r:
    // the volume is NOT padded in z. A padded volume adds layers above and below
    // the film that are either free (they absorb data the film model cannot fit)
    // or zeroed (then the isotropic TV sees an |m| -> 0 jump at both surfaces:
    // a magnitude penalty there, weaker in-plane smoothing of the top layer and a
    // low-biased Ms). The forward model has no z periodicity to protect: the
    // type-2 NUFFT evaluates the volume transform at the polar-grid q exactly.
    inline size_t recon_vol_n1(size_t r) { return r; }

    // Projection / polar-grid n2/n3: sqrt(2) padding of the detector, or the
    // requested recon size when that is already larger (no extra padding then).
    // Always odd and >= recon_vol_dim(d, r).
    template <typename T>
    size_t recon_grid_dim(size_t d, size_t r, T factor) {
        return std::max(padded_dim(d, factor), odd_dim(r));
    }

    // Zero-pad the n2/n3 axes of arr to explicit sizes.
    template <typename T>
    Array<T> pad2d(const Array<T> &arr, size_t n2, size_t n3, PadType pad_type) {
        if (n2 < arr.nrows() || n3 < arr.ncols()) {
            throw std::invalid_argument(
                "pad2d: target size is smaller than input size");
        }
        // create and initialize return array
        dims_t dims{arr.nslices(), n2, n3};
        Array<T> arr2(dims);

        // assume symmetric padding by default
        size_t d1, d2;
        if (pad_type == PadType::RIGHT) {
            d1 = d2 = 0;
        } else if (pad_type == PadType::LEFT) {
            d1 = n2 - arr.nrows();
            d2 = n3 - arr.ncols();
        } else {
            d1 = (n2 - arr.nrows()) / 2;
            d2 = (n3 - arr.ncols()) / 2;
        }

        for (size_t i = 0; i < arr.nslices(); i++) {
            Slice<T> in = arr.slice(i, i + 1);
            Slice<T> out = arr2.slice(i, i + 1);
            for (size_t j = 0; j < arr.nrows(); j++) {
                std::copy(in.begin() + j * arr.ncols(),
                          in.begin() + j * arr.ncols() + arr.ncols(),
                          out.begin() + (j + d1) * arr2.ncols() + d2);
            }
        }
        return arr2;
    }

    template <typename T>
    Array<T> pad2d(const Array<T> &arr, T factor, PadType pad_type) {

        // if factor is zero, return copy of input array
        if (factor - 1 < 1.e-06) { return arr.clone(); }

        return pad2d(arr, padded_dim(arr.nrows(), factor),
                     padded_dim(arr.ncols(), factor), pad_type);
    }

    template <typename T>
    Array<T> crop2d(const Array<T> &arr, dims_t new_dims, PadType pad_type) {

        auto crop_size = arr.dims() - new_dims;
        if ((crop_size.n2 == 0) && (crop_size.n3 == 0)) { return arr.clone(); }

        Array<T> arr2(new_dims);

        // assume symmetric padding by default
        size_t d1, d2;
        if (pad_type == PadType::RIGHT) {
            d1 = d2 = 0;
        } else if (pad_type == PadType::LEFT) {
            d1 = crop_size.n2;
            d2 = crop_size.n3;
        } else {
            d1 = crop_size.n2 / 2;
            d2 = crop_size.n3 / 2;
        }

        for (size_t i = 0; i < new_dims.n1; i++) {
            Slice<T> in = arr.slice(i, i + 1);
            Slice<T> out = arr2.slice(i, i + 1);
            for (size_t j = 0; j < new_dims.n2; j++) {
                std::copy(in.begin() + (j + d1) * arr.ncols() + d2,
                          in.begin() + (j + d1) * arr.ncols() + d2 + new_dims.n3,
                          out.begin() + j * arr2.ncols());
            }
        }
        return arr2;
    }

    // pad `arr` into a zero-initialized array of `new_dims`, placing `arr`
    // starting at `offset` along each axis (e.g. offset={0,0,0} = zero
    // right-pad).
    template <typename T>
    Array<T> pad3d(const Array<T> &arr, dims_t new_dims, dims_t offset) {
        Array<T> arr2 = Array<T>::zeros(new_dims);
        for (size_t i = 0; i < arr.nslices(); i++) {
            Slice<T> in = arr.slice(i, i + 1);
            Slice<T> out = arr2.slice(offset.n1 + i, offset.n1 + i + 1);
            for (size_t j = 0; j < arr.nrows(); j++) {
                std::copy(in.begin() + j * arr.ncols(),
                          in.begin() + j * arr.ncols() + arr.ncols(),
                          out.begin() + (j + offset.n2) * arr2.ncols() + offset.n3);
            }
        }
        return arr2;
    }

    template <typename T>
    auto pad3d(const Array<T> &arr, T factor, PadType pad_type) -> Array<T> {

        if (factor - 1 < 1.e-06) { return arr.clone(); }

        // calculate new dims
        auto n1 = padded_dim(arr.nslices(), factor);
        auto n2 = padded_dim(arr.nrows(), factor);
        auto n3 = padded_dim(arr.ncols(), factor);
        dims_t dims{n1, n2, n3};

        auto pad_size = dims - arr.dims();

        // assume symmetric padding
        dims_t d = pad_size / 2;
        if (pad_type == PadType::RIGHT) {
            d = dims_t(0, 0, 0);
        } else if (pad_type == PadType::LEFT) {
            d = pad_size;
        }
        return pad3d(arr, dims, d);
    }

    // crop a `new_dims`-sized block out of `arr`, reading starting at
    // `offset` along each axis.
    template <typename T>
    Array<T> crop3d(const Array<T> &arr, dims_t new_dims, dims_t offset) {
        Array<T> arr2(new_dims);
        for (size_t i = 0; i < new_dims.n1; i++) {
            Slice<T> in = arr.slice(i + offset.n1, i + offset.n1 + 1);
            Slice<T> out = arr2.slice(i, i + 1);
            for (size_t j = 0; j < new_dims.n2; j++) {
                std::copy(in.begin() + (j + offset.n2) * arr.ncols() + offset.n3,
                          in.begin() + (j + offset.n2) * arr.ncols() + offset.n3 +
                              new_dims.n3,
                          out.begin() + j * arr2.ncols());
            }
        }
        return arr2;
    }

    template <typename T>
    Array<T> crop3d(const Array<T> &arr, dims_t new_dims, PadType pad_type) {

        auto crop_size = arr.dims() - new_dims;
        if ((crop_size.n1 == 0) && (crop_size.n2 == 0) && (crop_size.n3 == 0))
            return arr.clone();

        dims_t d = crop_size / 2;
        if (pad_type == PadType::RIGHT)
            d = dims_t(0, 0, 0);
        else if (pad_type == PadType::LEFT)
            d = crop_size;

        return crop3d(arr, new_dims, d);
    }
} // namespace tomocam
#endif // PADDING__H
