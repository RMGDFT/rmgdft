/*
 *
 * Copyright 2026 The RMG Project Developers. See the COPYRIGHT file
 * at the top-level directory of this distribution or in the current
 * directory.
 *
 * This file is part of RMG.
 * RMG is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 2 of the License, or
 * any later version.
 *
 * RMG is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 *  along with this program.  If not, see <http://www.gnu.org/licenses/>.
 *
*/

#ifndef RMG_RANDOM_START_H
#define RMG_RANDOM_START_H 1

// Smooth random starting states for the multigrid solver (random_unoccupied_start, used in Init).
//
// A state is white noise convolved with a Gaussian of width sigma grid points along each grid axis (three
// separable 1D passes). This is the real-space form of the low-pass filter exp(-|G|^2 / (f^2 Gmax^2)) with
// f = 0.25 (sigma = sqrt(2)/(pi f) = 1.8 grid points): white noise has most of its weight at the grid
// cutoff and such states converge slowly and slow the SCF; smoothed noise is still a random mix of many
// plane waves, so it overlaps every low eigenvector.
//
// The noise is a deterministic function of the global grid point (periodic), the state, the spinor
// component and a stream number. Each rank generates the noise for its own points plus a halo of
// ceil(3 sigma) points itself, so no communication is needed (an FFT based filter cost two distributed
// FFTs per state, minutes for thousands of states on thousands of ranks), and the result is bit-identical
// for every rank count and layout. Only the normalization needs one reduction for all states together.

#include <cstdint>
#include <cmath>
#include <complex>
#include <vector>
#include <typeinfo>

namespace rmg_random_start {

const double gcut_fraction = 0.25;

inline double noise(uint64_t gidx, uint64_t st, uint64_t comp, uint64_t stream)
{
    uint64_t z = gidx * 0x9E3779B97F4A7C15ULL ^ (st + 1) * 0xBF58476D1CE4E5B9ULL ^
                 (comp + 1) * 0x94D049BB133111EBULL ^ (stream + 7) * 0xD6E8FEB86659FD93ULL;
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z = z ^ (z >> 31);
    return 2.0 * ((double)(z >> 11) * (1.0 / 9007199254740992.0)) - 1.0;   // uniform in [-1, 1)
}

inline int wrap(long i, int n) { long m = i % n; return (int)(m < 0 ? m + n : m); }

// One smoothed real field on the local box [PXO, PXO+PX0) x ... of a periodic NX x NY x NZ grid,
// stored as out[(ix*PY0 + iy)*PZ0 + iz].
inline void smooth_field(double *out, int NX, int NY, int NZ, int PX0, int PY0, int PZ0,
                         int PXO, int PYO, int PZO, uint64_t st, uint64_t comp, uint64_t stream)
{
    const double sigma = std::sqrt(2.0) / (M_PI * gcut_fraction);
    const int R = (int)std::ceil(3.0 * sigma);
    const int K = 2 * R + 1;
    std::vector<double> w(K);
    double wsum = 0.0;
    for(int k = 0; k < K; k++) { double x = k - R; w[k] = std::exp(-0.5 * x * x / (sigma * sigma)); wsum += w[k]; }
    for(int k = 0; k < K; k++) w[k] /= wsum;

    const int EX = PX0 + 2 * R, EY = PY0 + 2 * R, EZ = PZ0 + 2 * R;
    // noise on the extended box
    std::vector<double> a((size_t)EX * EY * EZ);
    for(int ix = 0; ix < EX; ix++)
    {
        uint64_t gx = (uint64_t)wrap((long)PXO + ix - R, NX);
        for(int iy = 0; iy < EY; iy++)
        {
            uint64_t gy = (uint64_t)wrap((long)PYO + iy - R, NY);
            for(int iz = 0; iz < EZ; iz++)
            {
                uint64_t gz = (uint64_t)wrap((long)PZO + iz - R, NZ);
                a[((size_t)ix * EY + iy) * EZ + iz] = noise((gx * (uint64_t)NY + gy) * (uint64_t)NZ + gz, st, comp, stream);
            }
        }
    }
    // x pass: EX -> PX0
    std::vector<double> b((size_t)PX0 * EY * EZ, 0.0);
    for(int ix = 0; ix < PX0; ix++)
        for(int k = 0; k < K; k++)
        {
            const double *src = &a[((size_t)(ix + k) * EY) * EZ];
            double *dst = &b[((size_t)ix * EY) * EZ];
            for(size_t j = 0; j < (size_t)EY * EZ; j++) dst[j] += w[k] * src[j];
        }
    // y pass: EY -> PY0
    std::vector<double> c((size_t)PX0 * PY0 * EZ, 0.0);
    for(int ix = 0; ix < PX0; ix++)
        for(int iy = 0; iy < PY0; iy++)
            for(int k = 0; k < K; k++)
            {
                const double *src = &b[((size_t)ix * EY + iy + k) * EZ];
                double *dst = &c[((size_t)ix * PY0 + iy) * EZ];
                for(int iz = 0; iz < EZ; iz++) dst[iz] += w[k] * src[iz];
            }
    // z pass: EZ -> PZ0
    for(int ix = 0; ix < PX0; ix++)
        for(int iy = 0; iy < PY0; iy++)
        {
            const double *src = &c[((size_t)ix * PY0 + iy) * EZ];
            double *dst = &out[((size_t)ix * PY0 + iy) * PZ0];
            for(int iz = 0; iz < PZ0; iz++)
            {
                double s = 0.0;
                for(int k = 0; k < K; k++) s += w[k] * src[iz + k];
                dst[iz] = s;
            }
        }
}

inline void store(double &x, double re, double) { x = re; }
inline void store(std::complex<double> &x, double re, double im) { x = std::complex<double>(re, im); }

// Fill psi (ncomp spinor components of PX0*PY0*PZ0 points each) of state st with a smooth random state.
// Purely local; returns the local sum of |psi|^2 (normalize with one reduction over all states).
template <typename T>
double fill_state(T *psi, int NX, int NY, int NZ, int PX0, int PY0, int PZ0, int PXO, int PYO, int PZO,
                  int ncomp, int st, int stream)
{
    const bool is_cmplx = (typeid(T) == typeid(std::complex<double>));
    const size_t pbasis = (size_t)PX0 * PY0 * PZ0;
    std::vector<double> re(pbasis), im(is_cmplx ? pbasis : 0);
    double norm2 = 0.0;
    for(int c = 0; c < ncomp; c++)
    {
        smooth_field(re.data(), NX, NY, NZ, PX0, PY0, PZ0, PXO, PYO, PZO, st, c, 2 * stream);
        if(is_cmplx) smooth_field(im.data(), NX, NY, NZ, PX0, PY0, PZ0, PXO, PYO, PZO, st, c, 2 * stream + 1);
        for(size_t i = 0; i < pbasis; i++)
        {
            double ri = is_cmplx ? im[i] : 0.0;
            store(psi[i + c * pbasis], re[i], ri);
            norm2 += re[i] * re[i] + ri * ri;
        }
    }
    return norm2;
}

}  // namespace rmg_random_start

#endif
