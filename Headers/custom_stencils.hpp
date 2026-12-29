#pragma once

#include "xplatform.h"
#include "periodic_halo.hpp"
#include <cassert>
#include <cmath>
#include <complex>
#include <cstddef>
#include <type_traits>
#include <vector>

// ============================================================================
// custom_stencils.hpp
// ============================================================================
// Device-side finite-difference stencil structures, precision conversion
// traits, shifted Hamiltonian matvec kernels, and full Kohn-Sham residual
// evaluators for RMGDFT's GPU RMM-DIIS multigrid eigensolver and
// preconditioner port (FiniteDiff / MgEigState / Mgrid).
//
// Design:
//   - Stencils are represented as compact, pass-by-value `CustomStencil`
//     structs containing a central weight and up to `MaxOffTaps` off-center
//     `(dx, dy, dz, weight)` taps (168 max for fine grids up to 12th order
//     across 13 Bravais axes; 26 max for coarse 2nd-order multigrid levels).
//   - Passing `CustomStencil` by value places the tap tables directly into GPU
//     constant/parameter memory for broadcast reads across all threads.
// ============================================================================

// ============================================================================
// 1. PRECISION TRAITS & COMPLEX HELPERS
// ============================================================================

// Maps canonical wavefunction types (`float`, `double`, `std::complex<float>`,
// `std::complex<double>`) to their real scalar type (`RealT`), reduced-
// precision multigrid/Gram type (`LowT`), and matching stencil weight type
// (`WeightT`), plus device-side downcasting (`to_low`).
template <typename T> struct PrecisionTraits;

template <> struct PrecisionTraits<float> {
    using RealT = float;
    using LowT = float;
    using WeightT = float;
    HIP_DEVICE static inline LowT to_low(float x) { return x; }
};

template <> struct PrecisionTraits<double> {
    using RealT = double;
    using LowT = float;
    using WeightT = double;
    HIP_DEVICE static inline LowT to_low(double x) {
        return static_cast<float>(x);
    }
};

template <> struct PrecisionTraits<std::complex<float>> {
    using RealT = float;
    using LowT = std::complex<float>;
    using WeightT = std::complex<float>;
    HIP_DEVICE static inline LowT to_low(std::complex<float> x) { return x; }
};

template <> struct PrecisionTraits<std::complex<double>> {
    using RealT = double;
    using LowT = std::complex<float>;
    using WeightT = std::complex<double>;
    HIP_DEVICE static inline LowT to_low(std::complex<double> x) {
        return std::complex<float>(static_cast<float>(x.real()),
                                   static_cast<float>(x.imag()));
    }
};

// Device multiplication helpers for real field values (extracts real part of
// complex weight when k = 0 uses real wavefunctions).
HIP_DEVICE inline float stencil_mul_add_real(float w, float v) { return w * v; }
HIP_DEVICE inline double stencil_mul_add_real(double w, double v) {
    return w * v;
}
HIP_DEVICE inline float stencil_mul_add_real(std::complex<float> w, float v) {
    return w.real() * v;
}
HIP_DEVICE inline double stencil_mul_add_real(std::complex<double> w,
                                              double v) {
    return w.real() * v;
}

// Device multiplication helpers for complex field values (supports both
// complex Bloch weights at k != 0 and real weights at Gamma / coarse grids).
HIP_DEVICE inline std::complex<float>
stencil_mul_add_complex(std::complex<float> w, std::complex<float> v) {
    return std::complex<float>(w.real() * v.real() - w.imag() * v.imag(),
                               w.real() * v.imag() + w.imag() * v.real());
}

HIP_DEVICE inline std::complex<double>
stencil_mul_add_complex(std::complex<double> w, std::complex<double> v) {
    return std::complex<double>(w.real() * v.real() - w.imag() * v.imag(),
                                w.real() * v.imag() + w.imag() * v.real());
}

HIP_DEVICE inline std::complex<float>
stencil_mul_add_complex(float w, std::complex<float> v) {
    return std::complex<float>(w * v.real(), w * v.imag());
}

HIP_DEVICE inline std::complex<double>
stencil_mul_add_complex(double w, std::complex<double> v) {
    return std::complex<double>(w * v.real(), w * v.imag());
}

// ============================================================================
// 2. STATELESS 3D STENCIL STRUCTURES
// ============================================================================

// Single finite-difference stencil entry with integer grid offset `(dx, dy, dz)`
// and weight `weight`.
template <typename WeightT> struct StencilTap {
    int dx = 0;
    int dy = 0;
    int dz = 0;
    WeightT weight{};
};

// Fixed-capacity, pass-by-value 3D finite-difference stencil table separating
// the central tap `(0, 0, 0)` from `num_off_taps` off-center neighbor taps.
template <typename WeightT, int MaxOffTaps> struct CustomStencil {
    WeightT center_weight{};
    int num_off_taps = 0;
    int dx[MaxOffTaps]{};
    int dy[MaxOffTaps]{};
    int dz[MaxOffTaps]{};
    WeightT weights[MaxOffTaps]{};
};

// Fine-grid stencil type sized for up to 12th-order FD across 13 Bravais axes
// (13 * 12 = 156 off-center taps <= 168).
template <typename WeightT> using FineStencil8th = CustomStencil<WeightT, 168>;

// Coarse-grid 2nd-order multigrid stencil type (up to 13 * 2 = 26 -> <= 62
// off-center taps on active lattice axes).
template <typename WeightT> using CoarseStencil2nd = CustomStencil<WeightT, 26>;

// Converts a `std::complex<double>` tap weight into target precision `OutWeightT`.
template <typename OutWeightT>
inline OutWeightT convert_tap_weight(std::complex<double> w) {
    if constexpr (std::is_same_v<OutWeightT, float>) {
        return static_cast<float>(w.real());
    } else if constexpr (std::is_same_v<OutWeightT, double>) {
        return w.real();
    } else if constexpr (std::is_same_v<OutWeightT, std::complex<float>>) {
        return std::complex<float>(static_cast<float>(w.real()),
                                   static_cast<float>(w.imag()));
    } else {
        return w;
    }
}

// Compiles a `std::vector<StencilTap<std::complex<double>>>` into a fixed-size
// `CustomStencil<WeightT, MaxOffTaps>`, verifying that every tap offset fits
// within `[-HaloRadius, HaloRadius]`.
template <typename WeightT, int HaloRadius, int MaxOffTaps>
inline CustomStencil<WeightT, MaxOffTaps> make_custom_stencil(
    const std::vector<StencilTap<std::complex<double>>> &user_taps) {
    CustomStencil<WeightT, MaxOffTaps> st{};
    int off_count = 0;

    for (const auto &tap : user_taps) {
        assert(tap.dx >= -HaloRadius && tap.dx <= HaloRadius);
        assert(tap.dy >= -HaloRadius && tap.dy <= HaloRadius);
        assert(tap.dz >= -HaloRadius && tap.dz <= HaloRadius);

        WeightT w_conv = convert_tap_weight<WeightT>(tap.weight);
        if (tap.dx == 0 && tap.dy == 0 && tap.dz == 0) {
            st.center_weight += w_conv;
        } else {
            assert(off_count < MaxOffTaps);
            st.dx[off_count] = tap.dx;
            st.dy[off_count] = tap.dy;
            st.dz[off_count] = tap.dz;
            st.weights[off_count] = w_conv;
            ++off_count;
        }
    }
    st.num_off_taps = off_count;
    return st;
}

// Evaluates the 3D finite-difference stencil `stencil` at ghost-padded voxel
// `(gx, gy, gz)` of a single state `field_state` (assumes ghost halos are
// already populated).
template <typename FieldT, typename WeightT, int MaxOffTaps>
HIP_DEVICE inline FieldT
eval_stateless_stencil_3d(const FieldT *HIP_RESTRICT field_state, int gx,
                          int gy, int gz, int Gy, int Gz,
                          const CustomStencil<WeightT, MaxOffTaps> &stencil) {
    size_t c_idx = (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                    static_cast<size_t>(gy)) *
                       static_cast<size_t>(Gz) +
                   static_cast<size_t>(gz);

    FieldT acc{};
    if constexpr (std::is_same_v<FieldT, float> ||
                  std::is_same_v<FieldT, double>) {
        acc = stencil_mul_add_real(stencil.center_weight, field_state[c_idx]);
        for (int t = 0; t < stencil.num_off_taps; ++t) {
            int nx = gx + stencil.dx[t];
            int ny = gy + stencil.dy[t];
            int nz = gz + stencil.dz[t];
            size_t n_idx = (static_cast<size_t>(nx) * static_cast<size_t>(Gy) +
                            static_cast<size_t>(ny)) *
                               static_cast<size_t>(Gz) +
                           static_cast<size_t>(nz);
            acc += stencil_mul_add_real(stencil.weights[t], field_state[n_idx]);
        }
    } else {
        acc =
            stencil_mul_add_complex(stencil.center_weight, field_state[c_idx]);
        for (int t = 0; t < stencil.num_off_taps; ++t) {
            int nx = gx + stencil.dx[t];
            int ny = gy + stencil.dy[t];
            int nz = gz + stencil.dz[t];
            size_t n_idx = (static_cast<size_t>(nx) * static_cast<size_t>(Gy) +
                            static_cast<size_t>(ny)) *
                               static_cast<size_t>(Gz) +
                           static_cast<size_t>(nz);
            acc +=
                stencil_mul_add_complex(stencil.weights[t], field_state[n_idx]);
        }
    }
    return acc;
}
// ============================================================================
// 3. SHIFTED HAMILTONIAN & FINE-GRID RESIDUAL KERNELS
// ============================================================================

// ============================================================================
// apply_shifted_hamiltonian_noncoll_kernel
// ============================================================================
// Applies the shifted noncollinear local Kohn-Sham operator across interior
// voxels of all `my_states` 2-component spinors in reduced precision
// (`FieldT = std::complex<float>`):
//
//   (A u)_up = T_k u_up + (V_uu - eigvals[b]) * u_up + V_ud * u_dn
//   (A u)_dn = T_k u_dn + conj(V_ud) * u_up + (V_dd - eigvals[b]) * u_dn
//
// Memory layouts:
//   - u, Au : [my_states, 2, Gx, Gy, Gz] (spin 0 = up, spin 1 = dn)
//   - vloc  : [4, Gx, Gy, Gz] -> [V_uu, Re(V_ud), Im(V_ud), V_dd]
//   - eigvals: [my_states] (shared eigenvalue per 2-component spinor state)
// ============================================================================
template <typename FieldT, int HaloRadius, int MaxOffTaps>
HIP_GLOBAL void apply_shifted_hamiltonian_noncoll_kernel(
    const FieldT *HIP_RESTRICT u, FieldT *HIP_RESTRICT Au,
    const float *HIP_RESTRICT vloc, const float *HIP_RESTRICT eigvals, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz,
    GPU_BIG_ARG(CustomStencil<typename PrecisionTraits<FieldT>::WeightT, MaxOffTaps>)
        stencil_arg) {
    using WeightT = typename PrecisionTraits<FieldT>::WeightT;
    const auto &stencil = GPU_BIG_ARG_REF(stencil_arg);

    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int b = static_cast<int>(blockIdx.z) / Nx;

    if (iz >= Nz || iy >= Ny)
        return;

    int gx = ix + HaloRadius;
    int gy = iy + HaloRadius;
    int gz = iz + HaloRadius;

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;

    size_t grid_idx = (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                       static_cast<size_t>(gy)) *
                          static_cast<size_t>(Gz) +
                      static_cast<size_t>(gz);

    const FieldT *u_up_state = u + static_cast<size_t>(2 * b + 0) * state_stride;
    const FieldT *u_dn_state = u + static_cast<size_t>(2 * b + 1) * state_stride;

    size_t idx_up = static_cast<size_t>(2 * b + 0) * state_stride + grid_idx;
    size_t idx_dn = static_cast<size_t>(2 * b + 1) * state_stride + grid_idx;

    // 1. Diagonal kinetic stencil T_k applied independently to up and down
    FieldT tu_up = eval_stateless_stencil_3d<FieldT, WeightT, MaxOffTaps>(
        u_up_state, gx, gy, gz, Gy, Gz, stencil);
    FieldT tu_dn = eval_stateless_stencil_3d<FieldT, WeightT, MaxOffTaps>(
        u_dn_state, gx, gy, gz, Gy, Gz, stencil);

    // 2. Load 2x2 Hermitian local potential components at grid_idx
    float v_uu = vloc[0 * state_stride + grid_idx];
    float v_ud_re = vloc[1 * state_stride + grid_idx];
    float v_ud_im = vloc[2 * state_stride + grid_idx];
    float v_dd = vloc[3 * state_stride + grid_idx];

    float eig = eigvals[b];
    FieldT u_up = u[idx_up];
    FieldT u_dn = u[idx_dn];

    // 3. Apply (V_loc - eig * I) * [u_up; u_dn]
    FieldT v_ud(v_ud_re, v_ud_im);
    FieldT v_du(v_ud_re, -v_ud_im);

    Au[idx_up] = tu_up + u_up * (v_uu - eig) + stencil_mul_add_complex(v_ud, u_dn);
    Au[idx_dn] = tu_dn + stencil_mul_add_complex(v_du, u_up) + u_dn * (v_dd - eig);
}
// ============================================================================
// apply_shifted_hamiltonian_kernel
// ============================================================================
// Applies the shifted local Kohn-Sham / Helmholtz operator across interior
// voxels of all `my_band_states` in reduced precision (`FieldT = float` or
// `std::complex<float>`):
//     Au[b, r] = (T_k u[b])[r] + (V_loc[r] - eigvals[b]) * u[b, r]
// Used inside the Chebyshev polynomial smoother on both Level 0 and coarse
// multigrid Helmholtz levels (`V_loc = 0`, `eigvals = 0`).
// ============================================================================
template <typename FieldT, int HaloRadius, int MaxOffTaps>
HIP_GLOBAL void apply_shifted_hamiltonian_kernel(
    const FieldT *HIP_RESTRICT u, FieldT *HIP_RESTRICT Au,
    const float *HIP_RESTRICT vloc, const float *HIP_RESTRICT eigvals, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz,
    GPU_BIG_ARG(CustomStencil<typename PrecisionTraits<FieldT>::WeightT, MaxOffTaps>)
        stencil_arg) {
    using WeightT = typename PrecisionTraits<FieldT>::WeightT;
    const auto &stencil = GPU_BIG_ARG_REF(stencil_arg);

    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int b = static_cast<int>(blockIdx.z) / Nx;

    if (iz >= Nz || iy >= Ny)
        return;

    int gx = ix + HaloRadius;
    int gy = iy + HaloRadius;
    int gz = iz + HaloRadius;

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;

    size_t grid_idx = (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                       static_cast<size_t>(gy)) *
                          static_cast<size_t>(Gz) +
                      static_cast<size_t>(gz);
    size_t idx = static_cast<size_t>(b) * state_stride + grid_idx;

    const FieldT *u_state = u + static_cast<size_t>(b) * state_stride;
    FieldT tu = eval_stateless_stencil_3d<FieldT, WeightT, MaxOffTaps>(
        u_state, gx, gy, gz, Gy, Gz, stencil);

    float shift = vloc[grid_idx] - eigvals[b];
    Au[idx] = tu + u[idx] * shift;
}

// Host launcher for `apply_shifted_hamiltonian_kernel` (collinear `nspin == 1`
// and noncollinear `nspin == 2`). Uses `if constexpr` so real instantiations
// (`float` / `double`) never instantiate the complex 2x2 spinor kernel.
template <typename FieldT, int HaloRadius, int MaxOffTaps>
inline void launch_shifted_hamiltonian(
    FieldT *d_u, FieldT *d_Au, const float *d_vloc, const float *d_eigvals,
    int my_band_states, int Nx, int Ny, int Nz, int Gx, int Gy, int Gz,
    const CustomStencil<typename PrecisionTraits<FieldT>::WeightT, MaxOffTaps>
        &stencil,
    bool periodic = true, gpuStream_t stream = nullptr, int nspin = 1) {
    if (my_band_states <= 0)
        return;

    const int total_spin_grids = my_band_states * nspin;
    launch_fill_periodic_halo<FieldT, HaloRadius>(
        d_u, total_spin_grids, Nx, Ny, Nz, Gx, Gy, Gz, periodic, stream);

    dim3 threads(64, 4, 1);
    dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                static_cast<unsigned int>((Ny + 3) / 4),
                static_cast<unsigned int>(my_band_states * Nx));

    if constexpr (std::is_same_v<FieldT, std::complex<float>> ||
                  std::is_same_v<FieldT, std::complex<double>>) {
        if (nspin == 2) {
            GPU_LAUNCH((apply_shifted_hamiltonian_noncoll_kernel<FieldT, HaloRadius, MaxOffTaps>), blocks, threads, 0, stream, d_u, d_Au, d_vloc, d_eigvals,
                                                 Nx, Ny, Nz, Gx, Gy, Gz,
                                                 GPU_BIG_ARG_PASS(stencil, stream));
            GPU_CHECK_LAUNCH("apply_shifted_hamiltonian_noncoll_kernel");
            return;
        }
    }

    GPU_LAUNCH((apply_shifted_hamiltonian_kernel<FieldT, HaloRadius, MaxOffTaps>), blocks, threads, 0, stream, d_u, d_Au, d_vloc, d_eigvals, Nx, Ny,
                                         Nz, Gx, Gy, Gz, GPU_BIG_ARG_PASS(stencil, stream));
    GPU_CHECK_LAUNCH("apply_shifted_hamiltonian_kernel");
}

// ============================================================================
// fine_residual_and_downcast_kernel
// ============================================================================
// Evaluates the full Kohn-Sham residual in canonical precision (`WaveT`) on
// the finest grid (assumes ghost halos on `psi` are already populated):
//     H psi = (T_k + V_loc) psi + V_nl |psi>
//     res   = eigvals[b] * psi - H psi
// Optionally writes the canonical residual to `r_wave` and/or downcasts it
// into reduced precision (`r_32`, `LowT`) in a single fused memory pass.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void fine_residual_and_downcast_kernel(
    const WaveT *HIP_RESTRICT psi, const WaveT *HIP_RESTRICT vnl,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT vloc,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT eigvals,
    typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT r_32,
    WaveT *HIP_RESTRICT r_wave, int Nx, int Ny, int Nz, int Gx, int Gy, int Gz,
    GPU_BIG_ARG(CustomStencil<typename PrecisionTraits<WaveT>::WeightT, 168>) stencil_arg) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;
    using WeightT = typename PrecisionTraits<WaveT>::WeightT;
    const auto &stencil = GPU_BIG_ARG_REF(stencil_arg);
    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int b = static_cast<int>(blockIdx.z) / Nx;
    if (iz >= Nz || iy >= Ny)
        return;
    int gx = ix + HaloRadius;
    int gy = iy + HaloRadius;
    int gz = iz + HaloRadius;
    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;
    size_t grid_idx = (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                       static_cast<size_t>(gy)) *
                          static_cast<size_t>(Gz) +
                      static_cast<size_t>(gz);
    size_t idx = static_cast<size_t>(b) * state_stride + grid_idx;
    const WaveT *psi_state = psi + static_cast<size_t>(b) * state_stride;
    WaveT tpsi = eval_stateless_stencil_3d<WaveT, WeightT, 168>(
        psi_state, gx, gy, gz, Gy, Gz, stencil);
    RealT v_val = vloc[grid_idx];
    RealT eig_val = eigvals[b];
    WaveT hpsi = tpsi + psi[idx] * v_val + vnl[idx];
    WaveT res = psi[idx] * eig_val - hpsi;
    if (r_wave != nullptr) {
        r_wave[idx] = res;
    }
    if (r_32 != nullptr) {
        r_32[idx] = PrecisionTraits<WaveT>::to_low(res);
    }
}

// Host launcher for `fine_residual_and_downcast_kernel`: infers the active
// ghost halo radius `(Gx - Nx) / 2` (4, 5, or 6) and dispatches the matching
// compiled `CustomStencil` instantiation.
template <typename WaveT>
inline void launch_fine_residual_and_downcast(
    const WaveT *d_psi, const WaveT *d_vnl,
    const typename PrecisionTraits<WaveT>::RealT *d_vloc_wave,
    const typename PrecisionTraits<WaveT>::RealT *d_eig_wave,
    typename PrecisionTraits<WaveT>::LowT *d_r_32, int my_band_states, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz,
    const std::vector<StencilTap<std::complex<double>>> &fine_taps,
    gpuStream_t stream = nullptr, WaveT *d_r_wave = nullptr) {
    if (my_band_states <= 0)
        return;
    using WeightT = typename PrecisionTraits<WaveT>::WeightT;
    const int halo_r = (Gx - Nx) / 2;
    dim3 threads(64, 4, 1);
    dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                static_cast<unsigned int>((Ny + 3) / 4),
                static_cast<unsigned int>(my_band_states * Nx));
    auto launch_hr = [&](auto h_tag) {
        constexpr int H = decltype(h_tag)::value;
        auto stencil = make_custom_stencil<WeightT, H, 168>(fine_taps);
        GPU_LAUNCH((fine_residual_and_downcast_kernel<WaveT, H>), blocks, threads, 0, stream, d_psi, d_vnl, d_vloc_wave, d_eig_wave, d_r_32, d_r_wave, Nx, Ny, Nz, Gx,
            Gy, Gz, GPU_BIG_ARG_PASS(stencil, stream));
        GPU_CHECK_LAUNCH("fine_residual_and_downcast_kernel");
    };
    if (halo_r == 4)      launch_hr(std::integral_constant<int, 4>{});
    else if (halo_r == 5) launch_hr(std::integral_constant<int, 5>{});
    else                  launch_hr(std::integral_constant<int, 6>{});
}

// ============================================================================
// fine_residual_and_downcast_noncoll_kernel
// ============================================================================
// Evaluates the full noncollinear Kohn-Sham residual in canonical precision
// (`WaveT = std::complex<double>` or `std::complex<float>`) on the finest grid
// (assumes periodic/Dirichlet halos on both spin components of `psi` are
// already populated):
//
//   (H psi)_up = T_k psi_up + V_uu * psi_up + V_ud * psi_dn + vnl_up
//   (H psi)_dn = T_k psi_dn + conj(V_ud) * psi_up + V_dd * psi_dn + vnl_dn
//   res_{up,dn} = eigvals[b] * psi_{up,dn} - (H psi)_{up,dn}
//
// Optionally writes canonical residuals to `r_wave` and/or downcasts to
// reduced precision `r_32` (`std::complex<float>`) in a single memory pass.
// ============================================================================
template <typename WaveT, int HaloRadius>
HIP_GLOBAL void fine_residual_and_downcast_noncoll_kernel(
    const WaveT *HIP_RESTRICT psi, const WaveT *HIP_RESTRICT vnl,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT vloc,
    const typename PrecisionTraits<WaveT>::RealT *HIP_RESTRICT eigvals,
    typename PrecisionTraits<WaveT>::LowT *HIP_RESTRICT r_32,
    WaveT *HIP_RESTRICT r_wave, int Nx, int Ny, int Nz, int Gx, int Gy, int Gz,
    GPU_BIG_ARG(CustomStencil<typename PrecisionTraits<WaveT>::WeightT, 168>) stencil_arg) {
    using RealT = typename PrecisionTraits<WaveT>::RealT;
    using WeightT = typename PrecisionTraits<WaveT>::WeightT;
    const auto &stencil = GPU_BIG_ARG_REF(stencil_arg);

    int iz = static_cast<int>(blockIdx.x) * static_cast<int>(blockDim.x) +
             static_cast<int>(threadIdx.x);
    int iy = static_cast<int>(blockIdx.y) * static_cast<int>(blockDim.y) +
             static_cast<int>(threadIdx.y);
    int ix = static_cast<int>(blockIdx.z) % Nx;
    int b = static_cast<int>(blockIdx.z) / Nx;

    if (iz >= Nz || iy >= Ny)
        return;

    int gx = ix + HaloRadius;
    int gy = iy + HaloRadius;
    int gz = iz + HaloRadius;

    size_t plane_stride = static_cast<size_t>(Gy) * static_cast<size_t>(Gz);
    size_t state_stride = static_cast<size_t>(Gx) * plane_stride;

    size_t grid_idx = (static_cast<size_t>(gx) * static_cast<size_t>(Gy) +
                       static_cast<size_t>(gy)) *
                          static_cast<size_t>(Gz) +
                      static_cast<size_t>(gz);

    const WaveT *psi_up_state = psi + static_cast<size_t>(2 * b + 0) * state_stride;
    const WaveT *psi_dn_state = psi + static_cast<size_t>(2 * b + 1) * state_stride;

    size_t idx_up = static_cast<size_t>(2 * b + 0) * state_stride + grid_idx;
    size_t idx_dn = static_cast<size_t>(2 * b + 1) * state_stride + grid_idx;

    // 1. Kinetic stencil T_k on spin-up and spin-down components
    WaveT tpsi_up = eval_stateless_stencil_3d<WaveT, WeightT, 168>(
        psi_up_state, gx, gy, gz, Gy, Gz, stencil);
    WaveT tpsi_dn = eval_stateless_stencil_3d<WaveT, WeightT, 168>(
        psi_dn_state, gx, gy, gz, Gy, Gz, stencil);

    // 2. Load 2x2 Hermitian local potential [V_uu, Re(V_ud), Im(V_ud), V_dd]
    RealT v_uu = vloc[0 * state_stride + grid_idx];
    RealT v_ud_re = vloc[1 * state_stride + grid_idx];
    RealT v_ud_im = vloc[2 * state_stride + grid_idx];
    RealT v_dd = vloc[3 * state_stride + grid_idx];

    WaveT v_ud(v_ud_re, v_ud_im);
    WaveT v_du(v_ud_re, -v_ud_im);

    WaveT p_up = psi[idx_up];
    WaveT p_dn = psi[idx_dn];
    RealT eig_val = eigvals[b];

    // 3. Full Hamiltonian action H * psi (kinetic + 2x2 local + nonlocal SOC)
    WaveT hpsi_up = tpsi_up + p_up * v_uu + stencil_mul_add_complex(v_ud, p_dn) + vnl[idx_up];
    WaveT hpsi_dn = tpsi_dn + stencil_mul_add_complex(v_du, p_up) + p_dn * v_dd + vnl[idx_dn];

    WaveT res_up = p_up * eig_val - hpsi_up;
    WaveT res_dn = p_dn * eig_val - hpsi_dn;

    if (r_wave != nullptr) {
        r_wave[idx_up] = res_up;
        r_wave[idx_dn] = res_dn;
    }
    if (r_32 != nullptr) {
        r_32[idx_up] = PrecisionTraits<WaveT>::to_low(res_up);
        r_32[idx_dn] = PrecisionTraits<WaveT>::to_low(res_dn);
    }
}

// Host launcher for `fine_residual_and_downcast_noncoll_kernel`: infers the
// active ghost halo radius `(Gx - Nx) / 2` (4, 5, or 6) and dispatches the
// matching compiled `CustomStencil` instantiation across `my_band_states`
// 2-component spinors.
template <typename WaveT>
inline void launch_fine_residual_and_downcast_noncoll(
    const WaveT *d_psi, const WaveT *d_vnl,
    const typename PrecisionTraits<WaveT>::RealT *d_vloc_wave,
    const typename PrecisionTraits<WaveT>::RealT *d_eig_wave,
    typename PrecisionTraits<WaveT>::LowT *d_r_32, int my_band_states, int Nx,
    int Ny, int Nz, int Gx, int Gy, int Gz,
    const std::vector<StencilTap<std::complex<double>>> &fine_taps,
    gpuStream_t stream = nullptr, WaveT *d_r_wave = nullptr) {
    if (my_band_states <= 0)
        return;
    if constexpr (std::is_same_v<WaveT, std::complex<float>> ||
                  std::is_same_v<WaveT, std::complex<double>>) {
        using WeightT = typename PrecisionTraits<WaveT>::WeightT;
        const int halo_r = (Gx - Nx) / 2;
        dim3 threads(64, 4, 1);
        dim3 blocks(static_cast<unsigned int>((Nz + 63) / 64),
                    static_cast<unsigned int>((Ny + 3) / 4),
                    static_cast<unsigned int>(my_band_states * Nx));
        auto launch_hr = [&](auto h_tag) {
            constexpr int H = decltype(h_tag)::value;
            auto stencil = make_custom_stencil<WeightT, H, 168>(fine_taps);
            GPU_LAUNCH((fine_residual_and_downcast_noncoll_kernel<WaveT, H>), blocks, threads, 0, stream, d_psi, d_vnl, d_vloc_wave,
                                                 d_eig_wave, d_r_32, d_r_wave,
                                                 Nx, Ny, Nz, Gx, Gy, Gz,
                                                 GPU_BIG_ARG_PASS(stencil, stream));
            GPU_CHECK_LAUNCH("fine_residual_and_downcast_noncoll_kernel");
        };
        if (halo_r == 4)      launch_hr(std::integral_constant<int, 4>{});
        else if (halo_r == 5) launch_hr(std::integral_constant<int, 5>{});
        else                  launch_hr(std::integral_constant<int, 6>{});
    } else {
        (void)d_psi; (void)d_vnl; (void)d_vloc_wave; (void)d_eig_wave;
        (void)d_r_32; (void)Nx; (void)Ny; (void)Nz; (void)Gx; (void)Gy;
        (void)Gz; (void)fine_taps; (void)stream; (void)d_r_wave;
    }
}

