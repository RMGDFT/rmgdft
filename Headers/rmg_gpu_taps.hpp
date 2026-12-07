// ============================================================================
// build_rmg_taps_from_fd
// ============================================================================
// Converts RMGDFT's axis-based finite-difference coefficients from
// FiniteDiff::fd_combined_coeffs into a flat list of 3D stencil taps representing
// the Bloch kinetic energy operator in atomic units (Hartree):
//
//     T_k = -1/2 * (nabla + i * k)^2
//         = -1/2 * nabla^2 - i * (k . nabla) + 1/2 * |k|^2
//
// Parameters:
//   fd             - Initialized RMGDFT FiniteDiff instance carrying the
//                    Bravais-lattice axis mask and LaplacianCoeff tables.
//   order          - Even finite-difference order (e.g. 2 for coarse multigrid
//                    levels, or 4/6/8/10/12 for the fine Kohn-Sham grid).
//   hxgrid, hygrid, hzgrid
//                  - Grid spacings along crystal axes (retained for signature
//                    compatibility; metric scaling is driven by `key`).
//   kvec           - 3-component Cartesian Bloch k-vector in 1/bohr (or nullptr
//                    for Gamma-only calculations where k = (0, 0, 0)).
//   key            - Grid-spacing key passed to FiniteDiff::fd_combined_coeffs
//                    to select and scale the precomputed LaplacianCoeff table.
//
// Returns:
//   Vector of GpuStencilTap entries {dx, dy, dz, weight} with the central tap
//   (0, 0, 0) stored at index 0, followed by symmetric +/-m neighbor pairs
//   across all active lattice axes.
// ============================================================================
inline std::vector<GpuStencilTap>
build_rmg_taps_from_fd(FiniteDiff &fd, int order, double hxgrid, double hygrid,
                       double hzgrid, const double *kvec, double key) {
    // Half-width of the 1D stencil along each active axis (number of neighbor
    // shells m = 1 .. order / 2 on either side of the center point).
    int radius = order / 2;
    int num_axes = fd.get_num_axes();

    // Allocate work buffers for the minus-direction (cm) and plus-direction (cp)
    // combined Laplacian + k-gradient weights, with +4 guard elements in case
    // fd_combined_coeffs writes up to `order` entries.
    std::vector<std::complex<double>> cm(static_cast<size_t>(order + 4),
                                         std::complex<double>(0.0, 0.0));
    std::vector<std::complex<double>> cp(static_cast<size_t>(order + 4),
                                         std::complex<double>(0.0, 0.0));

    // Pre-allocate space for the central tap plus 2 * radius off-center taps
    // per active axis.
    std::vector<GpuStencilTap> taps;
    taps.reserve(static_cast<size_t>(1 + 2 * num_axes * radius));

    // Copy the Cartesian k-vector into a local stack array, defaulting to
    // Gamma (0, 0, 0) when kvec is null.
    double k_safe[3] = {0.0, 0.0, 0.0};
    if (kvec != nullptr) {
        k_safe[0] = *(kvec + 0);
        k_safe[1] = *(kvec + 1);
        k_safe[2] = *(kvec + 2);
    }

    // Accumulates the sum of all off-center tap weights across active axes so
    // the central Laplacian weight c0 can enforce zero-sum conservation
    // (c0 + sum_{neighbors} c_n = 0 for a constant function at k = 0).
    std::complex<double> neighbor_sum{0.0, 0.0};

    // RMGDFT supports up to 13 crystal/diagonal finite-difference directions:
    //   0..2  : primary crystal axes {1,0,0}, {0,1,0}, {0,0,1}
    //   3..8  : face diagonals (used by hexagonal, FCC, monoclinic, etc.)
    //   9..12 : body diagonals (used by BCC, rhombohedral, triclinic, etc.)
    for (int axis = 0; axis < 13; ++axis) {
        if(fd.include_axis(axis))
        {
            std::fill(cm.begin(), cm.end(), std::complex<double>(0.0, 0.0));
            std::fill(cp.begin(), cp.end(), std::complex<double>(0.0, 0.0));

            // Query RMGDFT for the combined second-derivative and first-derivative
            // Bloch weights along `axis`:
            //   cm[idx] = c^(2)_m + 2i * (k . g_m)   (for -m * step)
            //   cp[idx] = c^(2)_m - 2i * (k . g_m)   (for +m * step)
            fd.fd_combined_coeffs<std::complex<double>>(order, key, axis, cm.data(),
                                                        cp.data(), k_safe);

            // Unit integer grid step {sx, sy, sz} oriented along the +m (cp)
            // direction for this axis.
            auto [sx, sy, sz] = fd.get_axis_step(axis); // each in {-1, 0, 1}

            for (int idx = 0; idx < radius; ++idx) {
                int m = idx + 1;
                std::complex<double> wm = cm.at(static_cast<size_t>(idx));
                std::complex<double> wp = cp.at(static_cast<size_t>(idx));

                // Note: the imaginary k-gradient parts of wm and wp cancel in
                // (wm + wp), leaving purely the real Laplacian contribution.
                neighbor_sum += wm + wp;

                // Emit the symmetric pair of 3D taps at -m * step and +m * step.
                taps.push_back(GpuStencilTap{-m * sx, -m * sy, -m * sz, wm});
                taps.push_back(GpuStencilTap{ m * sx,  m * sy,  m * sz, wp});
            }
        }
    }

    // RMGDFT's FiniteDiff returns weights for +nabla^2 (where neighbor_sum > 0),
    // whereas the Kohn-Sham kinetic energy operator is -1/2 * nabla^2.
    // Multiply all off-center taps by -0.5 (or +0.5 if a table uses -nabla^2).
    double kin_scale = (neighbor_sum.real() < 0.0) ? 0.5 : -0.5;
    for (auto &tap : taps) {
        tap.weight *= kin_scale;
    }

    // Compute the central tap weight at (0, 0, 0):
    //   1. -kin_scale * neighbor_sum sets the central -1/2 * nabla^2 coefficient
    //      so that the total Laplacian sum vanishes on a constant field.
    //   2. +0.5 * |k|^2 adds the scalar Bloch kinetic energy shift from
    //      -1/2 * (nabla + i*k)^2 = -1/2 * nabla^2 - i*(k . nabla) + 1/2 * |k|^2.
    double k2 =
        k_safe[0] * k_safe[0] + k_safe[1] * k_safe[1] + k_safe[2] * k_safe[2];
    std::complex<double> w0 =
        (-kin_scale * neighbor_sum) + std::complex<double>(0.5 * k2, 0.0);
    taps.insert(taps.begin(), GpuStencilTap{0, 0, 0, w0});

    return taps;
}

