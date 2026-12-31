#pragma once
#include <mpi.h>
#include <cmath>
#include <complex>
#include <type_traits>
#include <vector>
#include <algorithm>
#include "blacs.h"


namespace scalapack_utils {

// Type traits to extract underlying real scalar type
template <typename T>
struct real_type { using type = T; };

template <typename T>
struct real_type<std::complex<T>> { using type = T; };

template <typename T>
using real_type_t = typename real_type<T>::type;

// Helper struct for MPI_MAXLOC with deterministic global-row tie-breaking
struct PivotLoc {
    double val;
    int global_row;
};

// Custom MPI reduction: picks larger magnitude; ties broken by smaller global_row
inline void maxloc_tiebreak_op(void* invec, void* inoutvec, int* len, MPI_Datatype*) {
    auto* in    = static_cast<PivotLoc*>(invec);
    auto* inout = static_cast<PivotLoc*>(inoutvec);
    for (int i = 0; i < *len; ++i) {
        if (in[i].val > inout[i].val ||
           (in[i].val == inout[i].val && in[i].global_row < inout[i].global_row)) {
            inout[i] = in[i];
        }
    }
}

// Compute global index from 0-based local index in a 2D block-cyclic grid
inline int local_to_global(int loc_idx, int nb, int myproc, int srcproc, int nprocs) {
    int block_idx = loc_idx / nb;
    int offset    = loc_idx % nb;
    int proc_dist = (myproc - srcproc + nprocs) % nprocs;
    return (block_idx * nprocs + proc_dist) * nb + offset;
}

/**
 * Canonicalizes the signs (real) or phases (complex) of eigenvectors stored in a
 * ScaLAPACK 2D block-cyclic distributed matrix V (column-major).
 *
 * @tparam T       float, double, std::complex<float>, or std::complex<double>
 * @param n        Global number of rows of V
 * @param k        Global number of columns (eigenvectors) of V
 * @param V        Local buffer of V (column-major, leading dimension lld)
 * @param descV    9-element ScaLAPACK array descriptor for V
 * @param grid_comm MPI communicator spanning the entire BLACS context
 */
template <typename T>
void canonicalize_eigenvectors(int n, int k, T* V, int descV[9], MPI_Comm grid_comm) {
    using Real = real_type_t<T>;

    int ictxt = descV[1];
    int mb    = descV[4];
    int nb    = descV[5];
    int rsrc  = descV[6];
    int csrc  = descV[7];
    int lld   = descV[8];

    int nprow, npcol, myrow, mycol;
    Cblacs_gridinfo(ictxt, &nprow, &npcol, &myrow, &mycol);

    // Local dimensions owned by this rank
    int loc_rows = numroc(&n, &mb, &myrow, &rsrc, &nprow);
    int loc_cols = numroc(&k, &nb, &mycol, &csrc, &npcol);

    // Split grid_comm into column communicators (ranks sharing the same mycol)
    MPI_Comm col_comm;
    MPI_Comm_split(grid_comm, mycol, myrow, &col_comm);

    if (loc_cols > 0) {
        std::vector<PivotLoc> local_pivots(loc_cols, {-1.0, n});
        std::vector<T>        local_vals(loc_cols, T{0});

        // 1. Find local max-magnitude element in each owned column
        for (int j = 0; j < loc_cols; ++j) {
            T* col_ptr = V + static_cast<size_t>(j) * lld;
            for (int i = 0; i < loc_rows; ++i) {
                double mag = static_cast<double>(std::abs(col_ptr[i]));
                int g_row  = local_to_global(i, mb, myrow, rsrc, nprow);

                if (mag > local_pivots[j].val ||
                   (mag == local_pivots[j].val && g_row < local_pivots[j].global_row)) {
                    local_pivots[j] = {mag, g_row};
                    local_vals[j]   = col_ptr[i];
                }
            }
        }

        // 2. Global reduction down each process column to find the true pivot
        MPI_Datatype mpi_pivot_type;
        int blocklengths[2] = {1, 1};
        MPI_Aint offsets[2] = {offsetof(PivotLoc, val), offsetof(PivotLoc, global_row)};
        MPI_Datatype types[2] = {MPI_DOUBLE, MPI_INT};
        MPI_Type_create_struct(2, blocklengths, offsets, types, &mpi_pivot_type);
        MPI_Type_commit(&mpi_pivot_type);

        MPI_Op mpi_max_op;
        MPI_Op_create(maxloc_tiebreak_op, 1, &mpi_max_op);

        std::vector<PivotLoc> global_pivots(loc_cols);
        MPI_Allreduce(local_pivots.data(), global_pivots.data(), loc_cols,
                      mpi_pivot_type, mpi_max_op, col_comm);

        MPI_Op_free(&mpi_max_op);
        MPI_Type_free(&mpi_pivot_type);

        // 3. Broadcast the actual scalar value of the winning pivot to all ranks in col_comm
        // (Zero out non-winners and sum across col_comm)
        std::vector<T> pivot_scalars(loc_cols, T{0});
        for (int j = 0; j < loc_cols; ++j) {
            if (local_pivots[j].global_row == global_pivots[j].global_row &&
                global_pivots[j].val > 0.0) {
                pivot_scalars[j] = local_vals[j];
            }
        }

        if constexpr (std::is_same_v<T, float>) {
            MPI_Allreduce(MPI_IN_PLACE, pivot_scalars.data(), loc_cols, MPI_FLOAT, MPI_SUM, col_comm);
        } else if constexpr (std::is_same_v<T, double>) {
            MPI_Allreduce(MPI_IN_PLACE, pivot_scalars.data(), loc_cols, MPI_DOUBLE, MPI_SUM, col_comm);
        } else if constexpr (std::is_same_v<T, std::complex<float>>) {
            MPI_Allreduce(MPI_IN_PLACE, pivot_scalars.data(), loc_cols, MPI_C_FLOAT_COMPLEX, MPI_SUM, col_comm);
        } else if constexpr (std::is_same_v<T, std::complex<double>>) {
            MPI_Allreduce(MPI_IN_PLACE, pivot_scalars.data(), loc_cols, MPI_C_DOUBLE_COMPLEX, MPI_SUM, col_comm);
        }

        // 4. Apply phase/sign correction to each local column
        for (int j = 0; j < loc_cols; ++j) {
            T piv = pivot_scalars[j];
            Real mag = std::abs(piv);
            if (mag == Real{0}) continue;

            T phase_factor{1};
            if constexpr (std::is_same_v<T, float> || std::is_same_v<T, double>) {
                if (piv < Real{0}) phase_factor = T{-1};
            } else {
                // Rotate complex phase so pivot becomes purely real and positive: conj(piv) / |piv|
                phase_factor = std::conj(piv) / mag;
            }

            if (phase_factor != T{1}) {
                T* col_ptr = V + static_cast<size_t>(j) * lld;
                for (int i = 0; i < loc_rows; ++i) {
                    col_ptr[i] *= phase_factor;
                }
            }
        }
    }

    MPI_Comm_free(&col_comm);
}

} // namespace scalapack_utils

