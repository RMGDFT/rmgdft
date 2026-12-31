#pragma once
/*
 *
 * Copyright 2019 The RMG Project Developers. See the COPYRIGHT file 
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


#ifndef RMG_Exxbase_H
#define RMG_Exxbase_H 1


#include <string>
#include <vector>
#include <functional>
#include <set>
#include <complex>
#include <mutex>
#include "rmg_grid.h"
#include "Lattice.h"
#include "fftw3.h"
#include "Pw.h"
#include "Functional.h"
#include "Symmetry.h"
#include "HdfHelpers.h"

// Screening types
#define NO_SCREENING 0
#define GAU_SCREENING 1
#define ERF_SCREENING 2
#define ERFC_SCREENING 3
#define YUKAWA_SCREENING 4



template <typename T> class Exxbase {

private:

    bool gamma_extrapolation;

    rmg::grid &G;
    rmg::grid &G_h;

    // Lattice object
    Lattice &L;

    // Don't need to keep recomputing these
    double tpiba;
    double tpiba2;
    double alpha;

    // File path for wavefunction file. Spin and kpoint identifiers should be added by parent.
    const std::string &wavefile;
    // Number of occupied orbitals
    int nstates;
    int nstates_occ;
    int Nchol;
    // Occupations for the orbitals
    double *init_occ;

    // Base of domain distributed wavefunction array
    T *psi;

    // Exx mode
    int mode;

    // Grid points on this processing node
    int pbasis;
    int pbasis_h;

    // Data for other nodes needed to remap
    std::vector<int> dimsx;
    std::vector<int> dimsy;
    std::vector<int> dimsz;
    std::vector<int> xoffsets;
    std::vector<int> yoffsets;
    std::vector<int> zoffsets;
    std::vector<int> recvcounts;
    std::vector<int> irecvoffsets;
    std::vector<size_t> recvoffsets;


    std::vector<double> occ;

    // Occupations indexed by [global kpoint * nstates + state]. Refreshed by SetOccupations
    // so that smeared occupations at every k-q enter the exchange operator.
    std::vector<double> occ_k;

    // Exchange q-points. When qpoint_mesh is coarser than kpoint_mesh only the k-k' differences
    // on the q-mesh are summed (QE nqx); otherwise every k-point is used as before.
    int num_q = 1;
    bool subsample_q = false;

    // Mmapped serial wavefunction array
    T *psi_s;

    // File descriptor for serial wavefile
    int serial_fd;
    int exxint_fd;
    std::vector<T> ExxInt;
    std::vector<T> ExxCholVec;

    // Each MPI process keeps a portion of the orbitals resident in memory and
    // these two class members control that.
    int pair_start;
    int pair_count;

    // Local MPI communicator
    MPI_Comm lcomm;

    // rmg::grid instance for local grids
    rmg::grid *LG;

    // <psi_i, psi_j> pairs that this MPI task is responsible for
    std::vector< std::pair <int,int> > pairs;

    std::mutex pair_mutex;
    double erfc_scrlen=0.0;
    double gau_scrlen=0.0;
    int scr_type = ERFC_SCREENING;
    double yukawa = 0.0;
    double exxdiv = 0.0;


    void filter_wfgrid(T *psi, double factor);
    void fftpair_gamma(double *psi_i, double *psi_j, double *p, double *workbuf, double *coul_fac, double *vg);
    void fftpair_gamma(double *psi_i, double *psi_j, double *p, float *workbuf, double *coul_fac, double *vg);
    void fftpair(T *psi_i, T*psi_j, std::complex<double> *p, double *);
    void fftpair(T *psi_i, T*psi_j, std::complex<double> *p, std::complex<float> *workbuf, double *);
    void setup_gfac(double *kq);
    void setup_exxdiv();

    std::vector< std::pair <int,int> > wf_pairs;
    int block_size =1064;
    double *kl_pair;
    double *ij_pair;
    double *Exxints;
    double *Summedints;
    std::complex<double> *wf_fft;

    double eps_qdiv = 1.0e-8;

    int VxxIntChol(std::vector<T> &Exxint, std::vector<T> &ExxCholVec, int cmax, int nstates_occ);
    void waves_pair_and_fft(int k1, int k2, std::complex<double> *Xaolj_one, std::complex<double> *Xaoik_one);
    int Vexx_int_oneQ(int iq, int_2d_array QKtoK2, std::complex<double> *Cholvec,
        std::complex<double> *phase_Gr, std::complex<double> *Xaoik, std::complex<double> *Xaolj,
        double *residual, int ij_tot, int Ncho_max, int pbasis, MPI_Comm comm);
    void write_basics(hid_t h_grp, int_2d_array QKtoK2, std::vector<int> kminus);
    void write_waves_afqmc(hid_t h_grp);
    void WriteForAFQMC_gamma2complex(std::string &hdf_file, int ns_occ, int Nchol, int Nup, int Ndown,
        std::vector<double> eigs, std::vector<double> &CholVec, std::vector<double> &Hcore, std::vector<double> &Hcore_kin);

    void PadR2C(double *psi_i, double *psi_j, float *padded);
    void PadR2C(double *psi_i, double *psi_j, double *padded);
    void UnpadR2C(double *in, double *out);
    void UnpadR2C(float *in, double *out);
    void UnpadR2C(float *in, float *out);
    void UnpadR2C_Accumulate(double *in, double *psi_j, double *vg, double scale);
    void UnpadR2C_Accumulate(float *in, double *psi_j, double *vg, double scale);

    // In memory redistribution between the domain decomposed orbital layout (all states,
    // pbasis local points each) and whole orbitals on the global grid for a block distribution
    // of states (rank r gets states [start[r], start[r]+count[r])). Both are collective on G.comm.
    // Both work in sub steps of a bounded number of orbitals. With a sink (source) the whole
    // orbital side is not touched: the sink gets the pieces received in each sub step instead of
    // having them reordered into full, and the source fills the pieces to send for each sub step
    // (arguments: pieces, orbitals in the sub step, first orbital of the sub step).
    void StatesToFull(T *local, const std::vector<int> &start, const std::vector<int> &count, T *full,
                      const std::function<void(T *, int, int)> &sink = nullptr);
    void FullToStates(T *full, const std::vector<int> &start, const std::vector<int> &count, T *local,
                      const std::function<void(T *, int, int)> &source = nullptr);
    // Gamma point exchange potential with the GPU ring (no wavefunction file). Returns false,
    // on every rank, when it does not apply so that Vexx uses the file based path.
    bool VexxGammaRing(T *vexx, bool use_float_fft);

#if SYCL_ENABLED
    // Device FFTs for the k-point pair products of the local-FFT exchange: one in-order queue per
    // OpenMP thread on the context of ct.sycl_Q, full-grid complex oneMKL transforms. Empty when the
    // setup failed or does not apply; fftpair then keeps the host FFTW path.
    std::vector<sycl::queue> exx_q;
    std::vector<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::SINGLE,
                                             oneapi::mkl::dft::domain::COMPLEX> *> exx_plan_f;
    std::vector<oneapi::mkl::dft::descriptor<oneapi::mkl::dft::precision::DOUBLE,
                                             oneapi::mkl::dft::domain::COMPLEX> *> exx_plan_d;
    std::vector<std::complex<double> *> exx_dbuf;
    void setup_sycl_fft(void);
    void free_sycl_fft(void);
    bool sycl_fftpair(T *psi_i, T *psi_j, std::complex<float> *workbuf, double *coul_fac, int tid);
    bool sycl_fftpair(T *psi_i, T *psi_j, std::complex<double> *p, double *coul_fac, int tid);
    // Whole rows of the k-point exchange potential on the device: the states j this rank handles for one
    // q are uploaded once (exx_dpsi), then for each psi_i every pair product, both FFTs, the Coulomb kernel
    // and the accumulation stay on the device, and only the row comes back.
    std::complex<double> *exx_dpsi = nullptr;
    size_t exx_dpsi_cap = 0;
    std::complex<double> *exx_dpi = nullptr;
    std::complex<double> *exx_dv = nullptr;
    bool sycl_vexx_upload(std::complex<double> *psi_q, std::vector<int> &myj);
    bool sycl_vexx_row(std::complex<double> *psi_i, std::vector<int> &myj, std::vector<double> &cj,
                       bool use_float_fft, std::complex<double> *vrow, MPI_Request *req);
#endif


public:
    // rmg::grid class (distributed) and half grid

    Exxbase (
            rmg::grid &G, 
            rmg::grid &G_h, 
            Lattice &L, 
            const std::string &wavefile,
            int nstates,
            double *init_occ,
            T *psi_in, int mode_in);

    ~Exxbase(void);


    std::vector<T> Hcore, Hcore_kin;
    void Vexx(T *vexx, bool use_float_fft);
    double Exxenergy(T *vexx);
    // Adaptively compressed exchange. AceBuild turns the exchange vectors W = V_x Psi in vexx into the
    // projectors xi with V_x = -xi xi^H, exact on the current orbitals (ct.exx_ace_active = true).
    // AceExpand turns them back into slot vectors for the current orbitals, vexx_i = -xi xi^H psi_i
    // (ct.exx_ace_active = false); Vexx and Exxenergy call it first, so they always see slot vectors.
    void AceBuild(T *vexx);
    void AceExpand(T *vexx);
    void SetHcore(T *Hij, T *Hij_kin, int lda);
    void SetOccupations(double *occ_all);
    void UseBareCoulomb(void);
    void Vexx_integrals(std::string &ifile);
    void Vexx_integrals_block(FILE *fp, int ij_start, int ij_end, int kl_start, int kl_end);
    void WriteWfsToSingleFile(void);
    void ReadWfsFromSingleFile(void);
    void kpoints_setup();
    // row/nrows: inbuf is row "row" of nrows remapped together; rank r's block then holds all nrows rows
    // (one after the other, each with its ncomp components), for one MPI_Reduce_scatter over the rows.
    void Remap(T *inbuf, T *rbuf, int ncomp = 1, int row = 0, int nrows = 1);

    // Plane wave object for local grids
    Pw *pwave;

    // Plane wave object for half density grids
    Pw *pwave_h;

    double *gfac;
    double *gfac_packed;
    double *gfac_dev;
    // True while k-point rows run asynchronously on the GPU (ExxGpuKpoint keeps its own copy of the
    // kernel): setup_gfac then skips the device-wide synchronisation that would wait for them.
    bool gfac_async_rows = false;
    double *gfac_dev_packed;

    std::vector<double> vexx_RMS;
    double Coulomb_energy, Ex_energy;
};

#endif


