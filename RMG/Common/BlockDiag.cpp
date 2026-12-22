/*
 *
 * Copyright 2014 The RMG Project Developers. See the COPYRIGHT file 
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

#include <complex>
#include <omp.h>
#include <cmath>
#include <float.h>
#include <vector>
#include <utility>
#include "FiniteDiff.h"
#include "const.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "rmgthreads.h"
#include "RmgTimer.h"
#include "RmgThread.h"
#include "rmg_reduce.h"
#include "Kpoint.h"
#include "rmg_gemm.h"
#include "rmg_mgrid.h"
#include "RmgException.h"
#include "Subdiag.h"
#include "Solvers.h"
#include "GpuAlloc.h"

#include "TradeImages.h"
#include "RmgMatrix.h"
#include "rmg_hvector.h"

#include "transition.h"
#include "blas.h"
#include "rmg_ortho.h"
#include "Functional.h"



template void Kpoint<double>::BlockDiag(double *vtot, double *vxc_psi);
template void Kpoint<std::complex<double>>::BlockDiag(double *vtot, double *vxc_psi);


template void Kpoint<double>::BlockDiagInternal(double *vtot, double *vxc_psi, int first, int N, double *hr, double *sr, double *vr);
template void Kpoint<std::complex<double>>::BlockDiagInternal(double *vtot, double *vxc_psi, int first, int N, std::complex<double> *hr, std::complex<double> *sr, std::complex<double> *vr);

template <class KpointType> void Kpoint<KpointType>::BlockDiag(double *vtot, double *vxc_psi)
{
    RmgTimer RT0("6-BlockDiag");

    // Distance between blocks of eigenvalues in eV
    double gap_thr = 20.0;

    // Required size of block before we treat it as distinct object
    int count_thr = std::floor(0.05*(double)this->nstates);
    count_thr = std::max(count_thr, 20);

    // Identify the start and size of each block from oldeig, the eigenvalues of the last diagonalization
    // (set by Subdiag, Subdiag_Scalapack and BlockDiagInternal; zero before the first one). Those are
    // sorted and stable; the eigenvalues of the multigrid sweep (eig[0] at this point) are not, and
    // after a large perturbation such as switching on exact exchange they move states across a gap.
    // Every rank of the k-point group must use the same blocks: each block goes through
    // ApplyHamiltonianBlock, whose halo exchanges pair up ranks, and ranks that disagree wait for each
    // other forever. So the blocks are found on rank 0 of the grid communicator and broadcast.
    std::vector<std::pair<int, int>> gaps;
    double last_eig = 1.0e20;
    int count = 0, Nmax = 0, start = 0;
    for(int st=0;st < this->nstates;st++)
    {
        double eig = Ha_eV * this->Kstates[st].oldeig[0];
        if(((eig - last_eig) > gap_thr) && (count > count_thr))
        {
            gaps.push_back(std::make_pair(start, count));
            start = st;
            count = 0;
        }
        last_eig = eig;
        count++;
    }
    if((this->nstates - start) > count_thr)
    {
        gaps.push_back(std::make_pair(start, this->nstates - start));
    }
    else
    {
        if(gaps.size() == 0)
        {
            gaps.push_back(std::make_pair(0, this->nstates));
        }
        else
        {
            gaps.back().second += this->nstates - start;
        }
    }
    {
        int ngaps = (int)gaps.size();
        MPI_Bcast(&ngaps, 1, MPI_INT, 0, pct.grid_comm);
        std::vector<int> gbuf(2 * ngaps);
        if(pct.gridpe == 0)
            for(int i = 0;i < ngaps;i++) { gbuf[2*i] = gaps[i].first; gbuf[2*i+1] = gaps[i].second; }
        MPI_Bcast(gbuf.data(), 2 * ngaps, MPI_INT, 0, pct.grid_comm);
        gaps.resize(ngaps);
        for(int i = 0;i < ngaps;i++) gaps[i] = std::make_pair(gbuf[2*i], gbuf[2*i+1]);
    }
    // States never move between blocks, so the split is used only when it is the same as last time.
    // The first call, or a call where the split has changed, diagonalises all states as one block,
    // which lets them re-sort; the next call then uses the new split.
    if(gaps != this->blockdiag_last)
    {
        this->blockdiag_last = gaps;
        gaps.assign(1, std::make_pair(0, this->nstates));
    }
    // With exact exchange active, diagonalise all states as one block. In the inner SCF the exchange is
    // a stored vector vexx_i per orbital, and the subspace Hamiltonian couples every pair of orbitals
    // through <psi_i|vexx_j>; splitting drops the coupling between blocks every step and the AlN inner
    // SCF drifted away in the second EXX step (semicore/valence split). One block is what BlockDiag
    // effectively did before the blocks were computed from real eigenvalues.
    // The same holds with ACE: on NiO64 (ACE + multigrid) the blocks gave repeated kicks of identical size
    // in the inner SCF (RMS[dV] from ~1e-7 back to 6.7e-6, sqrt(2) and sqrt(3) times that), 10-60 step
    // inner loops and a total energy off by 1e-5 Ha; one block removed them.
    if(ct.xc_is_hybrid && Functional::is_exx_active())
        gaps.assign(1, std::make_pair(0, this->nstates));
    for(auto &gap: gaps) Nmax = std::max(Nmax, gap.second);

    // Loop over blocks.
    rmg::hvector<KpointType> hr(Nmax*Nmax);
    rmg::hvector<KpointType> sr(Nmax*Nmax);
    rmg::hvector<KpointType> vr(Nmax*Nmax);
    for(auto &gap: gaps)
    {
        if(pct.gridpe==0 && ct.verbose)printf("\nGap start and size  %d  %d\n",gap.first, gap.second);
        this->BlockDiagInternal(vtot, vxc_psi, gap.first, gap.second, hr.data(), sr.data(), vr.data());
    }

    if(ct.subdiag_driver == SUBDIAG_SCALAPACK || ct.subdiag_driver == SUBDIAG_ELPA) return;

}

template <class KpointType> void Kpoint<KpointType>::BlockDiagInternal(double *vtot, double *vxc_psi, int first, int N, KpointType *hr, KpointType *sr, KpointType *vr)
{

    RmgTimer *RT1;

    KpointType alpha(1.0);
    KpointType beta(0.0);

    // Use the upper part of the wavefunction array as workspace
    KpointType *h_psi = this->orbital_storage + (size_t)this->nstates * (size_t)pbasis_noncoll;

    int max_states = this->nstates;

    char *trans_t = "t";
    char *trans_n = "n";
    char *trans_c = "c";
    char *trans_a;
    if(typeid(KpointType) == typeid(std::complex<double>)) {
         trans_a = trans_c;
    }
    else {
        trans_a = trans_t;
    }
    double vel = this->L->get_omega() / 
                 ((double)((size_t)this->G->get_NX_GRID(1) * (size_t)this->G->get_NY_GRID(1) * (size_t)this->G->get_NZ_GRID(1)));
    KpointType alphavel(vel);

    // For MPI routines
    int factor = 2;
    if(ct.is_gamma) factor = 1;

    double *eigs = new double[max_states];

    KpointType *s_psi = &this->ns[first*pbasis_noncoll];
    if(ct.norm_conserving_pp && ct.is_gamma)
        s_psi = &this->orbital_storage[first*pbasis_noncoll];;

    // short version
    KpointType *psi = &this->orbital_storage[first*pbasis_noncoll];

    RT1 = new RmgTimer("6-BlockDiag: apply hamiltonian");
    ApplyHamiltonianBlock<KpointType> (this, first, N, h_psi, vtot, vxc_psi);
    delete RT1;

    if(ct.subdiag_driver == SUBDIAG_SCALAPACK || ct.subdiag_driver == SUBDIAG_ELPA)
    {
        Scalapack *SP;
        static std::unordered_map<uint64_t, Scalapack *> SPS;
        uint64_t hash = ((uint64_t)first << 32) + N;
        if(SPS.contains(hash))
        {
            SP = SPS[hash];
        }
        else
        {
            int last = !ct.use_folded_spectrum;
            SP = new Scalapack(ct.subdiag_groups, pct.thisimg, ct.images_per_node, N,
                    ct.scalapack_block_factor, last, pct.grid_comm);
            SPS.insert({hash, SP});
        }
        Subdiag_Scalapack(this, h_psi, first, N, *SP, true);
        return;
    }

    // Update the reduced Hamiltonian and S matrices
    RT1 = new RmgTimer("6-BlockDiag: matrix setup/reduce");
    rmg::gemm(trans_a, trans_n, N, N, pbasis_noncoll, alphavel, psi, pbasis_noncoll, &h_psi[first*pbasis_noncoll], pbasis_noncoll, beta, hr, N);
    PackSqToTr("U", N, hr, N, vr);
    rmg::block_allreduce((double *)vr, (size_t)(N+2)*N*factor/2, pct.grid_comm);
    UnPackSqToTr("U", N, hr, N, vr);

    rmg::gemm(trans_a, trans_n, N, N, pbasis_noncoll, alphavel, psi, pbasis_noncoll, s_psi, pbasis_noncoll, beta, sr, N);
    PackSqToTr("U", N, sr, N, vr);
    rmg::block_allreduce((double *)vr, (size_t)N*(size_t)N * (size_t)factor, pct.grid_comm);
    UnPackSqToTr("U", N, sr, N, vr);
    delete RT1;

    std::complex<double> *hr_C = (std::complex<double> *)hr;
    std::complex<double> *sr_C = (std::complex<double> *)sr;

    for(int i=0;i < N;i++) {
        for(int j=i+1;j < N;j++) {

            if(typeid(KpointType) == typeid(std::complex<double>))
            {
                hr_C[j + i*N] = std::conj(hr_C[i + j*N]);
                sr_C[j + i*N] = std::conj(sr_C[i + j*N]);
            }
            else
            {
                hr[j + i*N] = hr[i + j*N];
                sr[j + i*N] = sr[i + j*N];
            }
        }
    }

    RT1 = new RmgTimer("6-BlockDiag: diagonalization");
    int info = GeneralDiag(hr, sr, eigs, vr, N, N, N, ct.subdiag_driver);
    delete RT1;

    if(info) rmg::error("GeneralDiag failed.");

    // Rotate orbitals and use h_psi for scratch space
    RT1 = new RmgTimer("6-BlockDiag: rotate orbitals");
    rmg::gemm(trans_n, trans_n, pbasis_noncoll, N, N, alpha, psi, pbasis_noncoll, vr, N, beta, h_psi, pbasis_noncoll);
    for(int idx=0;idx < N*pbasis_noncoll;idx++)psi[idx] = h_psi[idx];

    // AppNls applies the stored vexx[i] = Vx|psi_i> to orbital slot i, so the exchange
    // vectors must follow the orbitals through the rotation (Subdiag and Subdiag_Scalapack
    // already do this). Without it the hybrid Hamiltonian pairs each rotated orbital with
    // another orbital's exchange vector and the inner SCF runs away by several Ha.
    if(ct.xc_is_hybrid && Functional::is_exx_active() && !ct.exx_ace_active)
    {
        KpointType *vexx_blk = &this->vexx[(size_t)first*(size_t)pbasis_noncoll];
        rmg::gemm(trans_n, trans_n, pbasis_noncoll, N, N, alpha, vexx_blk, pbasis_noncoll, vr, N, beta, h_psi, pbasis_noncoll);
        for(int idx=0;idx < N*pbasis_noncoll;idx++) vexx_blk[idx] = h_psi[idx];
    }

    delete RT1;

    // Copy eigs from compact array back into state structure
    for(int st = first;st < N+first;st++) this->Kstates[st].eig[0] = eigs[st-first];
    for(int st = first;st < N+first;st++) this->Kstates[st].oldeig[0] = eigs[st-first];


    delete [] eigs;

}

