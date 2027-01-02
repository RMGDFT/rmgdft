/*
 *
 * Copyright 2027 The RMG Project Developers. See the COPYRIGHT file 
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

// Crank-Nicolson propagation of the occupied orbitals on the wavefunction grid. See
// Headers/rmg_tddft_orbital.h for the equations.
//
// With y = [psi(t) + psi(t+dt)]/2 the Crank-Nicolson step is
//
//     (1 + i dt/2 H) y = psi(t),      psi(t+dt) = 2 y - psi(t)
//
// so only one linear system has to be solved for each orbital and H never has to be applied to form
// the right hand side. The system is solved with BiCGStab for a block of orbitals at a time. The
// preconditioner inverts the kinetic energy part exactly with FFTs, and that is the part that makes
// the system stiff, so the iteration count depends only weakly on the grid spacing.

#include <complex>
#include <cfloat>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <vector>

#include "rmg_tddft_orbital.h"
#include "../Headers/prototypes_tddft.h"
#include "FiniteDiff.h"
#include "BaseThread.h"
#include "RmgThread.h"
#include "RmgTimer.h"
#include "rmgthreads.h"
#include "rmg_gemm.h"
#include "rmg_reduce.h"
#include "rmg_error.h"
#include "GpuAlloc.h"
#include "Prolong.h"
#include "RmgParallelFft.h"
#include "Solvers.h"
#include "common_prototypes.h"
#include "common_prototypes1.h"

void init_point_charge_pot(double *vtot_psi, int density);

typedef std::complex<double> cplx;

// Number of work arrays used by the linear solver
static const int NWORK = 7;
// Limits for the linear solver and for the self consistency of one time step
static const int MAX_SOLVER_ITER = 200;
static const int MAX_SCF_ITER = 20;
// Largest change in the local potential (Ha) at which a time step is taken as self consistent. This is the
// threshold rmg::tddft uses for the largest change of a matrix element of H.
static const double SCF_THRESHOLD = 1.0e-8;
// Orbitals with an occupation below this are not propagated
static const double OCC_THRESHOLD = 1.0e-10;


static cplx *beta_weight(Kpoint<cplx> *kptr, int ixyz)
{
    // ixyz = 0: beta, 1,2,3: x*beta, y*beta, z*beta
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    return kptr->nl_weight_gpu + ixyz * kptr->nl_weight_size;
#else
    return kptr->nl_weight + ixyz * kptr->nl_weight_size;
#endif
}


void rmg::tddft_orbital::check_input(void)
{
    if(ct.forceflag != TDDFT)
        rmg::error("tddft_propagator = \"crank-nicolson\" only works with calculation_mode = \"TDDFT\".");
    if(!ct.norm_conserving_pp)
        rmg::error("TDDFT supports norm-conserving pseudopotentials only.");
    if(ct.noncoll)
        rmg::error("tddft_propagator = \"crank-nicolson\" is not programmed for noncollinear spin.");
    if(ct.xc_is_hybrid || ct.xc_is_meta)
        rmg::error("tddft_propagator = \"crank-nicolson\" is not programmed for hybrid or meta-GGA functionals.");
    if(ct.ldaU_mode != LDA_PLUS_U_NONE)
        rmg::error("tddft_propagator = \"crank-nicolson\" is not programmed for DFT+U.");
    if(ct.tddft_laser_pulse)
        rmg::error("tddft_propagator = \"crank-nicolson\" is not programmed for tddft_laser_pulse.");
    if(ct.BerryPhase)
        rmg::error("tddft_propagator = \"crank-nicolson\" is not programmed for BerryPhase.");
    if(ct.tddft_energy)
        rmg::error("tddft_propagator = \"crank-nicolson\" is not programmed for tddft_energy.");
}


rmg::tddft_orbital::tddft_orbital(spinobj<double> &vxc_in,
             fgobj<double> &vh_in,
             fgobj<double> &vnuc_in,
             spinobj<double> &rho_in,
             fgobj<double> &rhocore_in,
             fgobj<double> &rhoc_in,
             Kpoint<cplx> **Kptr_in) : vxc(vxc_in), vh(vh_in), vnuc(vnuc_in),
                                       rho(rho_in), rhocore(rhocore_in), rhoc(rhoc_in), Kptr(Kptr_in)
{
    RmgTimer RT0("2-TDDFT-Initialization");
    check_input();

    FP0_BASIS = Rmg_G->get_P0_BASIS(Rmg_G->default_FG_RATIO);
    pbasis = Kptr[0]->pbasis;
    first = ct.tddft_start_state;
    dt = ct.tddft_time_step;
    is_root = (pct.kstart == 0 && pct.gridpe == 0);

    // Same starting point as rmg::tddft: orbitals, density and potentials of the last SCF run
    ReadData(ct.infile, vh.data(), rho_ground.data(), vxc.data(), Kptr);
    rho_ground.get_oppo();
    for(int i = 0; i < FP0_BASIS; i++) rho[i] = rho_ground[i];
    rho.get_oppo();

    get_dipole(rho.data(), rhoc.data(), dipole_tot);
    if(ct.dipole_corr[0]+ct.dipole_corr[1]+ct.dipole_corr[2] > 0)
        DipoleCorrection(dipole_tot, vh_dipole.data());

    fgobj<double> vtot;
    for(int i = 0; i < FP0_BASIS; i++)
    {
        vh_ground[i] = vh[i];
        vxc_ground[i] = vxc[i];
        vh_dipole_ground[i] = vh_dipole[i];
        vtot[i] = vxc[i] + vh[i] + vnuc[i] + vh_dipole[i];
    }
    GetVtotPsi(v_ground.data(), vtot.data(), Rmg_G->default_FG_RATIO);

    // Perturbations that are given as a potential
    v_kick.assign(pbasis, 0.0);
    if(ct.tddft_mode == EFIELD)
    {
        for(int i = 0; i < FP0_BASIS; i++) vtot[i] = 0.0;
        init_efield(vtot.data(), ct.efield_tddft_crds);
        GetVtotPsi(v_kick.data(), vtot.data(), Rmg_G->default_FG_RATIO);
    }
    else if(ct.tddft_mode == POINT_CHARGE)
    {
        init_point_charge_pot(v_kick.data(), 1);
    }

    int vbm = ct.nel/2 - 1;
    int h_state = vbm - ct.tddft_ehpair[1];
    int e_state = vbm + 1 + ct.tddft_ehpair[2];
    if(ct.tddft_mode == EH_PAIR && (h_state < first || e_state >= ct.num_states))
        rmg::error("The electron and hole states in tddft_ehpair are not available in this run.");

    kd.resize(ct.num_kpts_pe);
    int max_prop = 0;
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        kdata &k = kd[kpt];
        std::vector<double> gs(ct.num_states), occ;
        for(int st = 0; st < ct.num_states; st++) gs[st] = Kptr[kpt]->Kstates[st].occupation[0];
        occ = gs;
        if(ct.tddft_mode == EH_PAIR && kpt + pct.kstart == ct.tddft_ehpair[0])
        {
            occ[h_state] = std::max(occ[h_state] - ct.tddft_ehpair[3], 0.0);
            occ[e_state] = std::min(occ[e_state] + ct.tddft_ehpair[3], 2.0);
        }

        int last = first;
        for(int st = first; st < ct.num_states; st++)
            if(occ[st] > OCC_THRESHOLD || gs[st] > OCC_THRESHOLD) last = st + 1;
        k.nprop = last - first;
        if(k.nprop < 1) rmg::error("There are no occupied orbitals to propagate. Check tddft_start_state.");
        max_prop = std::max(max_prop, k.nprop);
        k.occ.assign(occ.begin() + first, occ.begin() + last);
        k.occ_gs.assign(gs.begin() + first, gs.begin() + last);

        // The exact propagator does not depend on the zero of energy, but the phase error of Crank-Nicolson
        // grows as (eig*dt)**3. Energies are measured from the middle of the gap (or from the last occupied
        // state if there are no empty ones) so the states that matter most have the smallest error and the
        // result does not depend on the arbitrary average potential of a periodic cell.
        double full = (ct.nspin == 1) ? 2.0 : 1.0;
        double homo = -DBL_MAX, lumo = DBL_MAX;
        for(int st = 0; st < ct.num_states; st++)
        {
            double eig = Kptr[kpt]->Kstates[st].eig[0];
            if(gs[st] > 0.5*full) homo = std::max(homo, eig);
            else lumo = std::min(lumo, eig);
        }
        if(homo == -DBL_MAX) homo = lumo;
        if(lumo == DBL_MAX) lumo = homo;
        k.eref = 0.5*(homo + lumo);

        size_t bytes = (size_t)k.nprop * (size_t)pbasis * sizeof(cplx);
        k.psi = (cplx *)RmgMallocHost(bytes);
        k.psi_new = (cplx *)RmgMallocHost(bytes);
        memcpy(k.psi, Kptr[kpt]->orbital_storage + (size_t)first * (size_t)pbasis, bytes);
        memcpy(k.psi_new, k.psi, bytes);

        setup_kinetic(kpt);
    }

    // The non-local operators can not be applied to more than non_local_block_size orbitals at once
    block = std::min(std::max(ct.non_local_block_size, 1), max_prop);
    work = (cplx *)RmgMallocHost((size_t)NWORK * (size_t)block * (size_t)pbasis * sizeof(cplx));
    fft_buf.resize(std::max((size_t)pbasis, coarse_pwaves->global_basis_alloc));

    v_0.resize(pbasis);
    v_m1.resize(pbasis);
    // Differs from the ground state only if the occupations were changed
    if(ct.tddft_mode == EH_PAIR) update_density(false);
    update_potential(v_0.data());
    v_m1 = v_0;

    if(ct.restart_tddft) pre_steps = read_checkpoint();
    total_time = pre_steps * dt;

    rmg::printlog("\n TDDFT propagator: Crank-Nicolson for orbitals on the real space grid");
    rmg::printlog("\n Number of states frozen in TDDFT:  %d", first);
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        rmg::printlog("\n kpoint %d: %d orbitals propagated, energy reference %f Ha", kpt + pct.kstart, kd[kpt].nprop, kd[kpt].eref);
    rmg::printlog("\n");
    if(ct.LOPTICS) rmg::printlog("\n LOPTICS is ignored with tddft_propagator = \"crank-nicolson\"\n");

    // Output files have the same names and layout as the ones from rmg::tddft
    std::string spin = "_spin" + std::to_string(pct.spinpe);
    if(is_root && ct.tddft_mode != EH_PAIR)
    {
        bool is_current = (ct.tddft_mode == VECTOR_POT);
        std::string filename = std::string(ct.basename) + spin + (is_current ? "_current.dat" : "_dipole.dat");
        out_fi = fopen(filename.c_str(), "w");
        if(!out_fi) rmg::error("Can not open the TDDFT output file.");
        fprintf(out_fi, "\n  &&electric field in cartesian unit:  %e  %e  %e ",
                ct.efield_tddft_crds[0], ct.efield_tddft_crds[1], ct.efield_tddft_crds[2]);
    }
    double start[3] = {dipole_tot[0], dipole_tot[1], dipole_tot[2]};
    if(ct.tddft_mode == VECTOR_POT) compute_current(start);
    if(out_fi) fprintf(out_fi, "\n  &&%s at ground state:  %18.10e  %18.10e  %18.10e ",
                ct.tddft_mode == VECTOR_POT ? "current" : "dipole", start[0], start[1], start[2]);

    if(pct.gridpe == 0) std::filesystem::create_directory("TDDFT_OCC");
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        if(pct.gridpe != 0) continue;
        std::string filename = "TDDFT_OCC/" + std::string(ct.basename) + spin + "_kpt" +
            std::to_string(kpt + pct.kstart) + "_occ.dat";
        kd[kpt].occ_fi = fopen(filename.c_str(), "w");
        if(!kd[kpt].occ_fi) rmg::error("Can not open the TDDFT occupation file.");
        fprintf(kd[kpt].occ_fi, "\n  &&time and occupation of ground state orbitals VBM-5 to VBM+7");
    }
}


rmg::tddft_orbital::~tddft_orbital(void)
{
    if(out_fi) fclose(out_fi);
    for(auto &k : kd)
    {
        if(k.occ_fi) fclose(k.occ_fi);
        RmgFreeHost(k.psi);
        RmgFreeHost(k.psi_new);
    }
    RmgFreeHost(work);
}


// The kinetic energy operator, which may be a finite difference or an FFT operator, is a convolution
// so it is diagonal in reciprocal space. Its values there are the FFT of the operator applied to a delta
// function, which gives the preconditioner exactly the operator that is used in H.
void rmg::tddft_orbital::setup_kinetic(int kpt)
{
    size_t alloc = std::max((size_t)pbasis, coarse_pwaves->global_basis_alloc);
    std::vector<cplx> delta(alloc, 0.0), tdelta(alloc, 0.0);
    if(Rmg_G->get_PX_OFFSET(1) == 0 && Rmg_G->get_PY_OFFSET(1) == 0 && Rmg_G->get_PZ_OFFSET(1) == 0) delta[0] = 1.0;

    KSTRUCT &kp = Kptr[kpt]->kp;
    ApplyAOperator(delta.data(), tdelta.data(), kp.kvec);
    for(int i = 0; i < pbasis; i++) tdelta[i] = -0.5*tdelta[i] + 0.5*kp.kmag*delta[i];
    coarse_pwaves->FftForward(tdelta.data(), tdelta.data());

    kd[kpt].kin.resize(pbasis);
    for(int i = 0; i < pbasis; i++) kd[kpt].kin[i] = std::real(tdelta[i]);
}


// out = (1 + i dt/2 (T + vbar))^-1 in
void rmg::tddft_orbital::precondition(int kpt, int n, cplx *in, cplx *out, double vbar)
{
    RmgTimer RT("2-TDDFT: CN precondition");
    std::vector<double> &kin = kd[kpt].kin;
    double scale = 1.0 / (double)coarse_pwaves->global_basis;
    for(int st = 0; st < n; st++)
    {
        cplx *a = &in[(size_t)st * pbasis], *b = &out[(size_t)st * pbasis];
        for(int i = 0; i < pbasis; i++) fft_buf[i] = a[i];
        coarse_pwaves->FftForward(fft_buf.data(), fft_buf.data());
        for(int i = 0; i < pbasis; i++) fft_buf[i] *= scale / cplx(1.0, 0.5*dt*(kin[i] + vbar));
        coarse_pwaves->FftInverse(fft_buf.data(), fft_buf.data());
        for(int i = 0; i < pbasis; i++) b[i] = fft_buf[i];
    }
}


// hpsi = (T + v + Vnl + vecp * E.velocity) psi for n <= block orbitals
void rmg::tddft_orbital::apply_h(int kpt, int n, cplx *psi, cplx *hpsi, double *v, double vecp)
{
    RmgTimer RT("2-TDDFT: CN apply H");
    Kpoint<cplx> *kptr = Kptr[kpt];
    BaseThread *T = BaseThread::getBaseThread(0);

    kptr->BetaProjector->project(kptr, psi, kptr->newsint_local, 0, n, beta_weight(kptr, 0));
    AppNls(kptr, kptr->newsint_local, psi, kptr->nv, kptr->ns, 0, n);

    int active_threads = std::max(rmg::get_active_threads(), 1);
    int nthreaded = (n / active_threads) * active_threads;
    for(int st1 = 0; st1 < nthreaded; st1 += active_threads)
    {
        SCF_THREAD_CONTROL thread_control = {};
        for(int ist = 0; ist < active_threads; ist++)
        {
            size_t offset = (size_t)(st1 + ist) * (size_t)pbasis;
            thread_control.job = HYBRID_APPLY_HAMILTONIAN;
            thread_control.vtot = v;
            thread_control.vxc_psi = NULL;
            thread_control.istate = st1 + ist;
            thread_control.sp = &kptr->Kstates[st1 + ist];
            thread_control.p1 = (void *)&psi[offset];
            thread_control.p2 = (void *)&hpsi[offset];
            thread_control.p3 = (void *)kptr;
            thread_control.nv = (void *)&kptr->nv[offset];
            thread_control.ns = (void *)&kptr->ns[offset];
            thread_control.basetag = kptr->Kstates[st1 + ist].istate;
            QueueThreadTask(ist, thread_control);
        }
        if(!ct.mpi_queue_mode) T->run_thread_tasks(active_threads);
    }
    if(ct.mpi_queue_mode && nthreaded) T->run_thread_tasks(active_threads, Rmg_Q);

    for(int st = nthreaded; st < n; st++)
    {
        size_t offset = (size_t)st * (size_t)pbasis;
        ApplyHamiltonian<cplx, cplx>(kptr, &kptr->Kstates[st], st, &psi[offset], &hpsi[offset], v, NULL, &kptr->nv[offset], false);
    }

    if(vecp != 0.0) add_velocity(kpt, n, psi, hpsi, vecp);
}


// hpsi += scale * E.(p + k + i[Vnl, r]) psi. This is the operator whose matrix elements VecPHmatrix and CurrentNlpp
// set up for rmg::tddft.
void rmg::tddft_orbital::add_velocity(int kpt, int n, cplx *psi, cplx *hpsi, double scale)
{
    Kpoint<cplx> *kptr = Kptr[kpt];
    const cplx I_t(0.0, 1.0);
    double *kvec = kptr->kp.kvec;
    double a[3];
    for(int i = 0; i < 3; i++) a[i] = scale * ct.efield_tddft_crds[i];
    double ak = a[0]*kvec[0] + a[1]*kvec[1] + a[2]*kvec[2];

    std::vector<cplx> gx(pbasis), gy(pbasis), gz(pbasis);
    for(int st = 0; st < n; st++)
    {
        cplx *p = &psi[(size_t)st * pbasis], *h = &hpsi[(size_t)st * pbasis];
        ApplyGradient(p, gx.data(), gy.data(), gz.data(), ct.force_grad_order, "Coarse");
        for(int i = 0; i < pbasis; i++) h[i] += -I_t*(a[0]*gx[i] + a[1]*gy[i] + a[2]*gz[i]) + ak*p[i];
    }

    size_t len = (size_t)n * (size_t)pbasis;
    cplx *sint = kptr->newsint_local, *nv = kptr->nv;

    // -i r Vnl psi
    kptr->BetaProjector->project(kptr, psi, sint, 0, n, beta_weight(kptr, 0));
    for(int ixyz = 0; ixyz < 3; ixyz++)
    {
        if(a[ixyz] == 0.0) continue;
        AppNls_0xyz(kptr, sint, psi, nv, kptr->ns, 0, n, ixyz + 1);
        for(size_t i = 0; i < len; i++) hpsi[i] -= I_t*a[ixyz]*nv[i];
    }
    // +i Vnl r psi
    for(int ixyz = 0; ixyz < 3; ixyz++)
    {
        if(a[ixyz] == 0.0) continue;
        kptr->BetaProjector->project(kptr, psi, sint, 0, n, beta_weight(kptr, ixyz + 1));
        AppNls_0xyz(kptr, sint, psi, nv, kptr->ns, 0, n, 0);
        for(size_t i = 0; i < len; i++) hpsi[i] += I_t*a[ixyz]*nv[i];
    }
}


// result[st] = <a_st | b_st>. The volume element is left out because only ratios are used.
void rmg::tddft_orbital::dots(int n, cplx *a, cplx *b, cplx *result)
{
    for(int st = 0; st < n; st++)
    {
        cplx *x = &a[(size_t)st * pbasis], *y = &b[(size_t)st * pbasis];
        double re = 0.0, im = 0.0;
        for(int i = 0; i < pbasis; i++)
        {
            re += x[i].real()*y[i].real() + x[i].imag()*y[i].imag();
            im += x[i].real()*y[i].imag() - x[i].imag()*y[i].real();
        }
        result[st] = cplx(re, im);
    }
}


// Solves (1 + i dt/2 (H - eref)) x = b for n <= block orbitals with right preconditioned BiCGStab. The orbitals
// are independent of each other but share the operator applications and the global sums. On entry x is the
// initial guess. Returns the number of iterations (two applications of H each).
int rmg::tddft_orbital::solve(int kpt, int n, cplx *b, cplx *x, double *v, double vecp, double &max_res)
{
    size_t stride = (size_t)n * (size_t)pbasis;
    cplx *r = work, *r0 = r + stride, *p = r0 + stride, *ap = p + stride;
    cplx *as = ap + stride, *ph = as + stride, *sh = ph + stride;

    const cplx itau(0.0, 0.5*dt);
    double tol2 = ct.tddft_cn_tolerance * ct.tddft_cn_tolerance;

    // Put the zero of energy into the local potential
    std::vector<double> vs(pbasis);
    double vbar = 0.0;
    for(int i = 0; i < pbasis; i++) vs[i] = v[i] - kd[kpt].eref;
    for(int i = 0; i < pbasis; i++) vbar += vs[i];
    MPI_Allreduce(MPI_IN_PLACE, &vbar, 1, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
    vbar /= (double)coarse_pwaves->global_basis;

    auto apply_a = [&](cplx *in, cplx *out)
    {
        apply_h(kpt, n, in, out, vs.data(), vecp);
        for(size_t i = 0; i < stride; i++) out[i] = in[i] + itau*out[i];
    };
    auto sum = [&](std::vector<cplx> &d)
    {
        MPI_Allreduce(MPI_IN_PLACE, d.data(), 2*(int)d.size(), MPI_DOUBLE, MPI_SUM, pct.grid_comm);
    };

    std::vector<cplx> rho1(n, 1.0), rho0(n, 1.0), alpha(n, 1.0), omega(n, 1.0), d(3*n), e(n);
    std::vector<double> bnorm(n);
    std::vector<char> active(n, 1);

    apply_a(x, ap);
    for(size_t i = 0; i < stride; i++)
    {
        r[i] = b[i] - ap[i];
        r0[i] = r[i];
        p[i] = 0.0;
        ap[i] = 0.0;
    }
    dots(n, b, b, &d[0]);
    dots(n, r, r, &d[n]);
    dots(n, r0, r, &d[2*n]);
    sum(d);

    int iter = 0;
    while(true)
    {
        int nactive = 0;
        max_res = 0.0;
        for(int st = 0; st < n; st++)
        {
            if(iter == 0) bnorm[st] = d[st].real();
            double res = d[n + st].real() / bnorm[st];
            max_res = std::max(max_res, res);
            active[st] = res > tol2;
            nactive += active[st];
            rho1[st] = d[2*n + st];
        }
        max_res = sqrt(max_res);
        if(!nactive || iter == MAX_SOLVER_ITER) break;
        iter++;

        for(int st = 0; st < n; st++)
        {
            size_t o = (size_t)st * pbasis;
            if(!active[st])
            {
                for(int i = 0; i < pbasis; i++) p[o+i] = 0.0;
                continue;
            }
            double rr = d[n + st].real();
            if(std::abs(rho1[st]) < 1.0e-14*rr || omega[st] == 0.0)
            {
                // Breakdown: start again from the current residual
                for(int i = 0; i < pbasis; i++) { r0[o+i] = r[o+i]; p[o+i] = r[o+i]; }
                rho1[st] = rr;
            }
            else
            {
                cplx beta = (rho1[st]/rho0[st]) * (alpha[st]/omega[st]);
                for(int i = 0; i < pbasis; i++) p[o+i] = r[o+i] + beta*(p[o+i] - omega[st]*ap[o+i]);
            }
        }

        precondition(kpt, n, p, ph, vbar);
        apply_a(ph, ap);
        dots(n, r0, ap, e.data());
        sum(e);
        for(int st = 0; st < n; st++)
        {
            size_t o = (size_t)st * pbasis;
            alpha[st] = (active[st] && e[st] != 0.0) ? rho1[st]/e[st] : 0.0;
            for(int i = 0; i < pbasis; i++) r[o+i] -= alpha[st]*ap[o+i];
        }

        precondition(kpt, n, r, sh, vbar);
        apply_a(sh, as);
        dots(n, as, r, &d[0]);
        dots(n, as, as, &d[n]);
        std::fill(d.begin() + 2*n, d.end(), 0.0);
        sum(d);
        for(int st = 0; st < n; st++)
        {
            size_t o = (size_t)st * pbasis;
            if(!active[st]) continue;
            omega[st] = (d[n + st].real() > 0.0) ? d[st]/d[n + st].real() : 0.0;
            for(int i = 0; i < pbasis; i++)
            {
                x[o+i] += alpha[st]*ph[o+i] + omega[st]*sh[o+i];
                r[o+i] -= omega[st]*as[o+i];
            }
            rho0[st] = rho1[st];
        }

        std::fill(d.begin(), d.begin() + n, 0.0);
        dots(n, r, r, &d[n]);
        dots(n, r0, r, &d[2*n]);
        sum(d);
    }
    return iter;
}


// psi_new = (1 + i dt/2 H)^-1 (1 - i dt/2 H) psi. On entry psi_new is the best current guess of the result.
void rmg::tddft_orbital::propagate(int kpt, double *v, double vecp, int &iters, double &max_res)
{
    RmgTimer RT("2-TDDFT: CN propagate");
    kdata &k = kd[kpt];
    for(int st = 0; st < k.nprop; st += block)
    {
        int n = std::min(block, k.nprop - st);
        size_t len = (size_t)n * (size_t)pbasis;
        cplx *psi = &k.psi[(size_t)st * pbasis], *y = &k.psi_new[(size_t)st * pbasis];
        double res;
        for(size_t i = 0; i < len; i++) y[i] = 0.5*(y[i] + psi[i]);
        int it = solve(kpt, n, psi, y, v, vecp, res);
        for(size_t i = 0; i < len; i++) y[i] = 2.0*y[i] - psi[i];
        iters = std::max(iters, it);
        max_res = std::max(max_res, res);
    }
}


// rho = rho_ground + change of the density of the propagated orbitals. Working with the change keeps the
// ground state density of the SCF run, as is done in GetNewRho_rmgtddft.
void rmg::tddft_orbital::update_density(bool use_new)
{
    RmgTimer RT("2-TDDFT: Rho");
    wfobj<double> drho;
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        kdata &k = kd[kpt];
        double weight = Kptr[kpt]->kp.kweight;
        cplx *psi = use_new ? k.psi_new : k.psi;
        cplx *psi_gs = Kptr[kpt]->orbital_storage + (size_t)first * (size_t)pbasis;
        for(int st = 0; st < k.nprop; st++)
        {
            size_t o = (size_t)st * pbasis;
            double f = weight * k.occ[st], f_gs = weight * k.occ_gs[st];
            for(int i = 0; i < pbasis; i++) drho[i] += f*std::norm(psi[o+i]) - f_gs*std::norm(psi_gs[o+i]);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, drho.data(), pbasis, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);

    int ratio = Rmg_G->default_FG_RATIO;
    static Prolong P(ratio, ct.prolong_order, ct.cmix, *Rmg_T, Rmg_L, *Rmg_G);
    fgobj<double> drho_fine;
    P.prolong(drho_fine.data(), drho.data(), drho_fine.dimx, drho_fine.dimy, drho_fine.dimz, drho.dimx, drho.dimy, drho.dimz);
    for(int i = 0; i < FP0_BASIS; i++) rho[i] = rho_ground[i] + drho_fine[i];
    rho.get_oppo();
}


// Hartree and exchange-correlation potentials of rho, and the total local potential on the wavefunction grid
void rmg::tddft_orbital::update_potential(double *v)
{
    RmgTimer *RT = new RmgTimer("2-TDDFT: exchange/correlation");
    double etxc, vtxc;
    compute_vxc(rho.data(), rhocore.data(), etxc, vtxc, vxc.data(), ct.nspin);
    delete RT;

    RT = new RmgTimer("2-TDDFT: Vh");
    VhDriver(rho.data(), rhoc.data(), vh.data(), ct.vh_ext, 1.0e-12);
    delete RT;

    get_dipole(rho.data(), rhoc.data(), dipole_tot);
    if(ct.dipole_corr[0]+ct.dipole_corr[1]+ct.dipole_corr[2] > 0)
        DipoleCorrection(dipole_tot, vh_dipole.data());

    fgobj<double> dv;
    wfobj<double> dv_psi;
    for(int i = 0; i < FP0_BASIS; i++)
        dv[i] = vxc[i] - vxc_ground[i] + vh[i] - vh_ground[i] + vh_dipole[i] - vh_dipole_ground[i];
    GetVtotPsi(dv_psi.data(), dv.data(), Rmg_G->default_FG_RATIO);
    for(int i = 0; i < pbasis; i++) v[i] = v_ground[i] + dv_psi[i];
}


// Expectation value of the velocity operator p + k + i[Vnl, r] for the orbitals at time t
void rmg::tddft_orbital::compute_current(double *current)
{
    RmgTimer RT("2-TDDFT: current and dipole");
    double vel = Rmg_L.get_omega() / (double)coarse_pwaves->global_basis;
    std::vector<cplx> g(3*(size_t)pbasis);
    for(int i = 0; i < 3; i++) current[i] = 0.0;
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        kdata &k = kd[kpt];
        Kpoint<cplx> *kptr = Kptr[kpt];
        double *kvec = kptr->kp.kvec;
        for(int st0 = 0; st0 < k.nprop; st0 += block)
        {
            int n = std::min(block, k.nprop - st0);
            cplx *psi = &k.psi[(size_t)st0 * pbasis];
            for(int st = 0; st < n; st++)
            {
                cplx *p = &psi[(size_t)st * pbasis];
                double f = vel * kptr->kp.kweight * k.occ[st0 + st];
                ApplyGradient(p, &g[0], &g[pbasis], &g[2*(size_t)pbasis], ct.force_grad_order, "Coarse");
                for(int ixyz = 0; ixyz < 3; ixyz++)
                {
                    double sum = 0.0;
                    for(int i = 0; i < pbasis; i++)
                        sum += std::imag(std::conj(p[i])*g[ixyz*(size_t)pbasis + i]) + kvec[ixyz]*std::norm(p[i]);
                    current[ixyz] += f*sum;
                }
            }
            kptr->BetaProjector->project(kptr, psi, kptr->newsint_local, 0, n, beta_weight(kptr, 0));
            for(int ixyz = 0; ixyz < 3; ixyz++)
            {
                // <i[Vnl, r]> = 2 Re <psi| -i r Vnl |psi> = 2 Im <psi| r Vnl |psi>
                AppNls_0xyz(kptr, kptr->newsint_local, psi, kptr->nv, kptr->ns, 0, n, ixyz + 1);
                for(int st = 0; st < n; st++)
                {
                    double f = vel * kptr->kp.kweight * k.occ[st0 + st], sum = 0.0;
                    size_t o = (size_t)st * pbasis;
                    for(int i = 0; i < pbasis; i++) sum += std::imag(std::conj(psi[o+i])*kptr->nv[o+i]);
                    current[ixyz] += 2.0*f*sum;
                }
            }
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, current, 3, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
    MPI_Allreduce(MPI_IN_PLACE, current, 3, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);
    Rmg_Symm->symm_vec(current);
}


// Largest deviation of the norm of an orbital from its norm in the ground state. Crank-Nicolson is unitary
// so this only measures how well the linear systems were solved.
double rmg::tddft_orbital::norm_error(void)
{
    double err = 0.0;
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        kdata &k = kd[kpt];
        cplx *psi_gs = Kptr[kpt]->orbital_storage + (size_t)first * (size_t)pbasis;
        std::vector<cplx> d(2*k.nprop);
        dots(k.nprop, k.psi, k.psi, &d[0]);
        dots(k.nprop, psi_gs, psi_gs, &d[k.nprop]);
        MPI_Allreduce(MPI_IN_PLACE, d.data(), 4*k.nprop, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
        for(int st = 0; st < k.nprop; st++) err = std::max(err, std::abs(d[st].real()/d[k.nprop + st].real() - 1.0));
    }
    MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, pct.kpsub_comm);
    return err;
}


// Occupation of ground state orbital i: sum_n occ_n |<phi_i|psi_n(t)>|^2. Only used for output.
void rmg::tddft_orbital::write_occupations(int kpt, double time)
{
    kdata &k = kd[kpt];
    int vbm = ct.nel/2 - 1;
    int i0 = std::max(vbm - 5, first), i1 = std::min(vbm + 8, ct.num_states);
    int m = i1 - i0;
    if(m < 1) return;
    cplx alpha(Rmg_L.get_omega() / (double)coarse_pwaves->global_basis), zero(0.0);
    std::vector<cplx> ov((size_t)m * (size_t)k.nprop);
    rmg::gemm("c", "n", m, k.nprop, pbasis, alpha, Kptr[kpt]->orbital_storage + (size_t)i0 * (size_t)pbasis, pbasis,
            k.psi, pbasis, zero, ov.data(), m);
    MPI_Allreduce(MPI_IN_PLACE, ov.data(), 2*m*k.nprop, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
    if(!k.occ_fi) return;
    fprintf(k.occ_fi, " \n %f", time);
    for(int i = 0; i < m; i++)
    {
        double occ = 0.0;
        for(int st = 0; st < k.nprop; st++) occ += k.occ[st]*std::norm(ov[i + (size_t)st * m]);
        fprintf(k.occ_fi, " %8.4f ", occ);
    }
}


std::string rmg::tddft_orbital::checkpoint_name(int kpt)
{
    return std::format("{}_cn_spin{}_kpt{}_gridpe{}", ct.outfile_tddft, pct.spinpe, kpt + pct.kstart, pct.gridpe);
}


void rmg::tddft_orbital::write_checkpoint(int steps)
{
    RmgTimer RT("2-TDDFT: Write");
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        std::filesystem::path path(checkpoint_name(kpt));
        std::error_code ec;
        if(path.has_parent_path()) std::filesystem::create_directories(path.parent_path(), ec);
        std::ofstream f(path, std::ios::binary | std::ios::trunc);
        int header[3] = {pbasis, kd[kpt].nprop, steps};
        f.write((char *)header, sizeof(header));
        f.write((char *)v_0.data(), pbasis*sizeof(double));
        f.write((char *)v_m1.data(), pbasis*sizeof(double));
        f.write((char *)kd[kpt].psi, (size_t)kd[kpt].nprop * (size_t)pbasis * sizeof(cplx));
        f.close();
        if(!f) rmg::error("Can not write the TDDFT restart file.");
    }
}


int rmg::tddft_orbital::read_checkpoint(void)
{
    int steps = 0;
    for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        std::string name = std::format("{}_cn_spin{}_kpt{}_gridpe{}", ct.infile_tddft, pct.spinpe, kpt + pct.kstart, pct.gridpe);
        std::ifstream f(name, std::ios::binary);
        int header[3] = {0, 0, 0};
        f.read((char *)header, sizeof(header));
        if(!f) rmg::error("Can not read the TDDFT restart file of the crank-nicolson propagator.");
        if(header[0] != pbasis || header[1] != kd[kpt].nprop)
            rmg::error("The TDDFT restart file does not match this run (grid, number of MPI tasks or occupied orbitals).");
        steps = header[2];
        f.read((char *)v_0.data(), pbasis*sizeof(double));
        f.read((char *)v_m1.data(), pbasis*sizeof(double));
        size_t len = (size_t)kd[kpt].nprop * (size_t)pbasis;
        f.read((char *)kd[kpt].psi, len * sizeof(cplx));
        if(!f) rmg::error("The TDDFT restart file is incomplete.");
        memcpy(kd[kpt].psi_new, kd[kpt].psi, len * sizeof(cplx));
    }
    return steps;
}


void rmg::tddft_orbital::run(void)
{
    RmgTimer RT0("2-TDDFT-run");
    std::vector<double> v_1(pbasis), v_new(pbasis), v_mid(pbasis);

    for(int step = 0; step < ct.tddft_steps; step++)
    {
        int tot_steps = pre_steps + step;

        // The perturbation acts during the first step only. As in rmg::tddft it is part of H(t) but not of
        // H(t+dt), so half of it enters the average.
        bool kick = (tot_steps == 0);
        double vecp = (kick && ct.tddft_mode == VECTOR_POT) ? 0.5 : 0.0;
        double vkick = (kick && ct.tddft_mode != VECTOR_POT) ? 0.5/dt : 0.0;

        // Linear extrapolation for the first guess of the potential at t+dt
        for(int i = 0; i < pbasis; i++) v_1[i] = 2.0*v_0[i] - v_m1[i];

        double err = DBL_MAX;
        for(int scf = 0; scf < MAX_SCF_ITER && err > SCF_THRESHOLD; scf++)
        {
            for(int i = 0; i < pbasis; i++) v_mid[i] = 0.5*(v_0[i] + v_1[i]) + vkick*v_kick[i];
            int iters = 0;
            double res = 0.0;
            for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++) propagate(kpt, v_mid.data(), vecp, iters, res);
            MPI_Allreduce(MPI_IN_PLACE, &res, 1, MPI_DOUBLE, MPI_MAX, pct.kpsub_comm);
            if(res > ct.tddft_cn_tolerance)
                rmg::printlog("WARNING: step %d: the Crank-Nicolson linear solver stopped at a residual of %e\n", tot_steps, res);

            update_density(true);
            update_potential(v_new.data());
            err = 0.0;
            for(int i = 0; i < pbasis; i++) err = std::max(err, std::abs(v_new[i] - v_1[i]));
            MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, pct.grid_comm);
            MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, pct.kpsub_comm);
            MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, pct.spin_comm);
            v_1 = v_new;

            if(pct.imgpe == 0) printf("step: %5d  iteration: %d  thrs= %12.5e err=  %12.5e  solver iterations: %d \n",
                    step, scf, SCF_THRESHOLD, err, iters);
            rmg::printlog("step: %5d  iteration: %d  thrs= %12.5e err=  %12.5e  solver iterations: %d \n",
                    step, scf, SCF_THRESHOLD, err, iters);
        }
        if(err > SCF_THRESHOLD)
            rmg::printlog("WARNING: step %d is not self-consistent, last change of the potential %e Ha\n", tot_steps, err);

        // Accept the step
        for(auto &k : kd)
        {
            // Linear extrapolation gives the solver a good starting guess for the next step
            size_t len = (size_t)k.nprop * (size_t)pbasis;
            for(size_t i = 0; i < len; i++)
            {
                cplx next = 2.0*k.psi_new[i] - k.psi[i];
                k.psi[i] = k.psi_new[i];
                k.psi_new[i] = next;
            }
        }
        v_m1 = v_0;
        v_0 = v_1;

        double out[3] = {dipole_tot[0], dipole_tot[1], dipole_tot[2]};
        if(ct.tddft_mode == VECTOR_POT) compute_current(out);
        if(out_fi) fprintf(out_fi, "\n  %f  %18.10e  %18.10e  %18.10e ", total_time, out[0], out[1], out[2]);
        for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++) write_occupations(kpt, total_time);
        rmg::printlog("step: %5d  largest error in the norm of an orbital: %e\n", step, norm_error());

        if((step + 1) % ct.checkpoint == 0 || step + 1 == ct.tddft_steps)
        {
            write_checkpoint(tot_steps + 1);
            if(out_fi) fflush(out_fi);
            for(auto &k : kd) if(k.occ_fi) fflush(k.occ_fi);
        }
        total_time += dt;
    }
}
