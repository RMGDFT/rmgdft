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


#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <limits.h>
#include "transition.h"
#include "vhartree.h"
#include "blas_driver.h"
#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "Functional.h"
#include "GridObject.h"
#include "BerryPhase.h"
#include "Solvers.h"



template bool Scf<double> (spinobj<double> &, fgobj<double> &, double *,
                           int, int, Kpoint<double> **, std::vector<double> &);
template bool Scf<std::complex<double> > (spinobj<double> &, fgobj<double> &, double *,
                           int, int, Kpoint<std::complex<double>> **, std::vector<double> &);

template <typename OrbitalType> bool Scf (
          spinobj<double> &vxc_in, fgobj<double> &vh_in, double *vh_ext,
          int spin_flag, int boundaryflag, Kpoint<OrbitalType> **Kptr, std::vector<double>& RMSdV)
{
    if(ct.verbose) {
        printf("PE: %d  start scf \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }


    spinobj<double> &rho = *(Kptr[0]->rho);
    spinobj<double> &vxc = *(Kptr[0]->vxc);
    fgobj<double> &rhoc = *(Kptr[0]->rhoc);
    fgobj<double> &rhocore = *(Kptr[0]->rhocore);
    fgobj<double> &vnuc = *(Kptr[0]->vnuc);
    fgobj<double> &vh = *(Kptr[0]->vh);
    //fgobj<double> &vh_ext = *(Kptr[0]->vh_ext);

    RmgTimer RT0("2-Scf steps"), *RT1;
    RmgTimer RTt("1-TOTAL: run: Scf steps");

    bool CONVERGED = false;
    double t3;
    double *vxc_psi=NULL;
    double t[3];                  /* SCF checks and average potential */
    double max_unocc_res = 0.0;

    spinobj<double> new_rho;
    fgobj<double> vtot;
    fgobj<double> vh_dipole_corr;
    wfobj<double> vtot_psi;
    int FP0_BASIS = vtot.size();
    int P0_BASIS = vtot_psi.size();

    if(ct.dipole_corr[0]+ct.dipole_corr[1]+ct.dipole_corr[2] >0)
    {
        double dipole[3];
        get_dipole(rho.data(), rhoc.data(),dipole);
        //get_dipole(rho.data(),dipole);
        rmg::printlog("\n dipole %f %f %f", dipole[0], dipole[1], dipole[2]);
        DipoleCorrection(dipole,  vh_dipole_corr.data());
    }
    else
    {
        for (int idx = 0; idx < vtot.pbasis; idx++) {
            vh_dipole_corr[idx] = 0.0;
        }
    }
    /* save old vhxc + vnuc */
    for (int idx = 0; idx < vtot.pbasis; idx++) {
        vtot[idx] = vxc[idx] + vh[idx] + vnuc[idx] + vh_dipole_corr[idx];
    }

    if(ct.noncoll) vxc_psi = new double[4*P0_BASIS];

    /* Evaluate XC energy and potential */
    RT1 = new RmgTimer("2-Scf steps: exchange/correlation");
    compute_vxc(rho.data(), rhocore.data(), ct.XC, ct.vtxc, vxc.data(), ct.nspin );
    //if(pct.gridpe==0)printf("\nXC = %f  %f\n", ct.XC, ct.vtxc);
    delete RT1;

    double rms_target = std::min(std::max(ct.rms/ct.hartree_rms_ratio, 1.0e-12), 1.0e-6);

    RT1 = new RmgTimer("2-Scf steps: Hartree");
    double hartree_residual = VhDriver(rho.data(), rhoc.data(), vh.data(), vh_ext, rms_target);
    delete(RT1);

    /* check convergence */
    t[0] = t[1] = t[2] = 0.0;

    for (int idx = 0; idx < vtot.pbasis; idx++)
    {
        t3 = -vtot[idx];
        vtot[idx] = vxc[idx] + vh[idx] + vnuc[idx] + vh_dipole_corr[idx];
        t3 += vtot[idx];
        t[0] += rho[idx] * t3;
        t[1] += t3 * t3;
        t[2] += (vh[idx] - vh_in[idx])*(vh[idx] - vh_in[idx]);
    }                           /* idx */

    MPI_Allreduce(MPI_IN_PLACE, t, 3, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
    MPI_Allreduce(MPI_IN_PLACE, t, 3, MPI_DOUBLE, MPI_SUM, pct.spin_comm);
    MPI_Allreduce(MPI_IN_PLACE, t, 3, MPI_DOUBLE, MPI_MAX, pct.img_comm);
    t[0] *= rho.vel();
    t[2] *= vh.vel();

    /* get the averaged value over each spin and each fine grid */
    if(ct.AFM)
    {
        t[1] = sqrt (t[1] / ((double) (ct.psi_fnbasis)));  
        t[2] = sqrt (t[2] / ((double) (ct.psi_fnbasis)));
    }
    else
    {
        t[1] = sqrt (t[1] / ((double) (ct.nspin * ct.psi_fnbasis)));  
        t[2] = sqrt (t[2] / ((double) (ct.nspin * ct.psi_fnbasis)));
    }
    ct.rms = t[1];
    ct.rms_vh = t[2];

    // Save input hartree potential
    vh_in = vh;

    if(std::isnan(ct.rms))
        rmg::error("NaN encountered in computational stream. Terminating.\n");

    if (ct.scf_steps)
    {
        //rmg::printlog("scf check: <rho dv>   = %8.2e\n", t[0]);
        RMSdV.emplace_back(t[1]);
        if(ct.poisson_solver == MULTIGRID_SOLVER) 
            rmg::printlog("hartree residual      = %8.2e\n", hartree_residual);
        rmg::printlog("average potential <V> = %8.2e\n", t[2]);
    }

    if(!Verify ("freeze_occupied", true, Kptr[0]->ControlMap)) {
        if (ct.scf_steps && t[1] < ct.thr_rms) CONVERGED = true;
    }

    // Transfer vtot from the fine grid to the wavefunction grid
    GetVtotPsi (vtot_psi.data(), vtot.data(), Rmg_G->default_FG_RATIO);
    if(ct.noncoll)
        for(int is = 0; is < ct.nspin; is++)
        {
            double *vptr = vxc.data();
            GetVtotPsi (&vxc_psi[is*P0_BASIS], &vptr[is*FP0_BASIS], Rmg_G->default_FG_RATIO);
        }

    /*Generate the Dnm_I */
    get_ddd (vtot.data(), vxc.data(), true);

    for(int berryloop = 0; berryloop < ct.BerryPhaseCycle; berryloop++)
    {
        if(ct.BerryPhase)
        {
            if(std::abs(Rmg_BP->efield_mag)>Rmg_BP->eps)
            {
                Rmg_BP->CalcBP(Kptr);
            }
        }

        // Loop over k-points
        for(int kpt = 0;kpt < ct.num_kpts_pe;kpt++) {

            // Exact exchange with slot vectors (vexx_i added to orbital slot i) needs the multigrid solver:
            // Davidson expansion vectors have no slot. The ACE operator acts on any vector, so with it
            // the Davidson solver can be used.
            if (ct.kohn_sham_solver == MULTIGRID_SOLVER || 
                    ((ct.scf_steps < ct.davidson_premg) && (ct.md_steps == 0) && (ct.runflag != RESTART )) ||
                    (ct.xc_is_hybrid && Functional::is_exx_active() && !ct.exx_ace_active)) {
                rmg::sync_device();
                RmgTimer *RT1 = new RmgTimer("2-Scf steps: MgridSubspace");
                Kptr[kpt]->MgridSubspaceBlocked(vtot_psi.data(), vxc_psi);
                // For tddft CVE on the first step make sure we have a good starting point
                if(ct.forceflag == TDDFT_CVE && ct.md_steps < 1)
                {
                    Kptr[kpt]->MgridSubspaceBlocked(vtot_psi.data(), vxc_psi);
                    Kptr[kpt]->MgridSubspaceBlocked(vtot_psi.data(), vxc_psi);
                }
                rmg::sync_device();
                delete RT1;
            }
            else if(ct.kohn_sham_solver == DAVIDSON_SOLVER) {
                int notconv;
                RmgTimer *RT1 = new RmgTimer("2-Scf steps: Davidson");
                Kptr[kpt]->Davidson(vtot_psi.data(), vxc_psi, notconv);
                delete RT1;
            }

            // Needed to ensure consistency with some types of kpoint parrelization
            MPI_Barrier(pct.grid_comm);
        } // end loop over kpoints
    }

    if (ct.nspin == 2)
        GetOppositeEigvals (Kptr);

    for(int kpt = 0;kpt < ct.num_kpts_pe;kpt++) {
        int factor = 1;
        if(ct.nspin == 2) factor = 2;
        ct.kp[kpt+pct.kstart].eigs.resize(ct.num_states * factor);
        for(int st = 0; st < ct.num_states; st++)
            ct.kp[kpt+pct.kstart].eigs[st] = Kptr[kpt]->Kstates[st].eig[0];

        if(ct.nspin == 2)
        {
            for(int st = 0; st < ct.num_states; st++)
                ct.kp[kpt+pct.kstart].eigs[st + ct.num_states] = Kptr[kpt]->Kstates[st].eig[1];
        }
    }


    //    if(ct.ldaU_mode != LDA_PLUS_U_NONE && (ct.ns_occ_rms >1.0e-15 || ct.scf_steps ==0) && ct.scf_steps  < ct.freeze_ldaU_steps )
    if(ct.ldaU_mode != LDA_PLUS_U_NONE && (ct.ns_occ_rms >1.0e-15 || ct.scf_steps ==0))
    {
        RmgTimer("3-MgridSubspace: ldaUop x psi");
        int pstride = Kptr[0]->ldaU->ldaU_m;
        int num_ldaU_ions = Kptr[0]->ldaU->num_ldaU_ions;
        int occ_size = ct.nspin * num_ldaU_ions * pstride * pstride;

        doubleC_4d_array old_ns_occ, new_ns_occ;
        old_ns_occ.resize(boost::extents[ct.nspin][num_ldaU_ions][Kptr[0]->ldaU->ldaU_m][Kptr[0]->ldaU->ldaU_m]);
        new_ns_occ.resize(boost::extents[ct.nspin][num_ldaU_ions][Kptr[0]->ldaU->ldaU_m][Kptr[0]->ldaU->ldaU_m]);

        old_ns_occ =  Kptr[0]->ldaU->ns_occ;

        for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
        {
            LdaplusUxpsi(Kptr[kpt], 0, Kptr[kpt]->nstates, Kptr[kpt]->orbitalsint_local);
            Kptr[kpt]->ldaU->calc_ns_occ(Kptr[kpt]->orbitalsint_local, 0, Kptr[kpt]->nstates);
            for(int idx = 0; idx< occ_size; idx++)
            {
                new_ns_occ.data()[idx] += Kptr[kpt]->ldaU->ns_occ.data()[idx];
            }
        }

        MPI_Allreduce(MPI_IN_PLACE, (double *)new_ns_occ.data(), occ_size * 2, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);

        Rmg_Symm->symm_nsocc(new_ns_occ.data(), pstride, Kptr[0]->ldaU->map_to_ldaU_ion, Kptr[0]->ldaU->ldaU_ion_index);
        if(ct.AFM)
        {
            Rmg_Symm->nsocc_AFM(new_ns_occ, Kptr[0]->ldaU->ldaU_m, Kptr[0]->ldaU->map_to_ldaU_ion, Kptr[0]->ldaU->ldaU_ion_index);
        }


        // for spin-polarized case, only the first spin on the pe are symmetrized so communicate to opposite spin
        if(ct.nspin == 2 && !ct.AFM)
        {
            MPI_Status status;
            int len = 2 * Kptr[0]->ldaU->num_ldaU_ions * pstride * pstride;
            double *sendbuf = (double *)new_ns_occ.data();
            double *recvbuf = sendbuf + len;
            MPI_Sendrecv(sendbuf, len, MPI_DOUBLE, (pct.spinpe+1)%2, pct.gridpe,
                    recvbuf, len, MPI_DOUBLE, (pct.spinpe+1)%2, pct.gridpe, pct.spin_comm, &status);

        }


        ct.ns_occ_rms = 0.0;
        for(int idx = 0; idx < occ_size; idx++)
        {
            ct.ns_occ_rms += std::norm (old_ns_occ.data()[idx] - new_ns_occ.data()[idx]);
        }
        ct.ns_occ_rms = sqrt(ct.ns_occ_rms / occ_size);

        if( ct.scf_steps  < ct.freeze_ldaU_steps )
        {
            MixLdaU(occ_size *2, (double *)new_ns_occ.data(), (double *)old_ns_occ.data(), Kptr[0]->ControlMap, false);
        }

        for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
        {
            Kptr[kpt]->ldaU->ns_occ = old_ns_occ;
            Kptr[kpt]->ldaU->calc_energy();
        }
        if(ct.verbose) Kptr[0]->ldaU->write_ldaU();

    }

    /* Take care of occupation filling */
    if(ct.verbose) {
        printf("PE: %d  start find Fermi \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }
    ct.efermi = Fill (Kptr, ct.occ_width, ct.nel, ct.occ_mix, ct.num_states, ct.occ_flag, ct.mp_order);
    if(ct.verbose) {
        printf("PE: %d  done find Fermi \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }

    rmg::printlog ("\n");
    //progress_tag ();
    rmg::printlog ("FERMI ENERGY = %15.8f eV\n", ct.efermi * Ha_eV);

    // Calculate total energy 
    // Eigenvalues are based on in potentials and density
    if(ct.verbose) {
        printf("PE: %d  start GetTe \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }
    GetTe (rho, rhocore, rhoc, vh, vxc, Kptr, !ct.scf_steps);
    if(ct.verbose) {
        printf("PE: %d  donet GetTe \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }

    /* Generate new density */
    RT1 = new RmgTimer("2-Scf steps: GetNewRho");
    if(ct.verbose) {
        printf("PE: %d  start GetNewRho \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }
    GetNewRho(Kptr, new_rho.data());
    // Nonmagnetic noncollinear run: drop the magnetization noise from the output density.
    if(ct.nspin == 4 && ct.noncoll_nonmagnetic)
        for(size_t ix = (size_t)new_rho.pbasis;ix < 4*(size_t)new_rho.pbasis;ix++) new_rho.data()[ix] = 0.0;
    else if(ct.nspin == 4 && ct.noncoll_fixed_axis)
    {
        // Collinear mode: keep only the component of m along the axis.
        double *mx = new_rho.data() + new_rho.pbasis, *my = new_rho.data() + 2*new_rho.pbasis, *mz = new_rho.data() + 3*new_rho.pbasis;
        const double *u = ct.noncoll_axis;
        for(size_t ix = 0;ix < (size_t)new_rho.pbasis;ix++)
        {
            double mp = mx[ix]*u[0] + my[ix]*u[1] + mz[ix]*u[2];
            mx[ix] = mp*u[0]; my[ix] = mp*u[1]; mz[ix] = mp*u[2];
        }
    }
    if(ct.verbose) {
        printf("PE: %d  done GetNewRho \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }
    new_rho.get_oppo();
    delete(RT1);

    // Get Hartree potential for the output density
    fgobj<double> vh_out;
    RT1 = new RmgTimer("2-Scf steps: Hartree");
    VhDriver(new_rho.data(), rhoc.data(), vh_out.data(), vh_ext, rms_target);
    delete RT1;

    // Compute convergence measure (2nd order variational term) and average by nspin
    spinobj<double> rho_diff;
    rho_diff = new_rho;
    for(int i = 0;i < rho.pbasis;i++) rho_diff[i] -= rho[i];

    double sum[2] = {0.0, 0.0};
    for(int i = 0;i < rho.pbasis;i++) sum[0] += (vh_out[i] - vh[i]) * rho_diff[i];
    for(int i = 0;i < rho.pbasis;i++) sum[1] += rho_diff[i] * rho_diff[i];
    if(ct.AFM) 
    {
        for(int i = 0;i < rho.pbasis;i++) rho_diff.dw[i] -= rho.dw[i];
        for(int i = 0;i < rho.pbasis;i++) sum[0] += (vh_out[i] - vh[i]) * rho_diff.dw[i];
        for(int i = 0;i < rho.pbasis;i++) sum[1] += rho_diff.dw[i] * rho_diff.dw[i];
    }
    sum[0] = 0.5 * rho.vel() * sum[0];
    sum[1] = rho.vel() * sum[1];

    MPI_Allreduce(MPI_IN_PLACE, sum, 2, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
    MPI_Allreduce(MPI_IN_PLACE, sum, 2, MPI_DOUBLE, MPI_SUM, pct.spin_comm);
    MPI_Allreduce(MPI_IN_PLACE, sum, 2, MPI_DOUBLE, MPI_MAX, pct.img_comm);
    ct.scf_accuracy = sum[0];
    ct.dr2 = sum[1];

    // The Hartree term above only sees the total density, so a spin-polarized run can pass the
    // energy test while the moment is still relaxing. As in QE's rho_ddot, add the magnetization
    // residual e2*fpi/tpi**2 * omega/2 * sum_G |dm(G)|^2 = (1/2pi) * int |dm(r)|^2 dr (Hartree).
    // up/dw are this rank's spin and the opposite one, so both spin ranks get the same value and
    // it is not summed over spin_comm (the MAX only guarantees the same stop decision).
    ct.scf_accuracy_mag = 0.0;
    if(ct.nspin == 2)
    {
        double msum = 0.0;
        for(int i = 0;i < rho.pbasis;i++)
        {
            double dm = (new_rho.up[i] - rho.up[i]) - (new_rho.dw[i] - rho.dw[i]);
            msum += dm * dm;
        }
        msum = rho.vel() * msum / (2.0 * PI);
        MPI_Allreduce(MPI_IN_PLACE, &msum, 1, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
        MPI_Allreduce(MPI_IN_PLACE, &msum, 1, MPI_DOUBLE, MPI_MAX, pct.spin_comm);
        MPI_Allreduce(MPI_IN_PLACE, &msum, 1, MPI_DOUBLE, MPI_MAX, pct.img_comm);
        ct.scf_accuracy_mag = msum;
    }
    else if(ct.nspin == 4)
    {
        // Noncollinear: the magnetization is the vector (cx, cy, cz). Without this term the inner
        // loop stopped as soon as the charge was converged, with the magnetization still relaxing.
        double msum = 0.0;
        for(int i = 0;i < rho.pbasis;i++)
        {
            double dmx = new_rho.cx[i] - rho.cx[i];
            double dmy = new_rho.cy[i] - rho.cy[i];
            double dmz = new_rho.cz[i] - rho.cz[i];
            msum += dmx*dmx + dmy*dmy + dmz*dmz;
        }
        msum = rho.vel() * msum / (2.0 * PI);
        MPI_Allreduce(MPI_IN_PLACE, &msum, 1, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
        MPI_Allreduce(MPI_IN_PLACE, &msum, 1, MPI_DOUBLE, MPI_MAX, pct.img_comm);
        ct.scf_accuracy_mag = msum;
    }

    // Compute variational energy correction term if any
    ct.scf_correction = EnergyCorrection(Kptr, rho.data(), new_rho.data(), vh.data(), vh_out.data());

    // Check if this convergence threshold has been reached
    if(!Verify ("freeze_occupied", true, Kptr[0]->ControlMap)) {
        // The energy change estimate fluctuates from step to step, and a single value that happens to
        // land close to zero used to end the loop early. Require energy_convergence_count consecutive
        // steps below the threshold (1 restores the old single-step test). The count restarts with each
        // SCF loop (scf_steps == 0), which includes every EXX inner loop.
        static int energy_below_count = 0;
        if (ct.scf_steps == 0) energy_below_count = 0;
        bool energy_below = ct.scf_steps && (fabs(ct.scf_accuracy) + ct.scf_accuracy_mag < ct.adaptive_thr_energy);
        // Exact exchange inner loops: the energy estimate alone can end a loop with the potential still far
        // from converged (NiO64 ACE: late inner loops ended with RMS[dV] ~1e-5 against ~1e-7 for the others,
        // and the outer loop energy scattered by +-5e-7 Ha). The estimate is quadratic in the density change,
        // so also require RMS[dV] below gate * sqrt(threshold): loose early in the EXX run (threshold 1e-5:
        // 3e-3), tight on the plateau (1e-12: 1e-6). A gate on rms_convergence_criterion instead held the
        // deliberately loose early inner loops to max_scf_steps. Gate 1; RMG_EXX_INNER_RMS_GATE overrides it,
        // 0 turns it off.
        static const double rms_gate = [](){ const char *e = std::getenv("RMG_EXX_INNER_RMS_GATE");
                                             return e ? std::atof(e) : 1.0; }();
        if(energy_below && ct.xc_is_hybrid && Functional::is_exx_active() && rms_gate > 0.0 &&
           !(t[1] < rms_gate * std::sqrt(ct.adaptive_thr_energy))) energy_below = false;
        energy_below_count = energy_below ? energy_below_count + 1 : 0;
        if (energy_below_count >= std::max(1, ct.energy_convergence_count)) CONVERGED = true;
    }

    if( (CONVERGED || (ct.scf_steps == (ct.max_scf_steps-1))) )
    {
        // If the multigrid solver is selected the total energy calculation from
        // the loop above is not variational but the following block of code
        // will give us a variational energy.
        if ( (ct.kohn_sham_solver == MULTIGRID_SOLVER
                    && (ct.potential_acceleration_constant_step > 1.0e-5)) ||
                (ct.kohn_sham_solver == DAVIDSON_SOLVER) )

        {
            ct.scf_correction = 0.0;
            for (int idx = 0; idx < vtot.pbasis; idx++)
            {
                vtot[idx] = vxc[idx] + vh[idx] + vnuc[idx];
            }
            // Transfer vtot from the fine grid to the wavefunction grid
            GetVtotPsi (vtot_psi.data(), vtot.data(), Rmg_G->default_FG_RATIO);

            /*Generate the Dnm_I */
            get_ddd (vtot.data(), vxc.data(), true);

            // We save ct.potential_acceleration_constant_step and set it to zero
            // when we do the diagonalization since otherwise the energy is not variational
            double potential_acceleration_step = ct.potential_acceleration_constant_step;
            ct.potential_acceleration_constant_step = 0.0;
            for(int kpt = 0;kpt < ct.num_kpts_pe;kpt++)
            {
                Kptr[kpt]->BetaProjector->project(Kptr[kpt], Kptr[kpt]->newsint_local, 0, 
                        Kptr[kpt]->nstates*ct.noncoll_factor, 
                        Kptr[kpt]->nl_weight_gpu);
                if(ct.ldaU_mode != LDA_PLUS_U_NONE)
                {
                    LdaplusUxpsi(Kptr[kpt], 0, Kptr[kpt]->nstates, Kptr[kpt]->orbitalsint_local);
                }
                Kptr[kpt]->Subdiag(vtot_psi.data(), vxc_psi, ct.subdiag_driver, false);
                Kptr[kpt]->BetaProjector->project(Kptr[kpt], Kptr[kpt]->newsint_local, 0, 
                        Kptr[kpt]->nstates*ct.noncoll_factor, 
                        Kptr[kpt]->nl_weight_gpu);
                MPI_Barrier(pct.grid_comm);
            }

            if(ct.ldaU_mode != LDA_PLUS_U_NONE)
            {
                int pstride = Kptr[0]->ldaU->ldaU_m;
                int num_ldaU_ions = Kptr[0]->ldaU->num_ldaU_ions;
                int occ_size = ct.nspin * num_ldaU_ions * pstride * pstride;

                doubleC_4d_array old_ns_occ, new_ns_occ;
                new_ns_occ.resize(boost::extents[ct.nspin][num_ldaU_ions][Kptr[0]->ldaU->ldaU_m][Kptr[0]->ldaU->ldaU_m]);

                for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
                {
                    LdaplusUxpsi(Kptr[kpt], 0, Kptr[kpt]->nstates, Kptr[kpt]->orbitalsint_local);
                    Kptr[kpt]->ldaU->calc_ns_occ(Kptr[kpt]->orbitalsint_local, 0, Kptr[kpt]->nstates);
                    for(int idx = 0; idx< occ_size; idx++)
                    {
                        new_ns_occ.data()[idx] += Kptr[kpt]->ldaU->ns_occ.data()[idx];
                    }
                }

                MPI_Allreduce(MPI_IN_PLACE, (double *)new_ns_occ.data(), occ_size * 2, MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);

                Rmg_Symm->symm_nsocc(new_ns_occ.data(), pstride, Kptr[0]->ldaU->map_to_ldaU_ion, Kptr[0]->ldaU->ldaU_ion_index);
                if(ct.AFM)
                {
                    Rmg_Symm->nsocc_AFM(new_ns_occ, Kptr[0]->ldaU->ldaU_m, Kptr[0]->ldaU->map_to_ldaU_ion, Kptr[0]->ldaU->ldaU_ion_index);
                }


                // for spin-polarized case, only the first spin on the pe are symmetrized so communicate to opposite spin
                if(ct.nspin == 2 && !ct.AFM)
                {
                    MPI_Status status;
                    int len = 2 * Kptr[0]->ldaU->num_ldaU_ions * pstride * pstride;
                    double *sendbuf = (double *)new_ns_occ.data();
                    double *recvbuf = sendbuf + len;
                    MPI_Sendrecv(sendbuf, len, MPI_DOUBLE, (pct.spinpe+1)%2, pct.gridpe,
                            recvbuf, len, MPI_DOUBLE, (pct.spinpe+1)%2, pct.gridpe, pct.spin_comm, &status);

                }


                for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
                {
                    Kptr[kpt]->ldaU->ns_occ = new_ns_occ;
                    Kptr[kpt]->ldaU->calc_energy();
                }
                if(ct.verbose) Kptr[0]->ldaU->write_ldaU();
            }

            if (ct.nspin == 2) GetOppositeEigvals (Kptr);
            GetTe (rho, rhocore, rhoc, vh, vxc, Kptr, !ct.scf_steps);
            ct.potential_acceleration_constant_step = potential_acceleration_step;
        }

        // Evaluate XC energy and potential from the output density
        // for the force correction
        RT1 = new RmgTimer("2-Scf steps: exchange/correlation");
        vxc_in = vxc;
        new_rho.get_oppo();
        compute_vxc(new_rho, rhocore, ct.XC, ct.vtxc, vxc, ct.nspin );
        delete RT1;

    }


    /*Takes care of mixing and checks whether the charge density is negative*/
    RT1 = new RmgTimer("2-Scf steps: MixRho");
    MixRho(new_rho.data(), rho.data(), rhocore.data(), vh.data(), vh_out.data(), rhoc.data(), Kptr[0]->ControlMap, false);
    if(ct.nspin == 4 && ct.noncoll_nonmagnetic)
        for(size_t ix = (size_t)rho.pbasis;ix < 4*(size_t)rho.pbasis;ix++) rho.data()[ix] = 0.0;
    else if(ct.nspin == 4 && ct.noncoll_fixed_axis)
    {
        // Collinear mode: keep only the component of m along the axis.
        double *mx = rho.data() + rho.pbasis, *my = rho.data() + 2*rho.pbasis, *mz = rho.data() + 3*rho.pbasis;
        const double *u = ct.noncoll_axis;
        for(size_t ix = 0;ix < (size_t)rho.pbasis;ix++)
        {
            double mp = mx[ix]*u[0] + my[ix]*u[1] + mz[ix]*u[2];
            mx[ix] = mp*u[0]; my[ix] = mp*u[1]; mz[ix] = mp*u[2];
        }
    }

    delete RT1;

    rho.get_oppo();


    /* Make sure we see output, e.g. so we can shut down errant runs */
    fflush( ct.logfile );
    // fsync only with flush_output. It waits until the log is committed to storage, and on a busy
    // parallel file system that took ~0.9 s per SCF step on rank 0, with every other rank waiting at
    // the next collective (Frontier/Orion: NiO64 and diamond64 steps held at ~1.0 s instead of 0.1-0.4 s).
    // The fflush above is enough for the log to be readable while the run goes on.
#if !(__CYGWIN__ || __MINGW64__ || _WIN32 || _WIN64)
    if(ct.flush_output) fsync( fileno(ct.logfile) );
#endif

    /* release memory */
    if(ct.noncoll) delete [] vxc_psi;

    if(Verify ("freeze_occupied", true, Kptr[0]->ControlMap)) {

        if(ct.scf_steps && (max_unocc_res < ct.gw_threshold)) {
            rmg::printlog("\nGW: convergence criteria of %10.5e has been met.\n", ct.gw_threshold);
            rmg::printlog("GW:  Highest occupied orbital index              = %d\n", Kptr[0]->highest_occupied);
            //            rmg::printlog("GW:  Highest unoccupied orbital meeting criteria = %d\n", Kptr[0]->max_unocc_res_index);

            CONVERGED = true;
        }

    }

    vh = vh_out;
    if(ct.verbose) {
        printf("PE: %d  done scf \n", pct.gridpe);
        if(ct.flush_output) fflush(NULL);
    }
    return CONVERGED;
}                               /* end scf */

