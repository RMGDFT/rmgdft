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

/****f* QMD-MGDFT/get_te.c *****
 * NAME
 *   Ab initio real space code with multigrid acceleration
 *   Quantum molecular dynamics package.
 *   Version: 2.1.5
 * COPYRIGHT
 *   Copyright (C) 1995  Emil Briggs
 *   Copyright (C) 1998  Emil Briggs, Charles Brabec, Mark Wensell, 
 *                       Dan Sullivan, Chris Rapcewicz, Jerzy Bernholc
 *   Copyright (C) 2001  Emil Briggs, Wenchang Lu,
 *                       Marco Buongiorno Nardelli,Charles Brabec, 
 *                       Mark Wensell,Dan Sullivan, Chris Rapcewicz,
 *                       Jerzy Bernholc
 * FUNCTION
 *   void get_te(double *rho, double *rhocore, double *rhoc, double *vh, double *vxc,
 *               STATE *states)
 *   Gets total energy of the system. Stores result in control structure.
 * INPUTS
 *   rho:  total charge density in spin-pairwised calculation; while in spin 
 *         polarized calculation, it's the processor's own spin charge density
 *   rho_oppo: the charge density for the opposite spin      
 *   rhocore: charge density of core electrons, only useful when we 
 *            include non-linear core correction for pseudopotential.
 *   rhoc:    compensating charge density
 *   vh:  Hartree potential
 *   vxc: exchange-correlation potential for the processor's own spin
 *   states: point to orbital structure
 * OUTPUT
 *   total energy is printed out
 * PARENTS
 *   cdfastrlx.c fastrlx.c moldyn.c quench.c
 * CHILDREN
 *   get_xc.c
 * SOURCE
 */



#include <complex>
#include "const.h"
#include "params.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "rmg_error.h"
#include "State.h"
#include "Kpoint.h"
#include "Functional.h"
#include "rmg_reduce.h"
#include "transition.h"
#include "rmg_sum_all.h"
#include "RmgParallelFft.h"


double  vdw_d2_energy(Lattice &, std::vector<ION> &);
template void GetTe (spinobj<double> &, fgobj<double> &, fgobj<double> &, fgobj<double> &, spinobj<double> &, Kpoint<double> ** Kptr , int);
template void GetTe (spinobj<double> &, fgobj<double> &, fgobj<double> &, fgobj<double> &, spinobj<double> &, Kpoint<std::complex<double>> ** Kptr , int);


template <typename KpointType>
void GetTe (spinobj<double> &rho, fgobj<double> &rhocore, fgobj<double> &rhoc, fgobj<double> &vh_in, spinobj<double> &vxc_in, Kpoint<KpointType> ** Kptr , int ii_flag)

{
    int state, kpt, idx, P0_BASIS;
    double vel, cvel, ES_pa = 0.0;
    bool potential_acceleration = (ct.potential_acceleration_constant_step > 0.0);
    if(ct.kohn_sham_solver == DAVIDSON_SOLVER) potential_acceleration = false;
    Kpoint<KpointType> *kptr;
 
    int fpbasis = rho.pbasis;
    P0_BASIS = get_P0_BASIS();

    fgobj<double> vh = vh_in;
    spinobj<double> vxc = vxc_in;

    vel = get_vel_f();
    cvel = get_vel();

    /* Loop over states and get sum of the eigenvalues and any LDA+U corrections */
    double eigsum = 0.0;
    double ldaU_E = 0.0;
    double ldaU_H = 0.0;

    double vnuc_correction = 0.0;
    double vxc_correction = 0.0;
    double vh_correction = 0.0;
    int nspin = 1;
    if(ct.nspin == 2 && !ct.AFM) nspin = 2;
    for (idx = 0; idx < nspin; idx++)
    {
        for (kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {

            kptr = Kptr[kpt];
            double t1 = 0.0;
            double t2 = 0.0;
            double t3 = 0.0;
            double t4 = 0.0;
            for (state = 0; state < ct.num_states; state++)
            {

                t1 += (kptr->Kstates[state].occupation[idx] *
                        kptr->Kstates[state].eig[idx]);
                t2 += (kptr->Kstates[state].occupation[idx] *
                        kptr->Kstates[state].vnuc_correction);
                t3 += (kptr->Kstates[state].occupation[idx] *
                        kptr->Kstates[state].vxc_correction);
                t4 += (kptr->Kstates[state].occupation[idx] *
                        kptr->Kstates[state].vh_correction);

            }
            eigsum += t1 * kptr->kp.kweight;
            vnuc_correction += t2 * kptr->kp.kweight;
            vxc_correction += t3 * kptr->kp.kweight;
            vh_correction += t4 * kptr->kp.kweight;
        }
    }

    eigsum = rmg::sum_all(eigsum, pct.kpsub_comm);
    vnuc_correction = rmg::sum_all(vnuc_correction, pct.kpsub_comm);
    vxc_correction = rmg::sum_all(vxc_correction, pct.kpsub_comm);
    vh_correction = 0.5*rmg::sum_all(vh_correction, pct.kpsub_comm);

    if(ct.AFM) eigsum *= 2.0;

    if((ct.ldaU_mode != LDA_PLUS_U_NONE) && (ct.num_ldaU_ions > 0))
    {
        ldaU_E = Kptr[0]->ldaU->Ecorrect;
        ldaU_H = Kptr[0]->ldaU->Ehub;
    }

    /* Evaluate electrostatic energy correction terms */
    ct.ES = 0.0;
    if (ct.nspin==2)
    {
        /* Add the compensating charge to total charge to calculation electrostatic energy */    
        for (idx = 0; idx < fpbasis; idx++)
            ct.ES += (rho.up[idx] + rho.dw[idx] + rhoc[idx]) * vh[idx];

    }
    else 
    {
        for (idx = 0; idx < fpbasis; idx++)
            ct.ES += (rho[idx] + rhoc[idx]) * vh[idx];
    }
    ct.ES = 0.5 * vel * rmg::sum_all(ct.ES, pct.grid_comm);

    if(potential_acceleration)
    {
        fgobj<double> &vnuc = *(Kptr[0]->vnuc);
        double *vf_tmp = new double[fpbasis]();
        double *vc_tmp = new double[P0_BASIS]();

        for(int ix = 0;ix < fpbasis;ix++) vf_tmp[ix] = vxc[ix] + vnuc[ix] + vh[ix];
        GetVtotPsi (vc_tmp, vf_tmp, Rmg_G->default_FG_RATIO);
        for (kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            kptr = Kptr[kpt];
            int my_pe_x, my_pe_y, my_pe_z;
            kptr->G->pe2xyz(pct.gridpe, &my_pe_x, &my_pe_y, &my_pe_z);
            int my_pe_offset = my_pe_x % pct.coalesce_factor;

            for (int is = 0; is < ct.num_states; is++)
            {
                int offset = (is / ct.dvh_skip) * kptr->pbasis;
                double *veff = &kptr->dvh[offset*pct.coalesce_factor + my_pe_offset*kptr->pbasis];
                KpointType *psi = kptr->Kstates[is].psi;
                for(int ix = 0;ix < kptr->pbasis;ix++)
                {
                    ES_pa += std::real(psi[ix] * std::conj(psi[ix])) * kptr->kp.kweight *
                             kptr->Kstates[is].occupation[0] * (veff[ix] - vc_tmp[ix]);
                }
            }

        }
        delete [] vc_tmp;
        delete [] vf_tmp;
        ES_pa = 0.5 * cvel * rmg::sum_all(ES_pa, pct.grid_comm);
        ES_pa = rmg::sum_all(ES_pa, pct.spin_comm);
        ES_pa = rmg::sum_all(ES_pa, pct.kpsub_comm);

    }

    ct.ES += ES_pa;

    double mag = 0.0;    
    double absmag = 0.0;
    double mvec[3] = {0.0, 0.0, 0.0};   // noncollinear total magnetization vector
    double xcstate = 0.0;

    if (ct.nspin == 2)
    {
        for (idx = 0; idx < fpbasis; idx++)
        {
            xcstate += rho.up[idx]*vxc.up[idx] + rho.dw[idx]*vxc.dw[idx];
            mag += ( rho.up[idx] - rho.dw[idx] );       /* calculate the magnetization */
            absmag += fabs(rho.up[idx] - rho.dw[idx]);
        }
        mag = vel * rmg::sum_all(mag, pct.grid_comm);
        absmag = vel * rmg::sum_all(absmag, pct.grid_comm);
    }
    else if(ct.nspin == 4)
    {
        for(int is = 0; is < 4; is++)
            for (idx = 0; idx < fpbasis; idx++)
                xcstate += rho[idx + is* fpbasis] * vxc_in[idx + is*fpbasis];

        // Total magnetization vector and absolute magnetization |m| integrated over the cell.
        for (idx = 0; idx < fpbasis; idx++)
        {
            double mx = rho[idx + fpbasis];
            double my = rho[idx + 2*fpbasis];
            double mz = rho[idx + 3*fpbasis];
            mvec[0] += mx;
            mvec[1] += my;
            mvec[2] += mz;
            absmag += std::sqrt(mx*mx + my*my + mz*mz);
        }
        for(int i = 0; i < 3; i++) mvec[i] = vel * rmg::sum_all(mvec[i], pct.grid_comm);
        mag = std::sqrt(mvec[0]*mvec[0] + mvec[1]*mvec[1] + mvec[2]*mvec[2]);
        absmag = vel * rmg::sum_all(absmag, pct.grid_comm);
    }
    else
    {
        //for (idx = 0; idx < fpbasis; idx++) xcstate += rho[idx] * vxc_in[idx];
        for (idx = 0; idx < fpbasis; idx++) xcstate += rho[idx] * vxc[idx];
        //for (idx = 0; idx < fpbasis; idx++) xcstate += rhovxc[idx] * vxc[idx];
    }

    /*XC potential energy */
    xcstate = vel * rmg::sum_all(xcstate, pct.grid_comm);

    Functional F (*Rmg_G, Rmg_L, *Rmg_T, ct.is_gamma);
    if(ct.xc_is_meta)
    {
        double emeta = 0.0;
        for (kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            kptr = Kptr[kpt];
            double t1 = 0.0;
            for (int is = 0; is < ct.num_states; is++)
            { 
                t1 += kptr->Kstates[is].occupation[0] * kptr->Kstates[is].e_meta_xc;
            }
            t1 = get_vel() * rmg::sum_all(t1, pct.grid_comm);
            emeta += kptr->kp.kweight * t1;
        }
        emeta = rmg::sum_all(emeta, pct.spin_comm);
        emeta = rmg::sum_all(emeta, pct.kpsub_comm);
        xcstate += emeta;
    }

    if(ii_flag) {

        /* Evaluate total ion-ion energy */
        ct.II = IonIonEnergy_Ewald();
        ct.Evdw = 0.0;
        if(ct.force_vdw == NULL) ct.force_vdw = new double[3 * ct.num_ions];

        if(ct.vdw_corr == DFT_D2)
        {
            ct.Evdw = vdw_d2_energy(Rmg_L, Atoms);
        }

        if(ct.vdw_corr == DFT_D3)
        {
            RmgDftd3(&ct.Evdw, ct.force_vdw, ct.stress_vdw, ct.dftd3_version);
        }

    }

    ct.ES -= ct.ES_rhoc;

    /* Sum them all up */
    ct.ldaU_E = ldaU_E;
    ct.TOTAL = eigsum - ct.ES - xcstate + ct.XC + ct.II + ct.ldaU_E + ct.scf_correction + ct.Evdw;
    if(ct.use_energy_correction && ct.norm_conserving_pp)
    {
        if(!ct.noncoll) ct.TOTAL += vnuc_correction + vxc_correction + vh_correction;
    }

    if(ct.verbose && ct.use_energy_correction && ct.norm_conserving_pp && pct.gridpe==0)
    {
        printf("\nENERGY CORRECTIONS  %14.10f  %14.10f  %14.10f  %14.10f\n",
        vnuc_correction, vxc_correction, vh_correction,
        vnuc_correction + vxc_correction + vh_correction);
    }
    if(ct.xc_is_hybrid && Functional::is_exx_active()) ct.TOTAL -= ct.FOCK;
    // AFM case requires counting FOCK energy twice
    if(ct.xc_is_hybrid && Functional::is_exx_active() && ct.AFM) ct.TOTAL -= ct.FOCK;

    ct.xcstate = xcstate;
    /* Print contributions to total energies into output file */
    double efactor = ct.energy_output_conversion[ct.energy_output_units];
    const char *eunits = ct.energy_output_string[ct.energy_output_units].c_str();
    //rmg::printlog ("@@ SCF CORRECTION     = %15.6f %s\n", efactor*ct.scf_correction, eunits);
    rmg::printlog ("@@ EIGENVALUE SUM     = %15.6f %s\n", efactor*eigsum, eunits);
    rmg::printlog ("@@ ION_ION            = %15.6f %s\n", efactor*ct.II, eunits);
    rmg::printlog ("@@ ELECTROSTATIC      = %15.6f %s\n", -efactor*ct.ES, eunits);
    rmg::printlog ("@@ VXC                = %15.6f %s\n",  efactor*xcstate, eunits);
    rmg::printlog ("@@ EXC                = %15.6f %s\n", efactor*ct.XC, eunits);
    if(ct.vdw_corr)
        rmg::printlog ("@@ vdw_corr           = %15.6f %s\n", efactor*ct.Evdw, eunits);
    if(ct.xc_is_hybrid && Functional::is_exx_active())
        rmg::printlog ("@@ FOCK               = %15.6f %s\n", efactor*ct.FOCK, eunits);

    if((ct.ldaU_mode != LDA_PLUS_U_NONE) && (ct.num_ldaU_ions > 0))
        rmg::printlog ("@@ HUBBARD ENERGY     = %15.6f %s\n", efactor*ldaU_H, eunits);
    if(ct.BerryPhase)
    {
        ct.TOTAL += Rmg_BP->enthalpy_elec;
        rmg::printlog ("@@ Electric Enthalpy  = %15.6f %s\n", efactor*Rmg_BP->enthalpy_elec, eunits);
    }


    rmg::printlog ("@@ TOTAL ENERGY       = %15.6f %s\n", efactor*ct.TOTAL, eunits);
    if(ct.scf_steps != 0) {
        rmg::printlog ("@@ estimated error    =       %9.2e %s\n", efactor*ct.scf_accuracy, eunits);
    }
    else {
        rmg::printlog ("@@ estimated error    =   ****************\n");
    }

    if (ct.nspin == 4)
    {
        rmg::printlog ("@@ TOTAL MAGNETIZATION    = %12.8f %12.8f %12.8f Bohr mag/cell\n",
                       mvec[0], mvec[1], mvec[2]);
        rmg::printlog ("@@ ABSOLUTE MAGNETIZATION = %12.8f Bohr mag/cell\n", absmag );
    }
    else if (ct.spin_flag)
    {
        /* Print the total magetization and absolute magnetization into output file */
        rmg::printlog ("@@ TOTAL MAGNETIZATION    = %12.8f Bohr mag/cell\n", mag );
        rmg::printlog ("@@ ABSOLUTE MAGNETIZATION = %12.8f Bohr mag/cell\n", absmag );
    }

    //rmg::printlog("CHECK  %12.6f  %12.6f\n", xcstate, ct.vtxc);
}                               /* end get_te */
