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

#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <iterator>
#include <string>
#include <cfloat>
#include <climits>
#include <unordered_map>
#include <typeinfo>
#include "const.h"
#include "InputKey.h"
#include "common_prototypes.h"
#include "RmgParallelFft.h"
#include "RmgException.h"
#include "transition.h"
#include "rmg_sum_all.h"
#include "blas.h"
#include "rmg_reduce.h"
#include "Functional.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <mpi.h>
#include <boost/circular_buffer.hpp>



void mix_johnson(double *xm, double *fm, int NDIM, int ittot);



void MixRho (double * new_rho, double * rho, double *rhocore, double *vh_in, double *vh_out, double *rhoc, std::unordered_map<std::string, InputKey *>& ControlMap, bool reset)
{
    RmgTimer RT0("Mix rho");
    // A new ACE operator starts a new inner SCF problem: clear the Pulay/Broyden history first.
    if(ct.exx_ace_mix_reset && !reset)
    {
        ct.exx_ace_mix_reset = false;
        MixRho(new_rho, rho, rhocore, vh_in, vh_out, rhoc, ControlMap, true);
    }
    double t1, nspin = (ct.spin_flag + 1.0);
    int pbasis = Rmg_G->get_P0_BASIS(Rmg_G->default_FG_RATIO);

    int pbasis_noncoll = ct.noncoll_factor * ct.noncoll_factor * pbasis;

    if(Verify ("freeze_occupied", true, ControlMap)) return;

    /*Linear Mixing*/
    if (Verify("charge_mixing_type","Linear", ControlMap) || ct.charge_pulay_order == 1 || ((ct.scf_steps < ct.davidson_premg) && (ct.md_steps == 0) && (ct.runflag != RESTART )) || (ct.xc_is_hybrid && Functional::is_exx_active() && !ct.exx_ace_active))
    {
        if(reset) return;
        RmgTimer RT1("Mix rho: Linear");
        /* Scale old charge density first*/
        std::vector<double> drho;
        drho.resize(pbasis_noncoll);
        for(int ix = 0;ix < pbasis_noncoll;ix++) drho[ix] = new_rho[ix] - rho[ix];
        if(ct.drho_precond) Precond_drho(drho.data());
        t1 = ct.mix;
        int ione = 1;
        daxpy(&pbasis_noncoll, &t1, drho.data(), &ione, rho, &ione);

        rmg::printlog("Charge density mixing: Linear with a constant of %.2f \n", t1);
    }
    else if (Verify("charge_mixing_type","Pulay", ControlMap))
    {
        RmgTimer RT1("Mix rho: Pulay");
        if(reset && Pulay_rho) {
            delete Pulay_rho;
            Pulay_rho = NULL;
            return;
        }

        if(!Pulay_rho)
        {
            Pulay_rho = new PulayMixing(pbasis_noncoll, ct.charge_pulay_order, ct.charge_pulay_refresh,
                    ct.mix, ct.mix, pct.grid_comm);
            Pulay_rho->SetGspace(ct.drho_precond, ct.charge_pulay_Gspace, ct.drho_q0);

        }


        double mone = -1.0;
        int ione = 1;
        daxpy(&pbasis_noncoll, &mone, rho, &ione, new_rho, &ione);

        // rho_new store thr rho resudyke,
        if(ct.charge_pulay_Gspace) {
            Pulay_rho->Mixing_rhoG(rho, new_rho);
        }
        else {

            Pulay_rho->Mixing(rho, new_rho);
        }

        rmg::printlog("Charge density mixing: Pulay\n");

    }
    else if (Verify("charge_mixing_type","Broyden", ControlMap))
    {
        RmgTimer RT1("Mix rho: Broyden");
        BroydenPotential(rho, new_rho, rhoc, vh_in, vh_out, ct.charge_broyden_order, reset);
        if(reset) return;
        rmg::printlog("Charge density mixing: Broyden\n");
    }


    /*Find charge minimum */
    double min = ZERO;
    double min2 = ZERO;
    for (int idx = 0; idx < pbasis; idx++)
    {
        if (rho[idx] < min)
            min = rho[idx];

        /*Here we check charge density with rhocore added*/
        if ((rho[idx] + rhocore[idx] / nspin) < min2)
            min2 = rho[idx] + rhocore[idx] / nspin;
    }


    /*Find absolute minimum from all PEs */
    MPI_Allreduce (MPI_IN_PLACE, &min, 1, MPI_DOUBLE, MPI_MIN, pct.img_comm);
    MPI_Allreduce (MPI_IN_PLACE, &min2, 1, MPI_DOUBLE, MPI_MIN, pct.img_comm);

    ct.min_rho = min;

    if (min < ZERO)
    {
        rmg::printlog ("\n charge density is NEGATIVE after interpolation, minimum is %e\n", min);
        rmg::printlog (" minimum charge density with core charge added is %e\n", min2);
    }

}



/*
 *  The charge density mixing subroutine 
 *  The program is based on the mixing method by 
 *  D.D.Johnson, PRB38, 12807(1988). 
 *  
 *  Written by Wenchang Lu, Feb. 8, 2000 NCSU
 */

/*

   mix_johnson.c

 */

/*  w1, w0,wj, mixing parameters                 */
#define         w1            0.5
#define         w0            0.3
#define         wj            1.0
#define       maxiter         7

double *un=NULL;
double *df=NULL;
double *betakn=NULL;
double *dff=NULL;
double *xm1=NULL;
double *fm1=NULL;
double *aij=NULL;
double *aij2=NULL;

void mix_johnson(double *xm, double *fm, int NDIM, int ittot)
{


    if(!un) un = new double[NDIM * maxiter]();
    if(!df) df = new double[NDIM * maxiter]();
    if(!betakn) betakn = new double[maxiter * maxiter]();
    if(!dff) dff = new double[NDIM * maxiter]();
    if(!xm1) xm1 = new double[NDIM];
    if(!fm1) fm1 = new double[NDIM];
    if(!aij) aij = new double[maxiter*maxiter];
    if(!aij2) aij2 = new double[maxiter*maxiter];

    double fnorm, aaa, tem;
    int  iter, i, j, idx;


    iter = ittot % maxiter;

    if(iter == 0)
    {

        for(i = 0; i < NDIM; i++) {
            xm1[i] = xm[i];
            fm1[i] = fm[i]; 
            xm [i] += w1*fm[i];
        }   /* endfor */

    }
    else
    {
        fnorm = 0;
        for(i = 0; i < NDIM; i++) {
            fm1[i] = fm[i] - fm1[i];
            fnorm += fm1[i]*fm1[i];
        } /* endfor */
        idx = 1;

        MPI_Allreduce(&fnorm, &tem, idx, MPI_DOUBLE,
                MPI_SUM, MPI_COMM_WORLD);
        fnorm = tem;

        fnorm = sqrt(fnorm);

        for(i = 0; i < NDIM; i++) {
            dff[i + (iter-1) * NDIM] = fm1[i]/fnorm;
            un[i + (iter-1) * NDIM] = w1*dff[i + (iter-1) * NDIM] 
                + (xm[i] - xm1[i])/fnorm;

            xm1[i] = xm[i];
            fm1[i] = fm[i]; 
        }   /* endfor */

        /*
         * Calculate betakn   
         */

        if(iter == 1)
        {
            betakn[0] = 1.0/(w0*w0 + wj*wj);
        }
        else
        {

            for(i = 0; i < iter-1; i++){

                tem = 0;

                for(j = 0; j < NDIM; j++) {
                    tem += dff[j+i*NDIM]*dff[j+(iter-1)*NDIM];
                }   /* endfor  */    
                tem *= wj*wj;
                idx = 1;
                MPI_Allreduce(&tem, &aij[i], idx, MPI_DOUBLE,
                        MPI_SUM, MPI_COMM_WORLD);

            }   /* endfor */


            aaa =0.0;
            for(i = 0; i < iter-1; i++){

                tem = 0.0;
                for(j = 0; j < iter-1; j++) 
                    tem += betakn[i+ j*maxiter]*aij[j];
                aaa += aij[i]*tem;

            }  /* endfor  */

            betakn[iter-1 + (iter-1) *maxiter] = 1.0/(wj*wj-aaa);
            for(i = 0; i < iter-1; i++){

                aaa =0.0;
                for(j = 0; j < iter-1; j++) 
                    aaa += betakn[i+ j*maxiter]*aij[j]; 

                betakn[i + (iter-1) *maxiter] = -betakn[iter-1 + (iter-1) *maxiter]*aaa;
                betakn[iter-1 + i* maxiter] = betakn[i+(iter-1) *maxiter];

            }  /* endfor  */

            for(i = 0; i < iter-1; i++){
                for(j = 0; j < iter-1; j++)
                    betakn[i+ j* maxiter] += betakn[i+ (iter-1) *maxiter]
                        *betakn[iter-1+j*maxiter]/betakn[iter-1+ (iter-1) *maxiter];
            }  /* endfor */

        }

        /*
         * updating of betakn is finished
         */


        /*
         * Calculate the new charge density or vector "xm"
         */


        for(i = 0; i < iter; i++){
            tem = 0.0;
            for(j = 0; j < NDIM; j++) tem += dff[j+i*NDIM]*fm[j];
            idx = 1;
            MPI_Allreduce(&tem, &aij2[i], idx, MPI_DOUBLE,
                    MPI_SUM, MPI_COMM_WORLD);
        }  /* endfor */

        for(i = 0; i < iter; i++){
            tem = 0.0;
            for(j = 0; j <iter; j++) tem += betakn[i+j*maxiter]*aij2[j];
            aij[i] = tem;
        }  /* endfor */


        for(i = 0; i < NDIM; i++){
            aaa = 0.0;
            for(j = 0; j <iter; j++) aaa += un[i+j*NDIM]*aij[j];
            xm[i] += w1*fm[i] - aaa;
        }  /* endfor */

    }

}


// Function to automatically adjust mixing parameter
double AutoMix (void)
{
    static boost::circular_buffer<double> chist(20);
    static boost::circular_buffer<double> xvals(20);

    double ravg = 0.0;
    int l = 10;
    // The fit is over the steps of one SCF loop. The history used to carry over from one loop to the next:
    // in an EXX run every outer step starts a new inner loop with scf_steps from 0 again, so the fit mixed
    // the energy estimates of several inner loops against repeating step numbers. On an EXX plateau, where
    // consecutive short loops scatter by orders of magnitude, that can give spurious positive slopes, each
    // of which halves the mixing and resets the Pulay/Broyden history in mid loop. The fit now needs more
    // than l+1 steps of the current loop, so short inner loops never trigger it.
    if(ct.scf_steps == 0)
    {
        chist.clear();
        xvals.clear();
    }
    ravg = ct.scf_accuracy;
    // Below about 1e-10 the energy estimate is dominated by noise (an EXX plateau scatters between 1e-12 and
    // 1e-14) and a fit to its logarithm finds rising slopes in that noise: on NiO64 with ACE AutoMix halved the
    // mixing from 0.5 to 0.016 there, and the outer loop then stalled at energies 6e-7 Ha apart in two runs.
    // Such steps are not used (RMG_AUTOMIX_FLOOR changes the 1e-10; RMG_AUTOMIX=0 turns AutoMix off).
    static const double automix_floor = [](){ const char *e = std::getenv("RMG_AUTOMIX_FLOOR");
                                              return e ? std::atof(e) : 1.0e-10; }();
    static const bool automix_on = [](){ const char *e = std::getenv("RMG_AUTOMIX");
                                         return !(e && std::atoi(e) == 0); }();
    if(!automix_on) return ct.mix;
    if(ct.scf_steps >= 1 && std::fabs(ravg) < automix_floor) return ct.mix;
    if(ct.scf_steps >= 1)
    {
        chist.push_back(log(ravg));
        xvals.push_back((double)ct.scf_steps);
        if(ct.verbose && pct.gridpe == 0) printf("\nravg = %16.8e\n", log(ravg));
    }

    int j = chist.size();
    double newmix = ct.mix;
    if(j > (l+1) && ct.scf_steps > 1)
    {
        int order = 1;
        std::array<double, 4> coeffs;
        std::vector<double> cvals, yvals;
        for (auto it = xvals.begin(); it != xvals.end(); ++it) cvals.push_back(*it);
        for (auto it = chist.begin(); it != chist.end(); ++it) yvals.push_back(*it);
        SimplePolyFit(cvals.data(), yvals.data(), j, order, coeffs.data());

        if(ct.verbose && pct.gridpe == 0)
        {
            printf("\nj = %d  coeff = %8.4f   %8.4f\n", j, coeffs[0], coeffs[1]);
        }

        if(coeffs[1] > 0.0)
        {
            newmix = ct.mix/2.0;
            if(ct.mix > 0.02)
                rmg::printlog(" AutoMix: SCF energy estimate rising over the last %d steps, charge mixing %.4f -> %.4f "
                              "and mixing history reset\n", j, ct.mix, newmix);
            if(ct.verbose && pct.gridpe == 0)
            {
                printf("\nOldmix = %7.4f, Newmix = %7.4f", ct.mix, newmix);
            }
            chist.clear();
            xvals.clear();
        }

    }
    MPI_Bcast(&newmix, 1, MPI_DOUBLE, 0, pct.grid_comm);

    return newmix;
}
