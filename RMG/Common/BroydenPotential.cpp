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
#include "blas.h"
#include "rmg_reduce.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <mpi.h>
#include <boost/circular_buffer.hpp>



#define MAX_BROYDEN_ITER 12

// Collinear spin: the magnetization residual enters the Broyden metric (see below). Each spin group holds
// only its own density, so the residual of the other spin is fetched from the partner rank, as in
// get_rho_oppo. RMG_BROYDEN_MAG=0 restores the charge-only metric.
static bool BroydenMagMetric(void)
{
    static const bool on = [](){ const char *e = std::getenv("RMG_BROYDEN_MAG"); return !(e && std::atoi(e) == 0); }();
    return on && ct.nspin == 2 && !ct.AFM;
}

static void BroydenSpinPartner(double *mine, double *theirs, int n)
{
    MPI_Status status;
    int tag = pct.kpsub_rank * pct.grid_npes + pct.gridpe;
    int send_tag = pct.spinpe * pct.pe_kpoint * pct.grid_npes + tag;
    int recv_tag = (pct.spinpe+1)%2 * pct.pe_kpoint * pct.grid_npes + tag;
    MPI_Sendrecv(mine, n, MPI_DOUBLE, (pct.spinpe+1)%2, send_tag,
                 theirs, n, MPI_DOUBLE, (pct.spinpe+1)%2, recv_tag, pct.spin_comm, &status);
}

void BroydenPotential(double *rho, double *new_rho, double *rhoc, double *vh_in, double *vh_out, int max_iter, bool reset)
{

   static boost::circular_buffer<std::vector<double>> dr_out(MAX_BROYDEN_ITER);
   static boost::circular_buffer<std::vector<double>> dr_in(MAX_BROYDEN_ITER);
   static boost::circular_buffer<std::vector<double>> dvh(MAX_BROYDEN_ITER);
   // Magnetization part of the residual differences: own spin minus the other spin. The sign is opposite
   // on the two spin groups, which cancels in every product below, so both compute the same values.
   static boost::circular_buffer<std::vector<double>> dm_out(MAX_BROYDEN_ITER);
   const bool magmetric = BroydenMagMetric();
   static double rcond;
   double betamix[MAX_BROYDEN_ITER][MAX_BROYDEN_ITER];
   double workmix[MAX_BROYDEN_ITER][MAX_BROYDEN_ITER];
   int pbasis = Rmg_G->get_P0_BASIS(Rmg_G->default_FG_RATIO);
   int pbasis_noncoll = pbasis * ct.noncoll_factor * ct.noncoll_factor;
   int ld_betamix = MAX_BROYDEN_ITER;

   // Check if this is a reset request
   if(reset) {
       // Clear any old allocations
       dr_out.clear();
       dr_in.clear();
       dvh.clear();
       dm_out.clear();
       return;
   }


   // Set up arrays and get delta rho
   std::vector<double> rhout(pbasis_noncoll);
   std::vector<double> rhoin(pbasis_noncoll);

#pragma omp parallel for schedule(static)
   for(int i = 0;i < pbasis_noncoll;i++)
   {
       rhoin[i] = rho[i];
       rhout[i] = new_rho[i] - rhoin[i];
   }

   // Current magnetization residual, own spin minus the other spin.
   std::vector<double> mout;
   if(magmetric)
   {
       mout.resize(pbasis);
       std::vector<double> other(pbasis);
       BroydenSpinPartner(rhout.data(), other.data(), pbasis);
       for(int i = 0;i < pbasis;i++) mout[i] = rhout[i] - other[i];
   }
   if(!magmetric) dm_out.clear();

   // Check if it's time to remove old entries
   if(dr_out.size() == (size_t)max_iter) {
       dr_out.pop_front();
       dr_in.pop_front();
       dvh.pop_front();
       if(magmetric && dm_out.size()) dm_out.pop_front();
   }


   if(dr_out.size() > 0) {
       double *a = dr_out[dr_out.size() - 1].data(), *b = dr_in[dr_out.size() - 1].data();
       double *c = dvh[dr_out.size() - 1].data();
#pragma omp parallel for schedule(static)
       for(int i = 0;i < pbasis_noncoll;i++) { a[i] -= rhout[i]; b[i] -= rhoin[i]; }
#pragma omp parallel for schedule(static)
       for(int i = 0;i < pbasis;i++) c[i] -= (vh_out[i] - vh_in[i]);
       if(magmetric && dm_out.size() == dr_out.size())
       {
           double *d = dm_out[dm_out.size() - 1].data();
           for(int i = 0;i < pbasis;i++) d[i] -= mout[i];
       }
   }

   int iter_used = dr_out.size();

   // Create new entries
   std::vector<double> dr_out1(pbasis_noncoll);
   for(int i = 0;i < pbasis_noncoll;i++) dr_out1[i] = rhout[i];
   dr_out.push_back(dr_out1);

   std::vector<double> dr1(pbasis_noncoll);
   for(int i = 0;i < pbasis_noncoll;i++) dr1[i] = rhoin[i];
   dr_in.push_back(dr1);

   std::vector<double> dvh1(pbasis);
#pragma omp parallel for schedule(static)
   for(int i = 0;i < pbasis;i++) dvh1[i] = vh_out[i] - vh_in[i];
   dvh.push_back(dvh1);

   if(magmetric)
   {
       // A history without matching magnetization entries (first steps after switching it on) restarts.
       if(dm_out.size() + 1 != dr_out.size())
       {
           while(dr_out.size() > 1) { dr_out.pop_front(); dr_in.pop_front(); dvh.pop_front(); }
           dm_out.clear();
           iter_used = 0;
       }
       dm_out.push_back(mout);
   }

BroydenRestart:
   if(iter_used > 0) {

       // betamix[j][i] = <dr_out[i], dvh[j]>. The (i, j) pairs are spread over the OpenMP threads and
       // each dot product keeps the serial order over the grid, so the result does not depend on the
       // thread count and is identical to the serial loop.
       {
           // Only the charge enters the metric. For a collinear spin run each spin group holds its own
           // density and the sum over spin_comm gives the total charge. For a noncollinear run the first
           // component (c0) is the total charge; the magnetization components (mx, my, mz) do not produce a
           // Hartree potential and must not be dotted with dvh. Including them gave a wrong Broyden matrix
           // whenever the magnetization changed, which made the size of the moment oscillate.
           const int npair = iter_used * iter_used;
#pragma omp parallel for schedule(dynamic)
           for(int ij = 0;ij < npair;ij++)
           {
               const int i = ij / iter_used, j = ij % iter_used;
               const double *x = dr_out[i].data(), *y = dvh[j].data();
               double t = 0.0;
               for(int k = 0;k < pbasis;k++) t += x[k] * y[k];
               betamix[j][i] = t;
           }
       }

       MPI_Allreduce(MPI_IN_PLACE, betamix, MAX_BROYDEN_ITER*MAX_BROYDEN_ITER, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
       MPI_Allreduce(MPI_IN_PLACE, betamix, MAX_BROYDEN_ITER*MAX_BROYDEN_ITER, MPI_DOUBLE, MPI_SUM, pct.spin_comm);

       // Collinear spin: add the magnetization metric, the term scf_accuracy_mag uses. scf_accuracy is
       // 0.5*int drho dV_H + (1/2pi)*int |dm|^2; the metric above is int drho dV_H, so the matching
       // magnetization term is (1/pi)*int dm_i dm_j (the grid sums here omit the volume element on both).
       // Both spin groups hold the same products, so this part is summed over the grid only. Without it
       // the history solve ignored the magnetization residual, which in NiO64 is 5-10x the charge
       // residual (QE's rho_ddot has the same term).
       if(magmetric)
       {
           double magmix[MAX_BROYDEN_ITER][MAX_BROYDEN_ITER] = {};
           const int npair = iter_used * iter_used;
#pragma omp parallel for schedule(dynamic)
           for(int ij = 0;ij < npair;ij++)
           {
               const int i = ij / iter_used, j = ij % iter_used;
               const double *x = dm_out[i].data(), *y = dm_out[j].data();
               double t = 0.0;
               for(int k = 0;k < pbasis;k++) t += x[k] * y[k];
               magmix[j][i] = t / PI;
           }
           MPI_Allreduce(MPI_IN_PLACE, magmix, MAX_BROYDEN_ITER*MAX_BROYDEN_ITER, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
           for(int i = 0;i < iter_used;i++)
               for(int j = 0;j < iter_used;j++) betamix[j][i] += magmix[j][i];
       }

       for(int i = 0;i < iter_used;i++) {
           for(int j = 0;j < iter_used;j++) {
               workmix[i][j] = betamix[i][j];
           }
       }

       double work[MAX_BROYDEN_ITER*MAX_BROYDEN_ITER];
       int ipiv[MAX_BROYDEN_ITER*MAX_BROYDEN_ITER];
       int lwork = MAX_BROYDEN_ITER*MAX_BROYDEN_ITER;
       int info = 0;
       double anorm;

       // Check the condition number in the 1 norm and if it gets too large
       // remove the oldest entry.
       anorm = dlange("1", &iter_used, &iter_used, &workmix[0][0], &ld_betamix, work);
       dgetrf(&iter_used, &iter_used, &workmix[0][0], &ld_betamix, ipiv,  &info );
       if(info)
           throw RmgFatalException() << "dgetrf failed " << " in " << __FILE__ << " at line " << __LINE__ << "\n";
       dgecon("1", &iter_used, &workmix[0][0], &ld_betamix, &anorm, &rcond, work, ipiv, &info);
       rcond = 1.0/(rcond + 1.0e-12);
       // Every rank factors the same reduced matrix, but a threaded LAPACK/BLAS need not give bitwise
       // identical results on every node, and near the end of an SCF the matrix is nearly singular. A rank
       // that dropped a different number of history entries, or used a slightly different inverse, would
       // mix its part of the density differently from its neighbours. Take the decision and the inverse
       // from rank 0 of the grid (and of the spin pair). RMG_BROYDEN_BCAST=0 turns this off.
       static const bool broyden_bcast = [](){ const char *e = std::getenv("RMG_BROYDEN_BCAST");
                                               return !(e && std::atoi(e) == 0); }();
       if(broyden_bcast)
       {
           MPI_Bcast(&rcond, 1, MPI_DOUBLE, 0, pct.grid_comm);
           MPI_Bcast(&rcond, 1, MPI_DOUBLE, 0, pct.spin_comm);
       }
       if(std::abs(rcond) > 1.0e6)
       {
           if(ct.verbose && pct.gridpe==0)
               printf("\nBroyden condition number = %10.4e. Restarting.\n",rcond);
           dr_out.pop_front();
           dr_in.pop_front();
           dvh.pop_front();
           if(magmetric) dm_out.pop_front();
           iter_used--;
           if(iter_used == 0)
           {
               throw RmgFatalException() << "Programming error. " << " in " 
                     << __FILE__ << " at line " << __LINE__ << "\n";
           }
           goto BroydenRestart;
       }



       dgetrf(&iter_used, &iter_used, &betamix[0][0], &ld_betamix, ipiv,  &info );
       if(info)
           throw RmgFatalException() << "dgetrf failed " << " in " << __FILE__ << " at line " << __LINE__ << "\n";

       dgetri(&iter_used, &betamix[0][0], &ld_betamix, ipiv, work, &lwork, &info );
       if(info)
           throw RmgFatalException() << "dgetri failed " << " in " << __FILE__ << " at line " << __LINE__ << "\n";
       if(broyden_bcast)
       {
           MPI_Bcast(&betamix[0][0], MAX_BROYDEN_ITER*MAX_BROYDEN_ITER, MPI_DOUBLE, 0, pct.grid_comm);
           MPI_Bcast(&betamix[0][0], MAX_BROYDEN_ITER*MAX_BROYDEN_ITER, MPI_DOUBLE, 0, pct.spin_comm);
       }


       // work[i] = <dvh[i], rhout>, one serial dot product per thread as in the serial loop.
#pragma omp parallel for schedule(dynamic)
       for(int i = 0;i < iter_used;i++) {
           const double *v = dvh[i].data();
           double t = 0.0;
           // Charge component only, as for betamix above.
           for(int k = 0;k < pbasis;k++) t += v[k] * rhout[k];
           work[i] = t;
       }
       for(int i = 0;i < iter_used;i++) {
           MPI_Allreduce(MPI_IN_PLACE, &work[i], 1, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
           MPI_Allreduce(MPI_IN_PLACE, &work[i], 1, MPI_DOUBLE, MPI_SUM, pct.spin_comm);
       }
       if(magmetric)
       {
           double wm[MAX_BROYDEN_ITER] = {};
           for(int i = 0;i < iter_used;i++)
           {
               const double *d = dm_out[i].data();
               double t = 0.0;
               for(int k = 0;k < pbasis;k++) t += d[k] * mout[k];
               wm[i] = t / PI;
           }
           MPI_Allreduce(MPI_IN_PLACE, wm, MAX_BROYDEN_ITER, MPI_DOUBLE, MPI_SUM, pct.grid_comm);
           for(int i = 0;i < iter_used;i++) work[i] += wm[i];
       }

       for(int i = 0;i < iter_used;i++) {

           double gamma = 0.0;
           for(int j=0;j < iter_used;j++) gamma += work[j] * betamix[i][j];

           const double *a = dr_out[i].data(), *b = dr_in[i].data();
#pragma omp parallel for schedule(static)
           for(int k=0;k < pbasis_noncoll;k++)
           {
               rhout[k] -= gamma * a[k];
               rhoin[k] -= gamma * b[k];
           }

       }

   }

   // New density. This is the place to do things with screening and frequency based mixing
   if(ct.drho_precond) Precond_drho(rhout.data());
#pragma omp parallel for schedule(static)
   for(int k=0;k < pbasis_noncoll;k++)
   {
       rhoin[k] =  rhoin[k] + ct.mix*rhout[k];
       rho[k] = rhoin[k];
   }


}


