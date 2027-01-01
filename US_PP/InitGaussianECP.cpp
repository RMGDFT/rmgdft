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

#include <algorithm>
#include <cmath>
#include <vector>

#include "transition.h"
#include "const.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "RmgException.h"
#include "GaussianECP.h"


// Generates separable projectors for a gaussian ecp that are accurate for the current wavefunction cutoff
void SPECIES::InitGaussianECP (Lattice &L)
{
    const double tpiba = 2.0 * PI / L.celldm[0];
    const double gmax = sqrt(coarse_pwaves->gcut) * tpiba;

    this->ecp_channels = this->ecp.Channels(this->is_spinorb);
    this->beta.clear();
    this->llbeta.clear();
    this->jjbeta.clear();
    this->nhtol.clear();
    this->nhtom.clear();
    this->indv.clear();
    this->nh_l2m.clear();
    this->nhtoj.clear();
    this->nbeta = 0;

    std::vector<double> dbeta;
    for(auto &c : this->ecp_channels)
    {
        // Eigenvector phases are arbitrary so all PEs must use the same set
        int dims[2] = {0, 0};
        if(pct.imgpe == 0)
        {
            c.Build(gmax, ct.ecp_projector_tolerance);
            dims[0] = c.size();
            dims[1] = c.node.size();
        }
        MPI_Bcast(dims, 2, MPI_INT, 0, pct.img_comm);
        c.D.resize(dims[0]);
        c.node.resize(dims[1]);
        c.w.resize(dims[0] * dims[1]);
        MPI_Bcast(c.D.data(), dims[0], MPI_DOUBLE, 0, pct.img_comm);
        MPI_Bcast(c.node.data(), dims[1], MPI_DOUBLE, 0, pct.img_comm);
        MPI_Bcast(c.w.data(), dims[0] * dims[1], MPI_DOUBLE, 0, pct.img_comm);

        if(c.size() == 0) continue;
        std::vector<double> f(c.size());
        size_t first = this->beta.size();
        for(int n = 0;n < c.size();n++)
        {
            this->beta.emplace_back(new double[this->rg_points]);
            this->llbeta.emplace_back(c.l);
            this->jjbeta.emplace_back(c.j);
            dbeta.emplace_back(c.D[n]);
        }
        for(int ir = 0;ir < this->rg_points;ir++)
        {
            c.BetaR(this->r[ir], f.data());
            for(int n = 0;n < c.size();n++) this->beta[first + n][ir] = f[n];
        }

        if(c.j > 0.0)
            rmg::printlog("%s ecp: l = %d  j = %3.1f  %d projectors\n", this->atomic_symbol, c.l, c.j, c.size());
        else
            rmg::printlog("%s ecp: l = %d  %d projectors\n", this->atomic_symbol, c.l, c.size());
    }
    this->nbeta = this->beta.size();

    if(!ct.spinorbit && !this->ecp.spinorbit.empty())
        rmg::printlog("NOTICE: %s ecp has spin-orbit terms that are not being used. Set spinorbit=\"true\" to include them.\n", this->atomic_symbol);
    if(ct.spinorbit && this->ecp.spinorbit.empty())
        rmg::printlog("NOTICE: %s ecp does not have spin-orbit terms so this species is scalar relativistic.\n", this->atomic_symbol);

    for(int ip = 0;ip < this->nbeta;ip++)
    {
        int l = this->llbeta[ip];
        for(int m = 0;m < 2*l + 1;m++)
        {
            this->nhtol.push_back(l);
            this->nhtom.push_back(m);
            this->indv.push_back(ip);
            this->nh_l2m.push_back(l*l + m);
            this->nhtoj.push_back(this->jjbeta[ip]);
        }
    }
    this->nh = this->nhtol.size();

    this->ddd0.resize(boost::extents[this->nh][this->nh]);
    this->qqq.resize(boost::extents[this->nh][this->nh]);
    for(int i = 0;i < this->nh;i++)
    {
        for(int j = 0;j < this->nh;j++)
        {
            // For spin-orbit different m are coupled later using fcoef_so
            bool nonzero = (this->indv[i] == this->indv[j]) && (this->is_spinorb || i == j);
            this->ddd0[i][j] = nonzero ? dbeta[this->indv[i]] : 0.0;
            this->qqq[i][j] = 0.0;
        }
    }

    ct.max_nl = std::max(ct.max_nl, this->nh);
}


// Loads the radial G-space arrays used by the rest of the code from the closed form expressions.
void SPECIES::InitGaussianECP_g (void)
{
    this->localpp_g[0] = this->ecp.VlocG0();
    for(int ig = 1;ig < RADIAL_GVECS;ig++) this->localpp_g[ig] = this->ecp.VlocG(gvec[ig], &this->der_localpp_g[ig]);

    int first = 0;
    for(auto &c : this->ecp_channels)
    {
        std::vector<double> f(c.size());
        for(int dl = -1;dl <= 1;dl++)
        {
            if(c.l + dl < 0) continue;
            for(int ig = 0;ig < RADIAL_GVECS;ig++)
            {
                c.BetaG(gvec[ig], dl, f.data());
                for(int n = 0;n < c.size();n++)
                {
                    if(dl == 0) this->beta_g[first + n][ig] = f[n];
                    else this->rbeta_g[first + n][c.l + dl][ig] = f[n];
                }
            }
        }
        first += c.size();
    }
}
