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
#include <map>

#include "GaussianECP.h"

// From hae.f90
extern "C" void lschfb(int *nn, int *ll, int *ierr, double *ee, double *rr, double *vv, double *uu, double *up,
                       double *zz, int *mmax, int *mch, int *srel);
extern "C" void hamann_vout(int *mode, double *rho, double *rhoc, double *vo, double *vxc, double *zion,
                            double *eeel, double *eexc, double *rr, int *mmax, int *iexc);

// The ionic potential of each state may differ so semilocal and j-dependent potentials
// can be handled directly. Only the screening potential is mixed.
bool SolvePseudoAtom(std::vector<PseudoAtomState> &states, std::vector<double> &r, int iexc,
                     std::vector<double> &rho, double &etot)
{
    int mmax = r.size();
    double nelec = 0.0;
    for(auto &st : states) nelec += st.occ;

    std::vector<double> vin(mmax), vout(mmax), vxc(mmax), v(mmax), up(mmax), rhoc(mmax, 0.0);
    rho.resize(mmax);

    // Start from a partially screened potential so that all of the states are initially bound.
    for(int i = 0;i < mmax;i++) vin[i] = -(nelec - 1.0) * std::expm1(-r[i]) / r[i];

    // States with the same l and j are ordered by energy and a pseudo atom has no core states
    // so the number of radial nodes is just the count of preceding ones.
    std::vector<int> nn;
    std::map<std::pair<int, int>, int> count;
    for(auto &st : states)
    {
        int idx = count[std::make_pair(st.l, (int)std::lround(2.0*st.j))]++;
        nn.push_back(st.l + 1 + idx);
        st.energy = -0.5;
        st.u.assign(mmax, 0.0);
    }

    double zz = 0.0, eeel = 0.0, eexc = 0.0, eeig = 0.0;
    int srel = 0, mode = 0;
    bool converged = false;
    for(int it = 0;it < 500 && !converged;it++)
    {
        bool bound = true;
        std::fill(rho.begin(), rho.end(), 0.0);
        eeig = 0.0;
        for(size_t is = 0;is < states.size();is++)
        {
            PseudoAtomState &st = states[is];
            for(int i = 0;i < mmax;i++) v[i] = st.vion[i] + vin[i];
            int ierr = 0, mch = 0;
            double ee = st.energy;
            std::vector<double> u(mmax, 0.0);
            lschfb(&nn[is], &st.l, &ierr, &ee, r.data(), v.data(), u.data(), up.data(), &zz, &mmax, &mch, &srel);
            if(ierr == 0)
            {
                st.energy = ee;
                st.u = u;
            }
            else
            {
                // Keep the previous orbital. Normally this only happens in the first few iterations.
                bound = false;
            }
            eeig += st.occ * st.energy;
            for(int i = 0;i < mmax;i++) rho[i] += st.occ * (st.u[i]/r[i]) * (st.u[i]/r[i]);
        }

        // Hartree plus exchange-correlation. Here rho still includes a factor of 4*PI
        hamann_vout(&mode, rho.data(), rhoc.data(), vout.data(), vxc.data(), &nelec, &eeel, &eexc, r.data(), &mmax, &iexc);

        // A pseudo density can be extremely small near the origin where the log mesh is very fine and
        // the gradient corrections are then dominated by roundoff which prevents convergence. The
        // screening potential is flat in this region so take it to be constant.
        int ic = 0;
        while(r[ic] < 0.02) ic++;
        for(int i = 0;i < ic;i++) vout[i] = vout[ic];

        // Linear mixing is a little slower than the alternatives but is robust for all of the
        // elements and the radial solver is fast enough that it does not matter.
        double resid = 0.0;
        for(int i = 0;i < mmax;i++)
        {
            resid = std::max(resid, std::abs(r[i]*(vout[i] - vin[i])));
            vin[i] = 0.7*vin[i] + 0.3*vout[i];
        }
        converged = bound && resid < 1.0e-7;
    }

    etot = eeig + eexc - 0.5*eeel;
    for(int i = 0;i < mmax;i++) rho[i] /= 16.0*std::atan(1.0);
    return converged;
}
