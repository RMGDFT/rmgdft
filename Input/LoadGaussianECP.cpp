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
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <boost/algorithm/string.hpp>

#include "const.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "MapElements.h"
#include "RmgException.h"
#include "transition.h"
#include "GaussianECP.h"
#include "InternalPseudo.h"


// Loads a gaussian semilocal pseudopotential (ccECP) in NWChem format, either from a file or from
// the internal set. These only contain
// the parametrized potential. Atomic orbitals and the atomic density are generated from a self
// consistent pseudo atom calculation and projectors are set up later in InitGaussianECP since the
// number that are required depends on the wavefunction cutoff.
void LoadGaussianECP(SPECIES *sp)
{
    std::string Msg, contents;
    int length = 0;

    const bool internal = (sp->pseudo_filename == std::string("./@Internal")) || (sp->pseudo_filename.length() == 0);
    std::string source = sp->pseudo_filename;
    if(internal)
    {
#if INTERNAL_PP
        const bool soft = (ct.internal_pseudo_type == INTERNAL_CCECP_SOFT);
        const bool has_soft = HasInternalPseudo_ccecp_soft(sp->atomic_symbol);
        source = std::string("internal ") + ((soft && has_soft) ? "ccECP-soft" : "ccECP") + " for " + sp->atomic_symbol;
        contents = GetInternalPseudo_ccecp(sp->atomic_symbol, soft);
        if(contents.empty())
            throw RmgFatalException() << "There is no internal ccECP for " << sp->atomic_symbol
                                      << ". Specify a pseudopotential file for it or use a different internal_pseudo_type.\n";
        if(has_soft && !soft)
            source += " (internal_pseudo_type=\"ccecp_soft\" has a version with a much lower cutoff)";

        // Save a copy as is done for the other internal types
        if(pct.worldrank == 0)
        {
            std::ofstream out(std::string(sp->atomic_symbol) + ((soft && has_soft) ? "_ccecp_soft" : "_ccecp") + "_rmg_internal.nwchem");
            out << contents;
        }
#endif
    }
    else
    {
        // Read on one PE and broadcast
        if(pct.imgpe == 0)
        {
            std::filesystem::path pp_filepath(ct.pseudo_dir + "/" + sp->pseudo_filename);
            std::ifstream pp_file(pp_filepath, std::ios::binary);
            std::stringstream ss;
            if(pp_file) ss << pp_file.rdbuf();
            contents = ss.str();
            length = contents.size();
        }
        MPI_Bcast(&length, 1, MPI_INT, 0, pct.img_comm);
        if(length == 0)
            throw RmgFatalException() << "Pseudopotential file " << sp->pseudo_filename << " does not exist or is empty.\n";
        contents.resize(length);
        MPI_Bcast(contents.data(), length, MPI_CHAR, 0, pct.img_comm);
    }

    sp->is_gaussian_ecp = true;
    try
    {
        sp->ecp.Parse(contents);
    }
    catch(const std::exception &e)
    {
        throw RmgFatalException() << "Problem with pseudopotential file " << source << ": " << e.what() << "\n";
    }

    std::string symbol(sp->atomic_symbol);
    if(sp->ecp.symbol.size() && strcasecmp(sp->ecp.symbol.c_str(), symbol.c_str()))
        throw RmgFatalException() << "Pseudopotential file " << source << " is for " << sp->ecp.symbol << " not " << symbol << "\n";

    sp->INFO = contents;
    sp->description = std::string("Gaussian semilocal effective core potential");
    sp->generated = std::string("Closed form evaluation of ") + source;
    // A leading comment is used for the reference
    if(contents[0] == '#') sp->author = boost::trim_copy(contents.substr(1, contents.find('\n') - 1));
    sp->atomic_mass = GetAtomicMass(symbol);
    sp->atomic_number = GetAtomicNumber(symbol);
    sp->zvalence = sp->ecp.Z;
    if(sp->zvalence > ct.max_zvalence) ct.max_zvalence = sp->zvalence;

    if(std::abs(sp->ecp.Z + sp->ecp.ncore - sp->atomic_number) > 1.0e-6)
        throw RmgFatalException() << "Valence charge and core electrons do not match the atomic number in " << source << "\n";

    // These ecps are not associated with any functional so this is only used if the
    // input file does not specify one.
    sp->functional = std::string("PBE");

    sp->is_norm_conserving = true;
    sp->is_semi_local = true;
    sp->nlccflag = false;
    sp->is_ddd_diagonal = true;
    sp->nqf = 0;
    sp->nlc = 0;
    sp->nbeta = 0;
    sp->nh = 0;

    // The spin-orbit part is optional and is ignored if spin-orbit is not turned on.
    sp->is_spinorb = ct.spinorbit && !sp->ecp.spinorbit.empty();

    // Logarithmic radial mesh
    const double al = 0.0075, r0 = 1.0e-4, rmax = 40.0;
    sp->rg_points = (int)(std::log(rmax / r0) / al) + 1;
    sp->kkbeta = sp->rg_points;
    sp->gtype = LOG_GRID;
    sp->r = new double[sp->rg_points];
    sp->rab = new double[sp->rg_points];
    sp->vloc0.resize(sp->rg_points);
    std::vector<double> r(sp->rg_points);
    for(int i = 0;i < sp->rg_points;i++)
    {
        r[i] = r0 * std::exp(al * (double)i);
        sp->r[i] = r[i];
        sp->rab[i] = al * r[i];
        sp->vloc0[i] = sp->ecp.VlocR(r[i]);
    }

    // Valence configuration is the neutral atom ground state with core states removed in n,l order
    std::vector<int> pqn, lvals;
    std::vector<double> jvals, occs, energy, aradius;
    std::vector<std::string> label;
    SetupAllElectonOrbitals(symbol, pqn, lvals, jvals, occs, energy, aradius, label);
    std::vector<int> order(pqn.size());
    for(size_t i = 0;i < order.size();i++) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b)
              { return std::make_pair(pqn[a], lvals[a]) < std::make_pair(pqn[b], lvals[b]); });

    std::vector<PseudoAtomState> states;
    int core = 0;
    for(int i : order)
    {
        if(core < sp->ecp.ncore)
        {
            core += (int)std::lround(occs[i]);
            continue;
        }
        for(int is = ((sp->is_spinorb && lvals[i] > 0) ? 0 : 1);is < 2;is++)
        {
            PseudoAtomState st;
            st.n = pqn[i];
            st.l = lvals[i];
            st.j = 0.0;
            st.occ = occs[i];
            if(sp->is_spinorb)
            {
                // Shells are filled according to the degeneracy of each j
                st.j = (double)lvals[i] - 0.5 + (double)is;
                st.occ *= (2.0*st.j + 1.0) / (4.0*lvals[i] + 2.0);
            }
            EcpTerms t = sp->ecp.ChannelTerms(st.l, st.j, sp->is_spinorb);
            st.vion.resize(sp->rg_points);
            for(int ir = 0;ir < sp->rg_points;ir++) st.vion[ir] = sp->vloc0[ir] + EcpRadial(t, r[ir]);
            states.push_back(st);
        }
    }
    double nelec = 0.0;
    for(auto &st : states) nelec += st.occ;
    if(core != sp->ecp.ncore || std::abs(nelec - sp->zvalence) > 1.0e-6)
        throw RmgFatalException() << "Unable to determine a valence configuration for " << source << "\n";

    // The radial solver only supports PZ81 and PBE. This just affects the initial orbitals and density.
    int iexc = (ct.xctype == LDA_PZ81) ? 3 : 4;
    std::vector<double> rho;
    double etot = 0.0;
    int converged = 1;
    if(pct.imgpe == 0) converged = SolvePseudoAtom(states, r, iexc, rho, etot);
    MPI_Bcast(&converged, 1, MPI_INT, 0, pct.img_comm);
    if(!converged)
        throw RmgFatalException() << "Pseudo atom calculation failed to converge for " << source << "\n";
    rho.resize(sp->rg_points);
    MPI_Bcast(rho.data(), sp->rg_points, MPI_DOUBLE, 0, pct.img_comm);
    sp->atomic_rho = new double[sp->rg_points];
    for(int i = 0;i < sp->rg_points;i++) sp->atomic_rho[i] = rho[i];

    sp->num_atomic_waves = states.size();
    sp->num_atomic_waves_m = 0;
    sp->max_l = 0;
    for(auto &st : states)
    {
        st.u.resize(sp->rg_points);
        MPI_Bcast(st.u.data(), sp->rg_points, MPI_DOUBLE, 0, pct.img_comm);
        MPI_Bcast(&st.energy, 1, MPI_DOUBLE, 0, pct.img_comm);
        double *wave = new double[sp->rg_points];
        for(int i = 0;i < sp->rg_points;i++) wave[i] = st.u[i] / r[i];
        sp->atomic_wave.push_back(wave);
        sp->atomic_wave_l.push_back(st.l);
        sp->atomic_wave_j.push_back(st.j);
        sp->atomic_wave_oc.push_back(st.occ);
        sp->atomic_wave_energy.push_back(st.energy);
        sp->atomic_wave_label.push_back(std::to_string(st.n) + std::string(1, "SPDFG"[st.l]));
        sp->aradius.push_back(12.0);
        sp->num_atomic_waves_m += 2*st.l + 1;
        sp->max_l = std::max(sp->max_l, st.l);
    }
    sp->num_orbitals = sp->num_atomic_waves_m;
    ct.max_orbitals = std::max(ct.max_orbitals, sp->num_atomic_waves_m);
    for(auto &c : sp->ecp.Channels(sp->is_spinorb)) sp->max_l = std::max(sp->max_l, c.l);
    ct.max_l = std::max(ct.max_l, sp->max_l);

    // By convention the local potential is the channel above the highest non-local one
    sp->local = sp->ecp.nonlocal.empty() ? 0 : sp->ecp.nonlocal.rbegin()->first + 1;

    // Same settings that are used for the other formats
    sp->rc = fabs(2.0 * sp->zvalence / sqrt(PI) / sp->vloc0[0]);
    sp->rc = std::max(sp->rc, 0.5);
    sp->rc = std::min(sp->rc, 1.5);
    sp->lradius = 8.5;
    sp->gwidth = 8.0;
    sp->rwidth = 15.0;
    sp->agwidth = 10.0;
    sp->arwidth = 25.0;
    sp->mill_radius = 9.0;
}
