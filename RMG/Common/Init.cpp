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



#include <algorithm>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#ifdef USE_NUMA
    #include <numa.h>
#endif
#include <sys/mman.h>
#include "transition.h"
#include "const.h"
#include "RmgTimer.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "rmg_error.h"
#include "Kpoint.h"
#include "Subdiag.h"
#include "RandomStart.h"
#include "Functional.h"
#include "GpuAlloc.h"
#include "blas_driver.h"

#include "RmgException.h"
#include "Functional.h"
#include "Solvers.h"
#include "Atomic.h"
#include "RmgParallelFft.h"
#include "FiniteDiff.h"
#include "Scalapack.h"
#include "GatherScatter.h"
#include "bfgs.h"
#include "GpuMemoryEstimate.h"
#include "FDOpt.h"
#include "rmgthreads.h"


#if HIP_ENABLED
template <typename T>
void init_orthorhombic_gpu_prolong(int dimx, int dimy, int dimz);
#endif

extern Scalapack *MainSp;


// Instantiate gamma and non-gamma versions
template void Init<double>(fgobj<double> &, spinobj<double> &, fgobj<double> &,
           fgobj<double> &, fgobj<double> &, spinobj<double> &, Kpoint<double>**);
template void Init<std::complex<double> >(fgobj<double> &, spinobj<double> &, fgobj<double> &,
           fgobj<double> &, fgobj<double> &, spinobj<double> &, Kpoint<std::complex <double> >**);

template <typename OrbitalType> void Init (fgobj<double> &vh, spinobj<double> &rho, fgobj<double> &rhocore,
           fgobj<double> &rhoc, fgobj<double> &vnuc, spinobj<double> &vxc, Kpoint<OrbitalType> **Kptr)
{

    RmgTimer RT0("Init");
    int P0_BASIS, FP0_BASIS;
    int FPX0_GRID, FPY0_GRID, FPZ0_GRID;

    OrbitalType *rptr = NULL, *nv, *ns = NULL;
    fgobj<double> vtot;
    double fac;
    bool need_ns = true;
    if(ct.norm_conserving_pp && ct.is_gamma) need_ns = false;


    if (pct.worldrank == 0)
    {
	printf ("\n");
	printf ("               * * * * * * * * * *\n");
	printf ("               *    R   M   G    *\n");
	printf ("               * * * * * * * * * *\n");
	printf ("\n");
	printf (" -- A Real Space Multigrid Electronic structure code --\n");
	printf (" --      More information at www.rmgdft.org          --\n");

        printf("\n\n\nNOTICE: RMG internal pseudopotentials have switched to");
        printf("\nONCVP from Ultrasoft. You can revert to Ultrasoft by");
        printf("\nadding the input tag internal_pseudo_type=\"ultrasoft\" to");
        printf("\nyour input files.\n\n");

    }

    P0_BASIS =  Rmg_G->get_P0_BASIS(1);
    FP0_BASIS = Rmg_G->get_P0_BASIS(Rmg_G->default_FG_RATIO);

    FPX0_GRID = Rmg_G->get_PX0_GRID(Rmg_G->get_default_FG_RATIO());
    FPY0_GRID = Rmg_G->get_PY0_GRID(Rmg_G->get_default_FG_RATIO());
    FPZ0_GRID = Rmg_G->get_PZ0_GRID(Rmg_G->get_default_FG_RATIO());

    // Initialize buffers for gather scatter
    GatherScatterInit(P0_BASIS * pct.coalesce_factor);

    ct.total_scf_steps = 0;
    ct.md_steps = 0;

    ct.psi_nbasis = (size_t)Rmg_G->get_NX_GRID(1) * (size_t)Rmg_G->get_NY_GRID(1) * (size_t)Rmg_G->get_NZ_GRID(1);
    ct.psi_fnbasis = (size_t)Rmg_G->get_NX_GRID(Rmg_G->default_FG_RATIO) * (size_t)Rmg_G->get_NY_GRID(Rmg_G->default_FG_RATIO) * (size_t)Rmg_G->get_NZ_GRID(Rmg_G->default_FG_RATIO);


    // Set ct.num_states to ct.init_states. After init it is set to ct.run_states
    ct.num_states = ct.init_states;

    // Initialize some commonly used plans for our parallel ffts
    FftInitPlans();

    // If ecutwfc was set then adjust filter factor
    if(ct.ecutwfc > 0.0)
    {
        double tpiba2 = 4.0 * PI * PI / (Rmg_L.celldm[0] * Rmg_L.celldm[0]);
        double ecut = coarse_pwaves->gcut * tpiba2;

        if(ecut < ct.ecutwfc)
        {
            rmg::printlog("WARNING: The value of ecutwfc you have selected is to large for the specified grid.  %7.2f %7.2f\n", ct.ecutwfc, ecut);
        }
        else
        {
            coarse_pwaves->gcut = ct.ecutwfc / tpiba2;
            //coarse_pwaves->remask();
            fine_pwaves->gcut = coarse_pwaves->gcut * Rmg_G->default_FG_RATIO * Rmg_G->default_FG_RATIO;
            //fine_pwaves->remask();

        }
    }
    //int fgcount = coarse_pwaves->count_filtered_gvectors(ct.filter_factor);
    //printf("Adjusted filtering factor = %f\n", ct.filter_factor);
    //printf("Adjusted gcount           = %d\n", fgcount);

    pct.localpp = NULL;
    pct.localrhoc = NULL;
    pct.localrhonlcc = NULL;
    pct.localatomicrho = NULL;
    pct.loc_ions_list = new int[Atoms.size()];


    /* Set hartree boundary condition stuff */
    ct.vh_pxgrid = FPX0_GRID;
    ct.vh_pygrid = FPY0_GRID;
    ct.vh_pzgrid = FPZ0_GRID;

    ct.vh_pbasis = ct.vh_pxgrid * ct.vh_pygrid * ct.vh_pzgrid;
    ct.vh_ext = new double[ct.vh_pbasis]();

    vh.set(0.0);


    ct.hmaxgrid = Rmg_L.get_xside() * Rmg_G->get_hxgrid(1);
    if (Rmg_L.get_yside() * Rmg_G->get_hygrid(1) > ct.hmaxgrid)
        ct.hmaxgrid = Rmg_L.get_yside() * Rmg_G->get_hygrid(1);
    if (Rmg_L.get_zside() * Rmg_G->get_hzgrid(1) > ct.hmaxgrid)
        ct.hmaxgrid = Rmg_L.get_zside() * Rmg_G->get_hzgrid(1);

    if(ct.ecutrho <= 0.0) ct.ecutrho = (2.0 *PI/ct.hmaxgrid) *(2.0 *PI/ct.hmaxgrid);
    ct.hmingrid = Rmg_L.get_xside() * Rmg_G->get_hxgrid(1);
    if (Rmg_L.get_yside() * Rmg_G->get_hygrid(1) < ct.hmingrid)
        ct.hmingrid = Rmg_L.get_yside() * Rmg_G->get_hygrid(1);
    if (Rmg_L.get_zside() * Rmg_G->get_hzgrid(1) < ct.hmingrid)
        ct.hmingrid = Rmg_L.get_zside() * Rmg_G->get_hzgrid(1);

    double density[3];
    double planar_anisotropy = GetPlanarAnisotropy(density);
    if (planar_anisotropy > 1.5)
    {
        if (pct.imgpe == 0)
        {
            printf ("A0-A1 density = %7.5f\n", density[0]);
            printf ("A0-A2 density = %7.5f\n", density[1]);
            printf ("A1-A2 density = %7.5f\n", density[2]);
        }
        rmg::error("Planar Anisotropy too large");
    }


    /* Set discretization array */
    ct.xcstart = 0.0;
    ct.ycstart = 0.0;
    ct.zcstart = 0.0;

    // Compute some buffer sizes. Have to deal with the interaction of a couple of different options here
    //
    //    If an LCAO start is selected we need to allocate sufficient memory for the initial set of orbitals
    //    which may be larger than the number of orbitals used for the rest of the run.
    //    If potential acceleration is selected we need another buffer of size (run_states * P0_BASIS). If
    //    we allocate this in a single large buffer of 2*run_states*P0_BASIS it will probably be enough for
    //    the initialization even if an LCAO start is selected. Finally if Davidson diagonalization is
    //    requested we need to allocate memory for the expanded basis including the diagonalization arrays.

    bool potential_acceleration = (ct.potential_acceleration_constant_step > 0.0);


    int kpt_storage = ct.num_kpts_pe;
    if(ct.forceflag == BAND_STRUCTURE && (!ct.rmg2bgw)) kpt_storage = 1;

    /* Set state pointers and initialize state data */
    if(ct.xc_is_hybrid || ct.write_qmcpack_restart) ct.non_local_block_size = ct.max_states;
    if(ct.kohn_sham_solver == DAVIDSON_SOLVER)
    {
        ct.non_local_block_size = ct.max_states;
    }
    if(ct.non_local_block_size > ct.max_states) ct.non_local_block_size = ct.max_states;

#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
    // Wavefunctions are actually stored here
    size_t galloc = ((size_t)kpt_storage * (size_t)ct.alloc_states * (size_t)P0_BASIS * (size_t)ct.noncoll_factor + (size_t)1024) * sizeof(OrbitalType);

    gpuMallocHost((void **)&rptr, galloc);

    gpuMallocHost((void **)&nv, (size_t)ct.non_local_block_size * (size_t)P0_BASIS * ct.noncoll_factor * sizeof(OrbitalType));

    if(need_ns) gpuMallocHost((void **)&ns, (size_t)ct.max_states * (size_t)P0_BASIS * ct.noncoll_factor * sizeof(OrbitalType));

#else

    // Wavefunctions are actually stored here
    std::string newpath;

    rptr = new OrbitalType[(size_t)kpt_storage * (size_t)ct.alloc_states * (size_t)P0_BASIS * ct.noncoll_factor + (size_t)1024]();

    if(need_ns) ns = new OrbitalType[(size_t)ct.max_states * (size_t)P0_BASIS * ct.noncoll_factor]();
    nv = new OrbitalType[(size_t)ct.non_local_block_size * (size_t)P0_BASIS * ct.noncoll_factor]();
#endif

    if(ct.forceflag == TDDFT_CVE)
    {
        OrbitalType *tptr, *tptr1;    
#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
        gpuMallocHost((void **)&tptr, galloc);
        gpuMallocHost((void **)&tptr1, galloc);
#else
        tptr = new OrbitalType[(size_t)kpt_storage * (size_t)ct.alloc_states * (size_t)P0_BASIS * ct.noncoll_factor + (size_t)1024]();
        tptr1 = new OrbitalType[(size_t)kpt_storage * (size_t)ct.alloc_states * (size_t)P0_BASIS * ct.noncoll_factor + (size_t)1024]();
#endif
        for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            Kptr[kpt]->prev_orbital_storage = tptr;
            Kptr[kpt]->next_orbital_storage = tptr1;
            tptr += (size_t)ct.alloc_states * (size_t)P0_BASIS * (size_t)ct.noncoll_factor + (size_t)1024;
            tptr1 += (size_t)ct.alloc_states * (size_t)P0_BASIS * (size_t)ct.noncoll_factor + (size_t)1024;
        }
    }

    // Memory report. Min and max are per MPI task, the total is over all the grid communicators of the
    // image (k-point and spin groups).
    int img_npes;
    MPI_Comm_size(pct.img_comm, &img_npes);
    const size_t grid_groups = (size_t)(img_npes / pct.grid_npes);

    ct.psi_alloc[0] = sizeof(OrbitalType) * ((size_t)kpt_storage * (size_t)ct.alloc_states * (size_t)P0_BASIS * (size_t)ct.noncoll_factor + (size_t)1024);
    if(ct.forceflag == TDDFT_CVE) ct.psi_alloc[0] *= 3;    // previous and next orbitals
    MPI_Allreduce(&ct.psi_alloc[0], &ct.psi_alloc[1], 1, MPI_LONG, MPI_MIN, pct.grid_comm);
    MPI_Allreduce(&ct.psi_alloc[0], &ct.psi_alloc[2], 1, MPI_LONG, MPI_MAX, pct.grid_comm);
    MPI_Allreduce(MPI_IN_PLACE, &ct.psi_alloc[0], 1, MPI_LONG, MPI_SUM, pct.grid_comm);
    ct.psi_alloc[0] *= grid_groups;

    OrbitalType *rptr_k;
    rptr_k = rptr;
    OrbitalType *vexx_ptr = NULL;
    if(ct.xc_is_hybrid || ct.write_qmcpack_restart)
    {
        // Need to pad by the number of threads
        int maxthreads = std::max(ct.OMP_THREADS_PER_NODE, ct.MG_THREADS_PER_NODE);
        size_t valloc = ((size_t)ct.num_kpts_pe * (size_t)(ct.run_states + maxthreads) * (size_t)P0_BASIS * ct.noncoll_factor); 
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        gpuMallocHost((void **)&vexx_ptr, valloc * sizeof(OrbitalType));
#else
        vexx_ptr = new OrbitalType[valloc];
#endif
        ct.vexx_alloc[0] = sizeof(OrbitalType) * valloc;
        MPI_Allreduce(&ct.vexx_alloc[0], &ct.vexx_alloc[1], 1, MPI_LONG, MPI_MIN, pct.grid_comm);
        MPI_Allreduce(&ct.vexx_alloc[0], &ct.vexx_alloc[2], 1, MPI_LONG, MPI_MAX, pct.grid_comm);
        MPI_Allreduce(MPI_IN_PLACE, &ct.vexx_alloc[0], 1, MPI_LONG, MPI_SUM, pct.grid_comm);
        ct.vexx_alloc[0] *= grid_groups;
    }
    for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {

        size_t vexx_offset = (size_t)kpt * (size_t)ct.run_states * (size_t)P0_BASIS * (size_t)ct.noncoll_factor;
        if(ct.xc_is_hybrid || ct.write_qmcpack_restart)
        {
            Kptr[kpt]->vexx = &vexx_ptr[vexx_offset];
        }

        // for band structure calculation only one k point storage is initilized.
        if(ct.forceflag == BAND_STRUCTURE ) rptr_k = rptr;
        Kptr[kpt]->set_pool(rptr_k);
        Kptr[kpt]->nv = nv;
        Kptr[kpt]->ns = ns;

        for (int st1 = 0; st1 < ct.max_states; st1++)
        {
            Kptr[kpt]->Kstates[st1].kidx = kpt;
            Kptr[kpt]->Kstates[st1].psi = rptr_k;
            Kptr[kpt]->Kstates[st1].vxc = vxc.data();
            Kptr[kpt]->Kstates[st1].vh = vh.data();
            Kptr[kpt]->Kstates[st1].vnuc = vnuc.data();
            Kptr[kpt]->Kstates[st1].vxc_correction = 0.0;
            Kptr[kpt]->Kstates[st1].vh_correction = 0.0;
            Kptr[kpt]->Kstates[st1].vnuc_correction = 0.0;
            Kptr[kpt]->Kstates[st1].pbasis = P0_BASIS;
            Kptr[kpt]->Kstates[st1].istate = st1;
            Kptr[kpt]->Kstates[st1].p = new wfobj(rptr_k);
            rptr_k +=P0_BASIS * ct.noncoll_factor;
        }

    }


    //Dprintf ("If not an initial run read data from files");
    if ((ct.runflag == RESTART) || (ct.forceflag == BAND_STRUCTURE) || 
            (ct.forceflag == STM) || (ct.forceflag == NSCF))

    {
        ct.num_states = ct.run_states;
        std::string serial_name(ct.infile);
        if(ct.read_serial_restart)
            ReadSerialData (serial_name, vh.data(), rho.data(), vxc.data(), Kptr);
        else
            ReadData (ct.infile, vh.data(), rho.data(), vxc.data(), Kptr);


        /*For spin polarized calculation we need to get opposite charge density, eigenvalues and occupancies*/
        if (ct.nspin == 2 )
        {
            rho.get_oppo();
            GetOppositeEigvals (Kptr);
            GetOppositeOccupancies (Kptr);
        }
    }
    else 
    {
        /* Set the initial hartree potential to a constant */
        vh.set(0.0);
    }

    //Dprintf ("Initialize the radial potential stuff");
    for(auto &sp : Species) sp.InitPseudo (Rmg_L, Rmg_G, ct.write_pp_flag);
    if(ct.ldaU_mode != LDA_PLUS_U_NONE && ct.max_ldaU_orbitals == 0)
         throw RmgFatalException() << "LDA+U: no U assigned" << " in " << __FILE__ << " at line " << __LINE__ << "\n";


    // Decide whether the noncollinear magnetization density is held at zero.
    ct.noncoll_nonmagnetic = false;
    ct.noncoll_fixed_axis = false;
    if(ct.noncoll)
    {
        if(ct.noncoll_magnetization == NONCOLL_MAG_ZERO)
        {
            ct.noncoll_nonmagnetic = true;
        }
        else if(ct.noncoll_magnetization == NONCOLL_MAG_COLLINEAR)
        {
            // The axis of the initial atomic moments, which must all lie along one line.
            bool have_axis = false;
            for(auto &Atom : Atoms)
            {
                double a[3] = {Atom.init_spin_x, Atom.init_spin_y, Atom.init_spin_z};
                double an = std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
                if(an < 1.0e-8) continue;
                if(!have_axis)
                {
                    for(int i = 0;i < 3;i++) ct.noncoll_axis[i] = a[i] / an;
                    have_axis = true;
                    continue;
                }
                double cx = a[1]*ct.noncoll_axis[2] - a[2]*ct.noncoll_axis[1];
                double cy = a[2]*ct.noncoll_axis[0] - a[0]*ct.noncoll_axis[2];
                double cz = a[0]*ct.noncoll_axis[1] - a[1]*ct.noncoll_axis[0];
                if(std::sqrt(cx*cx + cy*cy + cz*cz) > 1.0e-6 * an)
                    rmg::error("noncollinear_magnetization = Collinear needs the initial moments of all atoms to be "
                               "parallel or antiparallel. Terminating.\n");
            }
            if(!have_axis)
                rmg::error("noncollinear_magnetization = Collinear needs at least one atom with an initial moment. "
                           "Terminating.\n");
            ct.noncoll_fixed_axis = true;
        }
        else if(ct.noncoll_magnetization == NONCOLL_MAG_AUTOMATIC)
        {
            bool any_moment = false;
            for(auto &Atom : Atoms) if(fabs(Atom.init_spin_rho) > 1.0e-12) any_moment = true;
            ct.noncoll_nonmagnetic = !any_moment;
        }
        if(ct.noncoll_fixed_axis)
            rmg::printlog("\nNoncollinear magnetization: held along (%8.5f, %8.5f, %8.5f)\n",
                ct.noncoll_axis[0], ct.noncoll_axis[1], ct.noncoll_axis[2]);
        else
            rmg::printlog("\nNoncollinear magnetization: %s\n",
                ct.noncoll_nonmagnetic ? "held at zero (nonmagnetic)" : "free");
        if(!ct.time_reversal)
            rmg::printlog("Time reversal symmetry is not used for k-points.\n");
    }

    /* Set initial ionic coordinates to the current ones. */
    for (size_t ion = 0, i_end = Atoms.size(); ion < i_end; ++ion)
    {
        for (int ic = 0; ic < 3; ic++)
        {
            Atoms[ion].icrds[ic] = Atoms[ion].crds[ic];
            Atoms[ion].ixtal[ic] = Atoms[ion].xtal[ic];
        }
        SPECIES *sp = &Species[Atoms[ion].species];
        if(sp->num_ldaU_orbitals > 0) ct.num_ldaU_ions++;
    }


    if(!ct.num_ldaU_ions && (ct.ldaU_mode != LDA_PLUS_U_NONE))
    {
        printf("\n You have selected ldaU_mode in the input file but none of the atomic species are suitable. Terminating.");
        rmg::error("You have selected ldaU_mode in the input file but none of the atomic species are suitable. Terminating.\n");
    }

    /*Set max_nldim */
    ct.max_nldim = 0;
    for(auto &sp : Species) ct.max_nldim = std::max(ct.max_nldim, sp.nldim);


    /*Do forward transform for each species and store results on the coarse grid */
    /* FD optimization requires delocalized orbitals so we set them here */
    RmgTimer *RT1 = new RmgTimer("2-Init: weights");
    for(auto& sp : Species) sp.InitWeights (ct.localize_projectors);
    for(auto& sp : Species) sp.InitOrbitals (DELOCALIZED);
    delete(RT1);

    // Set up autotuning finite differencing
    FiniteDiff FD(&Rmg_L);
    FD.cfac[0] = 0.0;
    FD.cfac[1] = 0.0;
    //for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
    {
        // use gamma point atomic orbital now
        int kpt = 0;
        GetFdFactor(kpt);
    }
    MPI_Bcast(&FD.cfac[0], 1, MPI_DOUBLE, 0, pct.grid_comm);
    MPI_Bcast(&FD.cfac[1], 1, MPI_DOUBLE, 0, pct.grid_comm);
    MPI_Bcast(&FD.cfac[0], 1, MPI_DOUBLE, 0, pct.kpsub_comm);
    MPI_Bcast(&FD.cfac[1], 1, MPI_DOUBLE, 0, pct.kpsub_comm);

    if(0){
        // FDOpt is experimental
        FDOpt *Fopt = new FDOpt();
        //Fopt->Optimize();
        Fopt->Analyze_fft(5);
        delete Fopt;
    }
    // Kpoint version
    //for (int kpt =0; kpt < ct.num_kpts_pe; kpt++) Kptr[kpt]->GetFdFactor();

    // Switch to localized orbitals if necessary
    if(ct.atomic_orbital_type == LOCALIZED)
    {
        RmgTimer *RT1 = new RmgTimer("2-Init: weights");
        for(auto& sp : Species) sp.InitOrbitals (ct.atomic_orbital_type);
        delete(RT1);
    }


    /* Update items that change when the ionic coordinates change */
    RT1 = new RmgTimer("2-Init: ReinitIonicPotentials");
    ReinitIonicPotentials (Kptr, vnuc.data(), rhocore.data(), rhoc.data());
    delete(RT1);

    /* Initialize orbitals */
    //if (((ct.runflag == LCAO_START) || (ct.runflag == MODIFIED_LCAO_START) || (ct.forceflag == NSCF) ) && (ct.forceflag != BAND_STRUCTURE) && (ct.forceflag != STM))
    if (((ct.runflag == LCAO_START) || (ct.runflag == MODIFIED_LCAO_START) ) && (ct.forceflag != BAND_STRUCTURE) && (ct.forceflag != STM) )
    {
        RmgTimer *RT2 = new RmgTimer("2-Init: LcaoGetPsi");
        for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++){
            Kptr[kpt]->LcaoGetPsi();
        }
        delete(RT2);
    }

    if (ct.runflag == RANDOM_START)
    {
        RmgTimer *RT2 = new RmgTimer("2-Init: RandomStart");
        for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
            Kptr[kpt]->random_init();
        delete(RT2);
    }



    /*Write out warnings, do it here before header otherwise they are hard to find*/
    /*if(Verify ("charge_mixing_type","pulay", Kptr[0]->ControlMap) &&	    
      (ct.potential_acceleration_constant_step > 0.0))*/

    /*Switch to lapack if magma specified but not built with gpu support
     * Write warning as we are overriding user's choice*/

#if !MAGMA_LIBS
    if (ct.subdiag_driver == SUBDIAG_MAGMA)
    {
        rmg::printlog("\n WARNING: MAGMA specified as subspace diagonalization driver, but RMG was not built with MAGMA support. Diagonalization driver will be auto selected");
        ct.subdiag_driver = SUBDIAG_AUTO;
    }
#endif    

#if !USE_ELPA
    if (ct.subdiag_driver == SUBDIAG_ELPA)
    {
        rmg::printlog("\n WARNING: Elpa specified as subspace diagonalization driver, but RMG was not built with Elpa support. Diagonalization driver will be auto selected");
        ct.subdiag_driver = SUBDIAG_AUTO;
    }
#endif    
    /*Take care of automatic settings, do it just before write header so that settings can be printed out  */
    /*Subspace diagonalization: Use magma if GPU-enabled, otherwise switch between lapack and Scalapack according to number of states*/
    if (ct.subdiag_driver == SUBDIAG_AUTO)
    {
#if CUDA_ENABLED
        ct.subdiag_driver = SUBDIAG_CUSOLVER;
#else
        if (ct.num_states < 128) 
            ct.subdiag_driver = SUBDIAG_LAPACK;
        else
#if USE_ELPA
            ct.subdiag_driver = SUBDIAG_ELPA;
#else
            ct.subdiag_driver = SUBDIAG_SCALAPACK;
#endif
#endif
    }

    // Block diagonalization is only implemented through Subdiag_Scalapack (see CheckSetDefault).
    if(ct.use_block_diag && (ct.subdiag_driver != SUBDIAG_SCALAPACK) && (ct.subdiag_driver != SUBDIAG_ELPA))
    {
        rmg::printlog("\nDisabling use_block_diag as it's only available for scalapack or elpa drivers.\n");
        ct.use_block_diag = false;
    }


    if(ct.BerryPhase)
    {
        Rmg_BP->init(Kptr);
    }

#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
    // Device copy of the beta functions. It was allocated in ReinitIonicPotentials, so the free memory
    // read below is already without it.
    {
        double beta_mem = 0.0;
        for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            if(Kptr[kpt]->nl_weight_gpu != Kptr[kpt]->nl_weight)
                beta_mem += (double)Kptr[kpt]->stress_factor * (double)Kptr[kpt]->nl_weight_size * (double)sizeof(OrbitalType);
        }
        MPI_Allreduce(&beta_mem, &ct.gpu_beta_mem[0], 1, MPI_DOUBLE, MPI_MIN, pct.img_comm);
        MPI_Allreduce(&beta_mem, &ct.gpu_beta_mem[1], 1, MPI_DOUBLE, MPI_MAX, pct.img_comm);
        MPI_Allreduce(&beta_mem, &ct.gpu_beta_mem[2], 1, MPI_DOUBLE, MPI_SUM, pct.img_comm);
    }

    // Device memory of the coalesced GPU multigrid path, for the memory report and a startup check
    // against the free device memory (GpuMemoryEstimate.h).
    ct.gpu_path_mem_valid = false;
    ct.gpu_density_on_host = (ct.gpu_density == GPU_DENSITY_HOST);
    if(ct.coalesce_type == FULL_COALESCE && ct.norm_conserving_pp)
    {
        int block_states = (ct.non_local_block_size > 0) ? std::min(ct.non_local_block_size, ct.num_states) : ct.num_states;
        rmg_gpu_mem::GpuPathMemory m = rmg_gpu_mem::estimate_gpu_path_memory(
            get_NX_GRID(), get_NY_GRID(), get_NZ_GRID(), block_states, pct.grid_npes,
            std::max(4, ct.kohn_sham_fd_order / 2), ct.eig_parm.levels + 1,
            !ct.is_gamma, ct.noncoll, ct.num_states, (size_t)get_P0_BASIS(), ct.num_kpts_pe);
        // The density buffers count only when GetNewRho would use the GPU path.
        bool gpu_density_path = !ct.fast_density && ct.prolong_order >= 4 && ct.prolong_order <= 12 &&
                                (ct.prolong_order % 2 == 0) && get_FG_RATIO() == 2 && !ct.xc_is_meta &&
                                !ct.gpu_density_on_host;
        double dens = gpu_density_path ? (double)m.density : 0.0;
        double tiles = 0.0;
#if HIP_ENABLED || SYCL_ENABLED
        if(ct.use_cublasxt)
        {
            size_t num_proj = Kptr[0]->BetaProjector ? (size_t)Kptr[0]->BetaProjector->get_num_tot_proj() : 0;
            tiles = (double)rmg_gpu_mem::tile_buffer_memory((size_t)get_P0_BASIS() * ct.noncoll_factor, num_proj,
                                                            (size_t)ct.num_states * ct.noncoll_factor, sizeof(OrbitalType));
        }
#endif
        double v[8] = {(double)m.band, (double)m.diis, (double)m.mg, (double)m.ortho, (double)m.staging, dens,
                       tiles, (double)m.total() - (double)m.density + dens + tiles};
        for(int i = 0; i < 8; i++)
        {
            MPI_Allreduce(&v[i], &ct.gpu_path_mem[i][0], 1, MPI_DOUBLE, MPI_MIN, pct.img_comm);
            MPI_Allreduce(&v[i], &ct.gpu_path_mem[i][1], 1, MPI_DOUBLE, MPI_MAX, pct.img_comm);
            MPI_Allreduce(&v[i], &ct.gpu_path_mem[i][2], 1, MPI_DOUBLE, MPI_SUM, pct.img_comm);
        }
        size_t free_mem = 0, total_mem = 0;
        if(gpuMemGetInfo(&free_mem, &total_mem) != gpuSuccess) free_mem = 0;
        double fm = (double)free_mem;
        double over[2] = {v[7] - fm, v[7] - v[5] - fm};    // with and without the GPU density part
        double over_max[2];
        MPI_Allreduce(&fm, &ct.gpu_free_mem_min, 1, MPI_DOUBLE, MPI_MIN, pct.img_comm);
        MPI_Allreduce(over, over_max, 2, MPI_DOUBLE, MPI_MAX, pct.img_comm);
        ct.gpu_path_over_max = over_max[0];
        ct.gpu_path_mem_valid = (free_mem > 0);

        // gpu_density auto: if the run fits only without the GPU density scratch and fine-grid density
        // (which do not fall with more GPUs), build the density on the host instead (GetNewRhoPre):
        // slower, but it frees that memory. The decision is the same on all ranks. gpu_density host
        // builds it on the host always (set above), gpu never moves it.
        if(ct.gpu_density == GPU_DENSITY_AUTO && gpu_density_path && ct.gpu_path_mem_valid &&
           over_max[0] > 0.0 && over_max[1] <= 0.0)
        {
            ct.gpu_density_on_host = true;
            ct.gpu_path_over_max = over_max[1];
        }
    }
#endif

    /* Write header, do it here rather than later, otherwise other information is printed first*/
    if (pct.imgpe == 0)
    {
        WriteHeader (); 
    }

    if (ct.forceflag == BAND_STRUCTURE || ct.forceflag == STM || ct.forceflag == NSCF) 
    {
        ct.num_states = ct.run_states;

        for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            for(int st = 0; st < ct.num_states; st++)
            {
                Kptr[kpt]->Kstates[st].eig[0] = 0.0;
            }
        }

        // These runs return before the end of Init, so set the spectral radius
        // here: the multigrid eigensolver needs lambda_max and lambda_min.
        for (int idx = 0; idx < FP0_BASIS; idx++)
            vtot[idx] = vxc[idx] + vh[idx] + vnuc[idx];
        get_ddd (vtot.data(), vxc.data(), true);
        ct.sradius = spectral_radius<OrbitalType>(vtot, vxc, Kptr[0]);
        ct.lambda_max = ct.lambda_mul*ct.sradius;
        ct.lambda_min = 0.25*ct.lambda_max;
        if(pct.imgpe==0) fprintf(ct.logfile, "\nSpectral radius of Hamiltonian = %f\n\n", ct.sradius);

        return;
    }

    // Normalize orbitals if not an initial run
    if (ct.runflag != RESTART) /* Initial run */
    {
        RmgTimer *RT2 = new RmgTimer("2-Init: normalization");
        for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            for (int state = 0; state < ct.num_states; state++)
            {
                Kptr[kpt]->Kstates[state].normalize(Kptr[kpt]->Kstates[state].psi, state);
            }
        }
        delete(RT2);
    }


    /*For random start, use charge density equal to compensating charge */
    if (ct.runflag == RANDOM_START)
    {
        if(ct.noncoll) 
        {
            printf("\n no random start for noncollinear case \n");
            rmg::error("no random start for noncoll");

        }
        if (ct.nspin == 2)
        {   
            fac = (2.0 - ct.init_equal_density_flag) / (3.0 - ct.init_equal_density_flag);
            for (int idx = 0; idx < rho.pbasis; idx++)
            {

                if (pct.spinpe == 0)
                {				    
                    rho.up[idx] = rhoc[idx] * fac;
                    rho.dw[idx] = rhoc[idx] * (1.0 - fac);
                }
                else         /* if pct.spinpe = 1  */
                {
                    rho.dw[idx] = rhoc[idx] * fac;
                    rho.up[idx] = rhoc[idx] * (1.0 - fac);
                }
            }

        }
        else
        {
            for (int idx = 0; idx < rho.pbasis; idx++)
                rho[idx] = rhoc[idx];
        }
    }

    if (((ct.runflag == LCAO_START) || (ct.runflag == MODIFIED_LCAO_START)) && (ct.forceflag != BAND_STRUCTURE)) {
        RT1 = new RmgTimer("2-Init: LcaoGetRho");
        InitLocalObject (rho.data(), pct.localatomicrho, ATOMIC_RHO, false);

        if(ct.nspin == 2) {
            rho.get_oppo();
        }

        delete RT1;
    }

    ct.rms = 0.0;
    ct.rms_vh = 0.0;

    //Dprintf ("Generate initial vxc potential and hartree potential");
    pack_vhstod (vh.data(), ct.vh_ext, FPX0_GRID, FPY0_GRID, FPZ0_GRID, ct.boundaryflag);

    //Dprintf ("Condition of run flag is %d", ct.runflag);
    /*If not a restart, get vxc and vh, for restart these quantities should read from the restart file*/
    if (ct.runflag != RESTART )
    {
        //get_vxc (rho, rho_oppo, rhocore, vxc);
        double etxc, vtxc;
        RT1 = new RmgTimer("2-Init: exchange/correlation");

        if(ct.xc_is_meta)
        {
            for(int idx=0;idx < FP0_BASIS;idx++) Functional::ke_density[idx] = Functional::tau_atomic[idx];
        }

        compute_vxc(rho, rhocore, etxc, vtxc, vxc, ct.nspin );

        // Initial vxc and vh can be very noisy
        FftFilter(vxc.up.data(), *fine_pwaves, *coarse_pwaves, LOW_PASS);

        if(ct.noncoll)
        {
            FftFilter(vxc.cx.data(), *fine_pwaves, *coarse_pwaves, LOW_PASS);
            FftFilter(vxc.cy.data(), *fine_pwaves, *coarse_pwaves, LOW_PASS);
            FftFilter(vxc.cz.data(), *fine_pwaves, *coarse_pwaves, LOW_PASS);

        }
        delete RT1;

        RmgTimer *RT1 = new RmgTimer("2-Init: hartree");
        double rms_target = 1.0e-10;
        VhDriver(rho.data(), rhoc.data(), vh.data(), ct.vh_ext, rms_target);
        FftFilter(vh, *fine_pwaves, *coarse_pwaves, LOW_PASS);
        delete RT1;

    }

    // Generate initial Betaxpsi
    for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
    {

        RmgTimer *RT3 = new RmgTimer("2-Init: betaxpsi");
        //Betaxpsi (Kptr[kpt], 0, Kptr[kpt]->nstates * ct.noncoll_factor, Kptr[kpt]->newsint_local);
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
        Kptr[kpt]->BetaProjector->project(Kptr[kpt], Kptr[kpt]->newsint_local, 0, 
                Kptr[kpt]->nstates * ct.noncoll_factor, Kptr[kpt]->nl_weight_gpu);
#else
        Kptr[kpt]->BetaProjector->project(Kptr[kpt], Kptr[kpt]->newsint_local, 0, 
                Kptr[kpt]->nstates * ct.noncoll_factor, Kptr[kpt]->nl_weight);

#endif
        if(ct.ldaU_mode != LDA_PLUS_U_NONE)
        {
            LdaplusUxpsi(Kptr[kpt], 0, Kptr[kpt]->nstates, Kptr[kpt]->orbitalsint_local);
        }
        delete RT3;
    }

    if(ct.runflag == RESTART )
    {
        if(ct.ldaU_mode != LDA_PLUS_U_NONE)
        {
            int pstride = Kptr[0]->ldaU->ldaU_m;
            int num_ldaU_ions = Kptr[0]->ldaU->num_ldaU_ions;
            int occ_size = ct.nspin * num_ldaU_ions * pstride * pstride;

            doubleC_4d_array new_ns_occ;
            new_ns_occ.resize(boost::extents[ct.nspin][num_ldaU_ions][Kptr[0]->ldaU->ldaU_m][Kptr[0]->ldaU->ldaU_m]);

            std::fill(new_ns_occ.data(), new_ns_occ.data()+occ_size, 0.0); 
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



            for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
            {
                Kptr[kpt]->ldaU->ns_occ = new_ns_occ;
                Kptr[kpt]->ldaU->calc_energy();
            }

            if(ct.verbose) rmg::printlog("Restart ns_occ \n");
            if(ct.verbose) Kptr[0]->ldaU->write_ldaU();

        }
    }

    for (int idx = 0; idx < FP0_BASIS; idx++)
        vtot[idx] = vxc[idx] + vh[idx] + vnuc[idx];
    /*Generate the Dnm_I */
    get_ddd (vtot.data(), vxc.data(), true);
    // If not a restart and diagonalization is requested do a subspace diagonalization otherwise orthogonalize
    if(ct.runflag != RESTART )
    {

        /*dnmI has to be stup before calling subdiag */
        double *vtot_psi = new double[P0_BASIS];
        double *vxc_psi = NULL;

        // Transfer vtot from the fine grid to the wavefunction grid for Subdiag
        GetVtotPsi (vtot_psi, vtot.data(), Rmg_G->default_FG_RATIO);
        if(ct.noncoll)
        {
            vxc_psi = new double[4*P0_BASIS];
            for(int is = 0; is < 4; is++)
                GetVtotPsi (&vxc_psi[is*P0_BASIS], &vxc[is*FP0_BASIS], Rmg_G->default_FG_RATIO);
        }

        /* Now we can do subspace diagonalization but make sure everything is synced first */
        rmg::sync_device();
        MPI_Barrier(MPI_COMM_WORLD);
        rmg::sync_device();
        for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
        {

            RmgTimer *RT2 = new RmgTimer("2-Init: subdiag");
            Kptr[kpt]->Subdiag (vtot_psi, vxc_psi, ct.subdiag_driver, false);

            delete RT2;

            RmgTimer *RT3 = new RmgTimer("2-Init: betaxpsi");
            //Betaxpsi (Kptr[kpt], 0, Kptr[kpt]->nstates * ct.noncoll_factor, Kptr[kpt]->newsint_local);
#if HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED
            Kptr[kpt]->BetaProjector->project(Kptr[kpt], Kptr[kpt]->newsint_local, 0, 
                    Kptr[kpt]->nstates * ct.noncoll_factor, Kptr[kpt]->nl_weight_gpu);
#else
            Kptr[kpt]->BetaProjector->project(Kptr[kpt], Kptr[kpt]->newsint_local, 0, 
                    Kptr[kpt]->nstates * ct.noncoll_factor, Kptr[kpt]->nl_weight);
#endif
            delete RT3;

        }
        // Force reinit of MainSp in case initialzation matrices are
        // not the same size
#if SCALAPACK_LIBS
        if(MainSp) {
            if(MainSp->Participates()) delete MainSp;
            MainSp = NULL;
        }
#endif

        if (ct.nspin == 2 )
            GetOppositeEigvals (Kptr);

        if(ct.ldaU_mode != LDA_PLUS_U_NONE)
        {
            RmgTimer("3-MgridSubspace: ldaUop x psi");
            int pstride = Kptr[0]->ldaU->ldaU_m;
            int num_ldaU_ions = Kptr[0]->ldaU->num_ldaU_ions;
            int occ_size = ct.nspin * num_ldaU_ions * pstride * pstride;

            doubleC_4d_array new_ns_occ;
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



            for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
            {
                Kptr[kpt]->ldaU->ns_occ = new_ns_occ;
                Kptr[kpt]->ldaU->calc_energy();
            }
            if(ct.verbose) Kptr[0]->ldaU->write_ldaU();

        }


        /* Take care of occupation filling */
        ct.efermi = Fill (Kptr, ct.occ_width, ct.nel, ct.occ_mix, ct.num_states, ct.occ_flag, ct.mp_order);
        OutputEigenvalues(Kptr, 0, -1);

        /*Release vtot memory */
        delete [] vtot_psi;
        if(ct.noncoll) delete [] vxc_psi;

    }


    ct.num_states = ct.run_states;
    ct.dvh_skip = 8;
    ct.dvh_size = 0;
    if(potential_acceleration)
    {
        if(ct.run_states <= 256) ct.dvh_skip = 4;
        if(ct.run_states <= 128) ct.dvh_skip = 2;
        if(ct.run_states <= 64) ct.dvh_skip = 1;
        if(ct.coalesce_states)
        {
            int active_threads = rmg::get_active_threads();
            ct.dvh_skip = active_threads * pct.coalesce_factor;
        }
        ct.ndvh = ct.run_states / ct.dvh_skip + 1;
        ct.dvh_size = (size_t)ct.ndvh * P0_BASIS * pct.coalesce_factor;
    }

    for (int kpt =0; kpt < ct.num_kpts_pe; kpt++)
    {
        Kptr[kpt]->nstates = ct.run_states;
        // Set up potential acceleration arrays if required
        if(potential_acceleration) {
            MPI_Alloc_mem(ct.dvh_size * sizeof(double), MPI_INFO_NULL, &Kptr[kpt]->dvh);
        }
    }

    // Multigrid solver with an LCAO start: replace the upper half of the unoccupied states (at least 8 of
    // them, or all if there are fewer) with smooth random states. After the initial diagonalization the
    // states are eigenvectors sorted by energy and Fill has set the occupations, so only states above the
    // highest one with any occupation are replaced; the occupied ones (and the density) and the lower
    // unoccupied ones keep the LCAO start. The multigrid solver (RMM-DIIS) converges each state to the
    // eigenvector nearest its start; when the atomic orbitals represent some low states poorly (an occupied
    // 4-fold group in a 32 atom Cu cell at gamma) the SCF then never finds them, or finds them late through
    // the extra states and has to reconverge (0.22 Ha too high). Random states overlap every eigenvector.
    // Replacing all the unoccupied states slowed systems whose lowest empty states matter early (NiO64 PBE
    // quench 26 SCF steps instead of 13); with the upper half: Cu32 25 steps at the correct energy, AlN32 20,
    // NiO64 15 (default numbers of unoccupied states). With a quarter the results were within a step.
    if(ct.random_unoccupied_start && (ct.kohn_sham_solver == MULTIGRID_SOLVER) && (ct.runflag != RESTART) &&
       ((ct.runflag == LCAO_START) || (ct.runflag == MODIFIED_LCAO_START)) && (ct.forceflag != BAND_STRUCTURE))
    {
        int ncomp = ct.noncoll_factor;
        int NXG = get_NX_GRID(), NYG = get_NY_GRID(), NZG = get_NZ_GRID();
        int PX0 = get_PX0_GRID(), PY0 = get_PY0_GRID(), PZ0 = get_PZ0_GRID();
        int PXO = get_PX_OFFSET(), PYO = get_PY_OFFSET(), PZO = get_PZ_OFFSET();
        double vol = Rmg_L.get_omega() / ((double)NXG * (double)NYG * (double)NZG);
        int replaced = 0, lowest = -1;
        for (int kpt = 0; kpt < ct.num_kpts_pe; kpt++)
        {
            Kpoint<OrbitalType> *kptr = Kptr[kpt];
            int first = kptr->nstates;
            while(first > 0 && kptr->Kstates[first - 1].occupation[0] <= 1.0e-8) first--;
            int nunocc = kptr->nstates - first;
            int nrep = std::min(nunocc, std::max(8, (nunocc + 1) / 2));
            first = kptr->nstates - nrep;
            if(nrep == 0) continue;
            // Purely local generation; one reduction for all the norms. The k-point index is in the stream
            // so k-points get different states.
            std::vector<double> norm2(nrep);
#pragma omp parallel for schedule(dynamic)
            for(int i = 0; i < nrep; i++)
                norm2[i] = rmg_random_start::fill_state(kptr->Kstates[first + i].psi, NXG, NYG, NZG, PX0, PY0, PZ0,
                                                        PXO, PYO, PZO, ncomp, first + i, 5 + kpt + pct.kstart);
            MPI_Allreduce(MPI_IN_PLACE, norm2.data(), nrep, MPI_DOUBLE, MPI_SUM, kptr->grid_comm);
            for(int i = 0; i < nrep; i++)
            {
                double sc = (norm2[i] > 0.0) ? 1.0 / std::sqrt(norm2[i] * vol) : 1.0;
                OrbitalType *psi = kptr->Kstates[first + i].psi;
                for(int idx = 0; idx < P0_BASIS * ncomp; idx++) psi[idx] *= sc;
            }
            replaced = std::max(replaced, nrep);
            lowest = (lowest < 0) ? first : std::min(lowest, first);
        }
        rmg::printlog("Starting orbitals: %d unoccupied states (from state %d up) replaced by smooth random states "
                      "after the initial diagonalization (random_unoccupied_start).\n", replaced, lowest);
    }
    else if(!ct.random_unoccupied_start && (ct.kohn_sham_solver == MULTIGRID_SOLVER) && (ct.runflag != RESTART) &&
            ((ct.runflag == LCAO_START) || (ct.runflag == MODIFIED_LCAO_START)) && (ct.forceflag != BAND_STRUCTURE))
    {
        rmg::printlog("NOTE: random_unoccupied_start is off; with an LCAO start the multigrid solver can miss states "
                      "that the atomic orbitals represent poorly (metals, high symmetry cells).\n");
    }

    int fnum = fileno(ct.logfile);
    int kpsub_rank;
    MPI_Comm_rank (pct.kpsub_comm, &kpsub_rank);

    if(pct.imgpe == 0)
    {
        init_bfgs( &fnum, &ct.bfgs_ndim, &ct.trust_radius_max, &ct.trust_radius_min,
                &ct.trust_radius_ini, &ct.w_1, &ct.w_2, &pct.spinpe, &pct.imgpe, &kpsub_rank, &ct.runflag );
    }
    if(ct.dipole_corr[0]+ct.dipole_corr[1]+ct.dipole_corr[2] >0)
    {
        double dipole[3]{0.0,0.0,0.0};
        rmg::printlog("\n dipole %f %f %f", dipole[0], dipole[1], dipole[2]);
        DipoleCorrection(dipole,  NULL);
    }

    rmg::sync_device();
    MPI_Barrier(MPI_COMM_WORLD);
    rmg::sync_device();

    // Kinetic energy density is generated in GetNewRho so make sure
    // we recompute it with the LCAO orbitals
    if(ct.runflag != RESTART && ct.xc_is_meta)
    {
        GetNewRho(Kptr, rho.data());
    }

    ct.sradius = spectral_radius<OrbitalType>(vtot, vxc, Kptr[0]);
    ct.cradius = spectral_radius_coarse<OrbitalType>(Kptr[0]);
    ct.lambda_max = ct.lambda_mul*ct.sradius;
    ct.lambda_min = 0.25*ct.lambda_max;
}                               /* end init */



