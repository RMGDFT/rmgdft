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


#include <stdio.h>
#include <string.h>
#include <sys/types.h>
#include <time.h>
#include <sys/stat.h>
#include <unordered_map>
#include <vector>
#include <algorithm>

#include "const.h"
#include "params.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "transition.h"
#include "rmg_reduce.h"
#include "RmgException.h"
#include "InputKey.h"
#include "InputOpts.h"

void CheckSetDefault(void)
{
#if !(CUDA_ENABLED || HIP_ENABLED)
    ct.tddft_gpu = false;
#else
//    ct.tddft_tiledMM = 1;
#endif

    int my_rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);

#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
    // Without tiling every projector gemm would copy all the projectors to the GPU.
    if(ct.projectors_on_host && !ct.use_cublasxt)
        rmg::error("projectors_on_host = \"true\" requires use_cublasxt = \"true\".\n");
#endif

    if(ct.tddft_noscf || ct.restart_tddft)
    {
        ct.runflag = RESTART;
    }
    if(ct.cell_relax)
    {
        ct.stress = true;

        bool cell_move_setup = false;
        for (int i = 0; i < 9; i++)
        {
            if(ct.cell_movable[i] != 0) cell_move_setup = true;
        } 

        if(!cell_move_setup)
        {
            for (int i = 0; i < 3; i++)
            {
                if(abs(Rmg_L.a0[i]) > 1.0e-5) ct.cell_movable[0*3 + i] = 1;
                if(abs(Rmg_L.a1[i]) > 1.0e-5) ct.cell_movable[1*3 + i] = 1;
                if(abs(Rmg_L.a2[i]) > 1.0e-5) ct.cell_movable[2*3 + i] = 1;
            }
        }

    }

    if(ct.stress)
    {
        ct.localize_localpp = false;
      //  ct.localize_projectors = false;
        ct.kohn_sham_fd_order = 12;
        if(ct.prolong_order != 0)ct.prolong_order=12;
        ct.force_grad_order = 0;
        if( ct.force_grad_order != 0)  
        {
            ct.force_grad_order = 12;
        }
    }

    if(ct.spinorbit)
    {
        bool pp_has_so = false;
        for(int isp = 0;isp < ct.num_species;isp++)
        {
            SPECIES *sp = &Species[isp];
            if(sp->is_spinorb) pp_has_so = true;
        }
        if(!pp_has_so)
        {
            rmg::error("no pseudopotential has spin-orbit.\n");
        }
        ct.noncoll = true;
    }
    if(ct.noncoll) ct.is_ddd_non_diagonal = true;

    ct.norm_conserving_pp = true;
    int nc_count = 0;
    int us_count = 0;
    for(int isp = 0;isp < ct.num_species;isp++)
    {
        SPECIES *sp = &Species[isp];
        if(sp->is_norm_conserving)
        {
            nc_count++;
        }
        else
        {
            us_count++;
            ct.norm_conserving_pp = false;
        }
    }
    if(nc_count && us_count && my_rank == 0)
    {
        rmg::error("Mixing norm conserving and ultrasoft pseudopotentials is not supported. Check your input files.\n");
    }

    if(us_count && ct.use_rmm_diis && my_rank == 0)
    {
        printf("Ultrasoft pseudopotentials detected. RMM-DIIS disabled and preconditioner threshold set to 1.0e-1.\n");
        ct.use_rmm_diis = false;
        ct.preconditioner_thr = 1.0e-1;
    }

    // Noncollinear (and especially spin-orbit) runs need the multigrid eigensolver in double precision
    // much earlier than collinear ones: with the default threshold spin-orbit CdTe took 26 (CPU) and
    // 40 (GPU) SCF steps, and 14 on both with the switch at 1e-7.
    if(ct.noncoll && ct.preconditioner_thr < 1.0e-7)
    {
        ct.preconditioner_thr = 1.0e-7;
        if(my_rank == 0) printf("Noncollinear calculation: preconditioner_threshold raised to 1.0e-7.\n");
    }

    // For USPP force a minimum of 2
    if(!ct.norm_conserving_pp) ct.FG_RATIO = std::max(2, ct.FG_RATIO);

    /* Initialize symmetry stuff */

    ct.is_gamma = true;
    ct.is_gamma = ct.is_gamma && (ct.kpoint_mesh[0] == 1);
    ct.is_gamma = ct.is_gamma && (ct.kpoint_mesh[1] == 1);
    ct.is_gamma = ct.is_gamma && (ct.kpoint_mesh[2] == 1);
    ct.is_gamma = ct.is_gamma && (ct.kpoint_is_shift[0] == 0);
    ct.is_gamma = ct.is_gamma && (ct.kpoint_is_shift[1] == 0);
    ct.is_gamma = ct.is_gamma && (ct.kpoint_is_shift[2] == 0);
    ct.is_gamma = ct.is_gamma && (!ct.noncoll);
    //ct.is_gamma = ct.is_gamma && (ct.tddft_mode != VECTOR_POT);
    if(ct.is_use_symmetry == 2)
    {
        ct.is_use_symmetry = 1;
        if(ct.is_gamma) ct.is_use_symmetry = 0;
    }
    if((ct.forceflag == TDDFT_CVE) && (ct.tddft_propagator != TDDFT_MAGNUS))
        rmg::error("calculation_mode = \"TDDFT CVE\" needs tddft_propagator = \"magnus\".");
    if((ct.forceflag == TDDFT) && (ct.rmg_branch != RMG_BASE) && (ct.tddft_propagator != TDDFT_MAGNUS))
        rmg::error("TDDFT with localized orbitals needs tddft_propagator = \"magnus\".");
    // Propagated orbitals are complex, also at gamma. This comes after the default for the symmetry is set
    // because a gamma point run should not use symmetry just because its orbitals are complex.
    bool complex_gamma = ct.is_gamma && (ct.forceflag == TDDFT) && (ct.tddft_propagator == TDDFT_CRANK_NICOLSON);
    if(complex_gamma) ct.is_gamma = false;
    if(!ct.is_gamma && !complex_gamma && ct.is_use_symmetry == 0 && pct.worldrank == 0)
    {
        printf("\n **********************************************************************");
        printf("\n WARNING: You turned off the symmetry for non-gamma point calculation ");
        printf("\n          use_symmetry = \"1\" to turn on symmetry");
        printf("\n *********************************************************************\n\n");
    }

    if(ct.internal_pseudo_type == ALL_ELECTRON)
    {
        ct.kohn_sham_fd_order = 12;
        ct.afd_cfac = 0.5;
        ct.localize_projectors = false;
        if( ct.force_grad_order != 0)  
        {
            ct.force_grad_order = 12;
        }
        if(pct.worldrank == 0)
        {
            printf("\n **********************************************************************");
            printf("\n WARNING: All electron calculations are experimental! These are only ");
            printf("\n          intended for use by experts. ");
            printf("\n *********************************************************************\n\n");
        }
    }

    if(ct.tot_magnetization > -9999.0)
    {
        if(!ct.spin_flag)
            rmg::error("tot_magnetization requires spin_polarization = \"true\".\n");
        if(ct.occ_flag == OCC_NONE)
            rmg::error("tot_magnetization requires smeared occupations; with occupations_type = \"Fixed\" set the spin up and down occupations instead.\n");
    }

    if(ct.write_qmcpack_restart)
    {
        ct.localize_localpp = false;
        // RMG_BASE sets EXX_DIV_NONE in Quench only for the post-SCF Hartree-Fock energy, so that
        // a hybrid SCF keeps the requested divergence treatment.
        if(ct.rmg_branch != RMG_BASE)
        {
            ct.exxdiv_treatment= EXX_DIV_NONE;
            ct.gamma_extrapolation = false;
        }
        ct.exx_mode = EXX_LOCAL_FFT;

        if(!ct.norm_conserving_pp)
            rmg::error("qmcpack restart only worked with norm-conserving pseudopotentials.\n");
    }

    if(ct.AFM)
    {
        ct.is_use_symmetry = 1;
    }

    if((ct.forceflag == TDDFT) || (ct.forceflag == TDDFT_CVE))
    {
        if(ct.checkpoint <= 0) ct.checkpoint = 500;
        ct.potential_acceleration_constant_step = 0.0;
        ct.interp_flag = PROLONG_INTERPOLATION;
        if(ct.forceflag == TDDFT_CVE)
        {
            ct.tddft_time_step = ct.iondt / (double)(ct.tddft_steps);
            if(my_rank==0) printf("Tddft timestep adjusted to an integral divisor of ionic time step.\n");
            if(my_rank==0) printf("Ionic = %14.8f,  tddft = %14.8f\n", ct.iondt, ct.tddft_time_step);
        }
    }
    if(ct.checkpoint <= 0) ct.checkpoint = 5;
    // Time reversal flips the magnetization, so it is not a symmetry of a magnetic noncollinear (or
    // spin-orbit) run. With it on, k-points were folded with k -> -k and the orbitals at -k were built
    // as time reversed spinors, (u, d) -> (-conj(d), conj(u)), which turns a majority spinor of a
    // ferromagnet into a minority one (exact exchange then mixed the two spin channels). As in QE
    // (time_reversal = .NOT. (noncolin .AND. domag)) it is turned off. Operations that combine a
    // rotation with time reversal (Symmetry time_rev) are still used.
    if(ct.noncoll && ct.time_reversal)
    {
        bool magnetic = (ct.noncoll_magnetization == NONCOLL_MAG_FREE) ||
                        (ct.noncoll_magnetization == NONCOLL_MAG_COLLINEAR);
        if(ct.noncoll_magnetization == NONCOLL_MAG_AUTOMATIC)
        {
            for(auto &Atom : Atoms)
            {
                double m2 = Atom.init_spin_x*Atom.init_spin_x + Atom.init_spin_y*Atom.init_spin_y +
                            Atom.init_spin_z*Atom.init_spin_z;
                if(m2 > 1.0e-24) magnetic = true;
            }
        }
        if(magnetic)
        {
            ct.time_reversal = false;
            if(my_rank == 0) printf("\nTime reversal symmetry is not used for a magnetic noncollinear calculation.\n");
        }
    }

    if(ct.wannier90) {
        ct.frac_symm = false;
        ct.time_reversal = false;
    }

    // 0 means autoset
    if(ct.scalapack_block_factor == 0)
    {
        ct.scalapack_block_factor = 32;
    }

    // Block diagonalization is only implemented through Subdiag_Scalapack. The automatic driver is
    // resolved later in Init, which repeats this check once the driver is known.
    if((ct.subdiag_driver != SUBDIAG_SCALAPACK) && (ct.subdiag_driver != SUBDIAG_ELPA) &&
       (ct.subdiag_driver != SUBDIAG_AUTO))
    {
        if(ct.use_block_diag)
        {
            if(my_rank==0) printf("Disabling use_block_diag as it's only available for scalapack or elpa drivers.\n");
            ct.use_block_diag = false;
        }
    }

    // Some coalescing checks. Still needs work.
    if(ct.coalesce_type == NO_COALESCE)
    {
        ct.coalesce_states = false;
    }
    else if(ct.coalesce_type == PARTIAL_COALESCE)
    {
        ct.coalesce_states = true;
    }
    else if(ct.coalesce_type == FULL_COALESCE)
    {
        // Full coalesce is controlled by coalesce_type so turn partials off
        pct.coalesce_factor = 1;
        ct.coalesce_states = false;
#if !(HIP_ENABLED || CUDA_ENABLED || SYCL_ENABLED)
        ct.coalesce_type = NO_COALESCE;
        if(my_rank==0)
            printf("Disabling full coalescence as it's only available for CUDA, HIP and SYCL builds.\n");
#endif
        if(!ct.norm_conserving_pp && ct.coalesce_type == FULL_COALESCE)
        {
            ct.coalesce_type = NO_COALESCE;
            if(my_rank==0)
                printf("Disabling full coalescence as it's only available for norm conserving pseudopotentials.\n");
        }

    }
    else if(ct.coalesce_type == AUTO_COALESCE)
    {
        ct.coalesce_type = NO_COALESCE;
#if (HIP_ENABLED || CUDA_ENABLED)
        if(ct.norm_conserving_pp)
        {
            ct.coalesce_type = FULL_COALESCE;
            if(my_rank==0)
                printf("GPU build with norm conserving pseudopotentials so full coalescence is turned on.\n");
        }
#endif
    }
}
