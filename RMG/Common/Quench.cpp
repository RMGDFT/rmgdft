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


#include <sys/stat.h>
#include <sys/types.h>
#include <fcntl.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include "transition.h"
#include "const.h"
#include "RmgTimer.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "common_prototypes.h"
#include "common_prototypes1.h"
#include "rmg_error.h"
#include "RmgException.h"
#include "Kpoint.h"
#include "transition.h"
#include "Plots.h"
#include "Functional.h"
#include "Exxbase.h"
#include "../Headers/macros.h"
#include "Stress.h"
#include "Voronoi.h"
#include "GpuAlloc.h"
#include "Wannier.h"
#include "rmg_sum_all.h"
#include "FDOpt.h"
#include "BerryPhase.h"
#include "rmg_hvector.h"




// Local function prototypes
void PlotConvergence(std::vector<double> &RMSdV);
void ChargeAnalysis(spinobj<double> &rho, std::unordered_map<std::string, InputKey *>& ControlMap, Voronoi &);

// Hands the current occupations of every k-point to the exchange operator, which needs the
// (possibly smeared) occupations at k-q and not only those of the local k-points.
template <typename OrbitalType> static void SetExxOccupations(Kpoint<OrbitalType> **Kptr, Exxbase<OrbitalType> *Exx)
{
    int nstates = Kptr[0]->nstates;
    std::vector<double> occ_all((size_t)ct.num_kpts * (size_t)nstates, 0.0);
    for(int kpt = 0;kpt < ct.num_kpts_pe;kpt++)
    {
        int kpt_glob = kpt + pct.kstart;
        if(kpt_glob >= ct.num_kpts) continue;
        for(int st = 0;st < nstates;st++)
            occ_all[(size_t)kpt_glob*nstates + st] = Kptr[kpt]->Kstates[st].occupation[0];
    }
    MPI_Allreduce(MPI_IN_PLACE, occ_all.data(), (int)occ_all.size(), MPI_DOUBLE, MPI_SUM, pct.kpsub_comm);
    Exx->SetOccupations(occ_all.data());
}


// Instantiate gamma and non-gamma versions
// Mixing factor of the outer EXX loop (exx_vexx_mixing). A value set in the input is used as it is.
// Default (0): over-relax with a = 1.2 from the second outer step on. For NiO64 and CdTe the outer-loop
// error shrinks monotonically by a factor of about 0.25 and 0.15 per step, and a fixed 1.2 converged both
// in the fewest steps (NiO64 13 -> 10 outer steps; an adaptive choice from the residual ratios started
// too late and overshot in the tail). If the exchange residual vexx_RMS grows by more than 2x in one
// step, or on two consecutive steps, a goes back to 1 for the rest of the run; a single small increase is
// tail noise (inner loops alternating between 3 and 6 steps). vexx_RMS is reduced over all ranks, so
// every rank uses the same a.
// Outer step at whose end Vexx first used double precision FFTs (-1: not yet). The jump of vexx_rms at
// that step is the single precision error, not an oscillation, so the over-relaxation ignores it.
static int exx_double_start = -1;

static double ExxMixingFactor(const std::vector<double> &rms, int k)
{
    if(ct.exx_vexx_mixing > 0.0) return ct.exx_vexx_mixing;
    // Over-relaxation turns vexx_rms into an extrapolation error, so the outer loop then needs exx_delta
    // (exx_energy_convergence_criterion) to stop: without that criterion the default is plain replacement.
    if(ct.exx_energy_convergence_criterion <= 0.0) return 1.0;
    // Noncollinear and spin-orbit runs: plain replacement. Spin-orbit CdTe, whose outer loop already
    // converges fast (r ~ 0.1-0.15), overshot with 1.2 (35 s -> 40.5 s); collinear NiO64 and AlN32 gained.
    if(ct.noncoll) return 1.0;
    const double a_default = 1.2;
    static double a = a_default;
    static bool gave_up = false;
    if(k == 0) { a = a_default; gave_up = false; return a; }
    if(!gave_up && k >= 3 && !(exx_double_start >= 0 && k <= exx_double_start + 2))
    {
        // Growth of vexx_rms within 10x of exx_convergence_criterion is noise at the floor, not a sign that
        // the over-relaxation oscillates (NiO64: 9.7e-10 -> 1.6e-9 set it off).
        bool grew1 = (rms[k-1] > rms[k-2]) && (rms[k-1] > 10.0 * ct.exx_convergence_criterion);
        bool grew2 = (k >= 4) && (rms[k-2] > rms[k-3]);
        if((grew1 && rms[k-1] > 2.0 * rms[k-2]) || (grew1 && grew2))
        {
            a = 1.0;
            gave_up = true;
            rmg::printlog(" EXX outer loop: exchange residual grew, exx_vexx_mixing back to 1\n");
        }
    }
    return a;
}

template bool Quench<double> (Kpoint<double> **Kptr, bool);
template bool Quench<std::complex<double> > (Kpoint<std::complex<double>> **Kptr, bool);

template <typename OrbitalType> bool Quench (Kpoint<OrbitalType> **Kptr, bool compute_forces)
{
    if(ct.verbose) {
        printf("PE: %d  start Quench \n", pct.gridpe);
        fflush(NULL);
    }

    /* reset total number of scf steps */
    ct.scf_converged = false;
    ct.scf_is_converging = true;

    spinobj<double> &rho = *(Kptr[0]->rho);
    spinobj<double> &vxc = *(Kptr[0]->vxc);
    fgobj<double> &rhoc = *(Kptr[0]->rhoc);
    fgobj<double> &rhocore = *(Kptr[0]->rhocore);
    fgobj<double> &vnuc = *(Kptr[0]->vnuc);
    fgobj<double> &vh = *(Kptr[0]->vh);

    ct.adaptive_thr_energy = ct.thr_energy;
    static std::vector<double> RMSdV;
    static std::vector<double> etot;
    static std::vector<double> dStress;

    Functional *F = new Functional ( *Rmg_G, Rmg_L, *Rmg_T, ct.is_gamma);
    std::string tempwave = std::string(ct.outfile) + "_serial";
    int FP0_BASIS =  Rmg_G->get_P0_BASIS(Rmg_G->get_default_FG_RATIO());
    fgobj<double> vh_in;
    spinobj<double> vxc_in;

    // Now we save the initial wavefunctions in case we need to restart
    std::string initfile(ct.outfile);
    initfile = initfile + std::string("_init");
    if (!(!strcmp ("/dev/null", ct.outfile)) || (!strcmp ("/dev/null/", ct.outfile)) )
        WriteRestart ((char *)initfile.c_str(), vh.data(), rho.up.data(), rho.dw.data(), vxc.data(), Kptr);


    /* ---------- begin scf loop ---------- */

    double start_time = my_crtc ();
    double exx_start_time = start_time;
    double step_time;
    double exx_step_time=0.0, exx_elapsed_time=0.0;
    double f0=0.0,f1,f2=0.0,exxen=0.0;
    // exx_delta needs f0 from orbitals that already had their own vexx (a restart or a previous EXX step).
    bool f0_valid = false;
    bool dexx_below_prev = false;
    // Adaptive FFT precision for Vexx: single precision while the exchange is still changing, double once
    // vexx_rms is below vexx_fft_precision_switch * exx_convergence_criterion or the outer loop would stop.
    // One way: once in double, the rest of this outer loop stays there.
    exx_double_start = -1;
    bool exx_want_double = false;

    RmgTimer *RT = new RmgTimer("Init Voronoi");
    Voronoi *Voronoi_charge = new Voronoi();
    delete RT;
    int outer_steps = 1;
    const double mix_input = ct.mix;

    Exxbase<OrbitalType> *Exx_scf = NULL;

    ct.FOCK = 0.0;
    if(ct.xc_is_hybrid)
    {
        outer_steps = ct.max_exx_steps;
        if(ct.exx_ace_auto)
            rmg::printlog(" Exact exchange: using the ACE operator because kohn_sham_solver is davidson (exx_ace=\"false\" "
                          "would run the exact exchange steps with the multigrid solver)\n");
        else if(ct.kohn_sham_solver == DAVIDSON_SOLVER && !ct.exx_ace)
            rmg::printlog(" Exact exchange: exx_ace=\"false\", so the exact exchange steps use the multigrid solver with "
                          "slot vectors, not davidson\n");

        std::vector<double> occs;
        occs.resize(Kptr[0]->nstates);
        for(int i=0;i < Kptr[0]->nstates;i++) occs[i] = Kptr[0]->Kstates[i].occupation[0];

        Exx_scf = new Exxbase<OrbitalType>(*Kptr[0]->G, *Rmg_halfgrid, *Kptr[0]->L, tempwave, Kptr[0]->nstates, occs.data(),
                Kptr[0]->orbital_storage, ct.exx_mode);

        occs.clear();
        if(ct.runflag == RESTART)
        {
            F->start_exx_rmg();
            SetExxOccupations(Kptr, Exx_scf);
            Exx_scf->Vexx(Kptr[0]->vexx, false);
            ct.FOCK = Exx_scf->Exxenergy(Kptr[0]->vexx);
            if(ct.exx_ace) { Exx_scf->AceBuild(Kptr[0]->vexx); ct.exx_ace_mix_reset = true; }
            exxen = ct.FOCK;
            f0 = ct.FOCK;
            f0_valid = true;
        }
    }

    ct.exx_delta = DBL_MAX;
    ct.vexx_rms = DBL_MAX;
    // etot is indexed by ct.exx_steps: start empty in every Quench (it is static, and in a relaxation it
    // used to keep the energies of earlier ionic steps).
    etot.clear();
    for(ct.exx_steps = 0;ct.exx_steps < outer_steps;ct.exx_steps++)
    { 
        exx_step_time = my_crtc ();
        RMSdV.clear();
        dStress.clear();

        ct.total_scf_steps = 0;
        // Adjust exx convergence threshold. The inner loop is converged to vexx_rms/1000, but never more
        // loosely than thr_early (1e-5; RMG_EXX_INNER_THR_EARLY overrides it): while vexx_rms is large the
        // next exact exchange step changes the operator by far more than a tight threshold. For NiO64 1e-5
        // instead of the old fixed 1e-8 cut the first three inner loops from 73 to 43 steps with the same
        // outer convergence. The first EXX step uses thr_early.
        // Each EXX inner loop starts from the input charge mixing: a reduction by AutoMix in one inner loop
        // does not carry over to the rest of the run.
        if(ct.xc_is_hybrid && ct.exx_steps > 0 && ct.mix != mix_input)
        {
            rmg::printlog(" EXX inner loop: charge mixing back to the input value %.4f (was %.4f)\n", mix_input, ct.mix);
            ct.mix = mix_input;
        }
        if(ct.xc_is_hybrid)
        {
            static const double thr_early = [](){ const char *e = std::getenv("RMG_EXX_INNER_THR_EARLY");
                                                  double v = e ? std::atof(e) : 1.0e-5;
                                                  return (v > 0.0) ? std::min(v, 1.0e-3) : 1.0e-5; }();
            Exx_scf->vexx_RMS[ct.exx_steps] = 0.0;
            if(ct.exx_steps)
                ct.adaptive_thr_energy = std::max(1.0e-15,std::min(thr_early, ct.vexx_rms / 1000.0));
            else
                ct.adaptive_thr_energy = thr_early;
        }

        // Each SCF loop (every EXX inner loop, every ionic or MD step) starts again in single precision;
        // within a loop the switch to double is one-way (MgUseDoublePrecision).
        ct.mg_double_latched = false;
        for (ct.scf_steps = 0, ct.scf_converged = false;
                ct.total_scf_steps < ct.max_scf_steps && !ct.scf_converged; ct.scf_steps++, ct.total_scf_steps++)
        {

            /* perform a single self-consistent step */
            step_time = my_crtc ();
            if(ct.forceflag == NSCF)
            {
                ct.scf_converged = Nscf (vxc.data(), vxc_in.data(), vh.data(), vh_in.data(), ct.vh_ext, vnuc.data(), rho.up.data(), rho.dw.data(), rhocore.data(), rhoc.data(), ct.spin_flag, ct.boundaryflag, Kptr, RMSdV);
            }
            else
            {
                double tmix = AutoMix();
                if(tmix != ct.mix && ct.mix > 0.02)
                {
                    bool reset = true;
                    if(ct.scf_accuracy > 1.0e-3)
                    {
                        std::string initfile(ct.outfile);
                        initfile = initfile + std::string("_init");
                        ReadData ((char *)initfile.c_str(), vh.data(), rho.data(), vxc.data(), Kptr);
                        rho.get_oppo();
                    }
                    ct.mix /= 2.0;
                    MixRho(NULL, NULL, NULL, NULL, NULL, NULL, Kptr[0]->ControlMap, reset);
                    RMSdV.clear();
                    dStress.clear();
                    // Only the scf counter restarts; resetting ct.exx_steps here would restart the EXX step count
                    // (no bound from max_exx_steps) and mix up vexx_RMS and etot, which are indexed by it.
                    ct.scf_steps = 0;
                }
                if(ct.mix < 0.02)
                {
                    rmg::printlog ("\nCharge density mixing has fallen below  %10.4f.\n", ct.mix);
                    rmg::printlog ("and usually means something is wrong with the job.\n");
                }

                // Should add a check here for a minimum density mixing to trigger an error
                ct.scf_converged = Scf (vxc_in, vh_in, ct.vh_ext, ct.spin_flag, ct.boundaryflag, Kptr, RMSdV);
            }
            step_time = my_crtc () - step_time;

            // Save data to file for future restart at checkpoint interval if this is a quench run.
            // For Relaxation and molecular dynamics we save at the end of each ionic step.
            if (ct.checkpoint && (ct.scf_steps % ct.checkpoint == 0) )
                WriteRestart (ct.outfile, vh.data(), rho.up.data(), rho.dw.data(), vxc.data(), Kptr);

            /* output the eigenvalues with occupations */
            if (ct.write_eigvals_period && (ct.scf_steps % ct.write_eigvals_period == 0))
            {
                OutputEigenvalues (Kptr, 0, ct.scf_steps);
                rmg::printlog ("\nTotal charge in supercell = %16.8f\n", ct.tcharge);
            }

            /*Perform charge analysis if requested*/
            ChargeAnalysis(rho, Kptr[0]->ControlMap, *Voronoi_charge);

#if PLPLOT_LIBS
            // Generate convergence plots
            PlotConvergence(RMSdV);
#endif

            // Write out progress info
            double elapsed_time = my_crtc() - start_time;
            ProgressTag(step_time, elapsed_time);

            // Clocks differ between ranks, so the stop decision must be collective or
            // ranks that stop and ranks that continue deadlock in the next reduction.
            int time_up = (ct.max_run_seconds > 0.0) && (my_crtc() - ct.time0 > ct.max_run_seconds);
            if(ct.max_run_seconds > 0.0)
                MPI_Allreduce(MPI_IN_PLACE, &time_up, 1, MPI_INT, MPI_MAX, pct.img_comm);
            if(time_up)
            {
                ct.run_time_limit_reached = true;
                rmg::printlog("\n max_run_seconds %.0f reached: writing restart files and stopping.\n", ct.max_run_seconds);
                break;
            }

        }
        /* ---------- end scf loop ---------- */

        if(ct.run_time_limit_reached) break;

        if(ct.BerryPhase)
        {
            Rmg_BP->CalcBP(Kptr);
        }

        etot.push_back(ct.TOTAL);

        // If a hybrid calculation compute vexx
        if(ct.xc_is_hybrid)
        {
            F->start_exx_rmg();
            SetExxOccupations(Kptr, Exx_scf);
            // f1 is fock energy calculated using vexx from previous orbitals and the current orbitals
            f1 = Exx_scf->Exxenergy(Kptr[0]->vexx);
            ct.exx_vexx_mixing_used = ExxMixingFactor(Exx_scf->vexx_RMS, ct.exx_steps);
            bool vexx_float = (fabs(ct.exx_delta) > ct.vexx_fft_threshold);
            if(ct.vexx_fft_precision_switch > 0.0 && vexx_float)
            {
                if(exx_double_start < 0 && ct.exx_steps > 0 &&
                   Exx_scf->vexx_RMS[ct.exx_steps-1] < ct.vexx_fft_precision_switch * ct.exx_convergence_criterion)
                    exx_want_double = true;
                if(exx_want_double && exx_double_start < 0)
                {
                    exx_double_start = ct.exx_steps;
                    rmg::printlog(" EXX outer loop: switching Vexx to double precision FFTs (vexx_rms %.2e)\n",
                                  ct.exx_steps > 0 ? Exx_scf->vexx_RMS[ct.exx_steps-1] : 0.0);
                }
                if(exx_double_start >= 0) vexx_float = false;
            }
            Exx_scf->Vexx(Kptr[0]->vexx, vexx_float);
            // f2 is fock energy calculated using vexx from current orbitals and the current orbitals
            f2 = Exx_scf->Exxenergy(Kptr[0]->vexx);
            // ACE: compress the new exchange vectors into an operator for the inner loop.
            if(ct.exx_ace) { Exx_scf->AceBuild(Kptr[0]->vexx); ct.exx_ace_mix_reset = true; }
            ct.exx_delta = f1 - 0.5*(f2 + f0);
            bool exx_delta_valid = f0_valid;
            f0 = f2;
            f0_valid = true;
            ct.FOCK = exxen + f2 - f1;
            exxen = f2;

            exx_step_time = my_crtc () - exx_step_time;
            exx_elapsed_time = my_crtc() - exx_start_time;

            const double dexx_crit = ct.exx_energy_convergence_criterion;
            double deltaE = 1.0;
            if(ct.exx_steps > 0) deltaE = std::abs(etot[ct.exx_steps] - etot[ct.exx_steps-1]);
            // With an explicit exx_energy_convergence_criterion that test decides: a small change of the total
            // energy between two EXX steps also happens where an oscillating outer loop crosses itself.
            // exx_energy_stop = false turns the energy tests off altogether.
            if(dexx_crit > 0.0 || !ct.exx_energy_stop) deltaE = 1.0;
            // After the switch to double precision the stop tests compare only quantities from the same
            // precision: vexx_rms and exx_delta from the step after the switch on, an energy change from the
            // second step after it (etot of step k comes from the exchange of step k-1), two consecutive
            // energy changes from the third.
            const int ds = exx_double_start;
            const bool same1 = (ds < 0) || (ct.exx_steps >= ds + 1);
            const bool same2 = (ds < 0) || (ct.exx_steps >= ds + 2);
            const bool same3 = (ds < 0) || (ct.exx_steps >= ds + 3);
            if(!same2) deltaE = 1.0;
            // dexx has to stay below the criterion on two consecutive EXX steps: a loop that is still oscillating
            // can pass through a single small dexx.
            bool dexx_below = (dexx_crit > 0.0) && exx_delta_valid && same1 && (std::abs(ct.exx_delta) < dexx_crit);
            bool exx_energy_converged = dexx_below && dexx_below_prev;
            dexx_below_prev = dexx_below;
            // With the ACE operator f1 is evaluated with an operator that already follows the orbitals to first
            // order, and dexx can be orders of magnitude below the energy error (CdTe: dexx 1.7e-9 with the total
            // energy still 6.4e-5 Ha off). With ACE the criterion therefore applies to the total energy alone:
            // two consecutive changes between outer steps below it. This holds with exx_energy_stop = false too.
            if(ct.exx_ace && dexx_crit > 0.0)
            {
                exx_energy_converged = false;
                if(ct.exx_steps >= 2 && same3)
                {
                    double d1 = std::abs(etot[ct.exx_steps] - etot[ct.exx_steps-1]);
                    double d2 = std::abs(etot[ct.exx_steps-1] - etot[ct.exx_steps-2]);
                    exx_energy_converged = (d1 < dexx_crit) && (d2 < dexx_crit);
                }
            }
            // exx_energy_stop: the total energy has converged even if dexx is still above its criterion (the
            // short inner loops near the end relax the orbitals only slowly for their exchange). Two consecutive
            // changes of the total energy below 10x the criterion, with dexx itself within 10x of it, so that
            // an outer loop that is still far off or oscillating does not stop on a crossing.
            bool energy_stop = false;
            if(ct.exx_energy_stop && !ct.exx_ace && dexx_crit > 0.0 && exx_delta_valid && ct.exx_steps >= 2 && same3)
            {
                double d1 = std::abs(etot[ct.exx_steps] - etot[ct.exx_steps-1]);
                double d2 = std::abs(etot[ct.exx_steps-1] - etot[ct.exx_steps-2]);
                energy_stop = (d1 < 10.0 * dexx_crit) && (d2 < 10.0 * dexx_crit) && (std::abs(ct.exx_delta) < 10.0 * dexx_crit);
                if(energy_stop && !exx_energy_converged)
                    rmg::printlog(" EXX outer loop: total energy converged (changes %.2e, %.2e Ha); exx_energy_stop=\"false\" "
                                  "continues until exx_delta is below its criterion\n", d1, d2);
            }
            // vexx_rms is the change of the exchange relative to the previous, mixed one. With a mixing factor
            // other than 1 that is the error of the extrapolation, which can be tiny while the exchange is
            // still changing (Diamond64 with 1.2 stopped 3e-5 Ha short): only exx_delta and the energy tests
            // decide then.
            bool rms_test = (ct.exx_steps == 0) || (ct.exx_vexx_mixing_used == 1.0);
            // With ACE and an energy criterion only the total energy decides.
            if(ct.exx_ace && dexx_crit > 0.0) rms_test = false;
            bool rms_below = rms_test && same1 && (Exx_scf->vexx_RMS[ct.exx_steps] < ct.exx_convergence_criterion);
            bool would_stop = rms_below || deltaE < 1.0e-7 || exx_energy_converged || energy_stop;
            // Adaptive precision: never stop on single precision exchange, switch and continue instead.
            if(would_stop && ct.vexx_fft_precision_switch > 0.0 && vexx_float && ct.exx_steps + 1 < outer_steps)
            {
                exx_want_double = true;
                would_stop = false;
            }
            if(would_stop)
            {
                const char *why = (exx_energy_converged && ct.exx_ace) ? "total energy changes below exx_energy_convergence_criterion on two steps (ACE)" :
                                  exx_energy_converged ? "exx_delta below exx_energy_convergence_criterion on two steps" :
                                  rms_below ? "vexx_rms below exx_convergence_criterion" :
                                  energy_stop ? "total energy converged (exx_energy_stop)" :
                                  "total energy change below 1e-7 Ha";
                rmg::printlog(" EXX outer loop converged: %s\n", why);
                rmg::printlog(" Finished EXX outer loop in %3d exx steps, elapsed time = %6.2f, vexx_rms = %8.2e, exx_delta = %8.2e, total energy = %.*f Ha\n",
                        ct.exx_steps, exx_elapsed_time, Exx_scf->vexx_RMS[ct.exx_steps], ct.exx_delta, ct.exx_ace ? 9 : 6, ct.TOTAL);
                ct.FOCK = f2;
                break;
            }
            else
            {
                rmg::printlog(" Finished EXX inner loop in %3d scf steps, exx step time = %6.2f, vexx_rms = %8.2e, exx_delta = %8.2e, total energy = %.*f Ha\n",
                        ct.scf_steps, exx_step_time, Exx_scf->vexx_RMS[ct.exx_steps], ct.exx_delta, ct.exx_ace ? 9 : 6, ct.TOTAL);
            }
        }

    }
    /* ---------- end exx loop ---------- */
    // Later Vexx calls (exchange integrals for QMC output) replace the exchange.
    ct.exx_vexx_mixing_used = 1.0;


    if(ct.scf_converged)
    {
        if(ct.rms < ct.thr_rms)
        {
            rmg::printlog("\n Convergence criterion reached: potential RMS (%.2e) is lower than threshold (%.2e)\n", ct.rms, ct.thr_rms);
            if (pct.imgpe == 0 && pct.images == 1)
                fprintf(stdout,"\n Convergence criterion reached: potential RMS (%.2e) is lower than threshold (%.2e)\n", ct.rms, ct.thr_rms);
        }
        else if(fabs(ct.scf_accuracy) + ct.scf_accuracy_mag < ct.thr_energy)
        {
            double ev = fabs(ct.scf_accuracy) + ct.scf_accuracy_mag;
            rmg::printlog("\n Convergence criterion reached: Energy variation (%.2e) is lower than threshold (%.2e)\n", ev, ct.thr_energy);
            if (pct.imgpe == 0 && pct.images ==1)
                fprintf(stdout, "\n Convergence criterion reached: Energy variation (%.2e) is lower than threshold (%.2e)", ev, ct.thr_energy);
        }

        rmg::printlog ("\n");
        rmg::printlog ("potential convergence has been achieved. stopping ...\n");

    }
    else
    {
        rmg::printlog("\n Convergence criterion not met but max_scf_steps %d was reached.\n", ct.max_scf_steps);
        if (pct.imgpe == 0 && pct.images ==1)
            fprintf(stdout, "\n Convergence criterion not met but max_scf_steps %d was reached.\n", ct.max_scf_steps);
    }


    rmg::printlog ("\n");
    progress_tag ();

    if(0)
    {
        if(ct.is_gamma)
        {
            FDOpt *Fopt = new FDOpt();

            double *one_orbital = (double *)Kptr[0]->Kstates[0].psi;
            Fopt->Analyze_fft(one_orbital);
            delete Fopt;
        }

    }



    double *v_psi, *vxc_psi;
    int pbasis = Kptr[0]->pbasis;
    v_psi = new double[pbasis];
    vxc_psi = new double[pbasis]();
    int nstates = Kptr[0]->nstates;
    rmg::hvector<OrbitalType> Hcore(ct.num_kpts_pe * nstates * nstates);
    rmg::hvector<OrbitalType> Hcore_kin(ct.num_kpts_pe * nstates * nstates);
    rmg::hvector<OrbitalType> Hcore_localpp(ct.num_kpts_pe * nstates * nstates);

    bool compute_direct = (ct.write_qmcpack_restart ||
            ct.write_qmcpack_restart_localized) && ct.norm_conserving_pp && !ct.run_time_limit_reached;

    double efactor = ct.energy_output_conversion[ct.energy_output_units];
    const char *eunits = ct.energy_output_string[ct.energy_output_units].c_str();
    rmg::printlog ("\nfinal total energy from eig sum = %16.8f %s\n", efactor*ct.TOTAL, eunits);

    // test conditions
    check_tests();

    if(compute_direct)
    {
        double kin_energy=0.0, pseudo_energy= 0.0, total_e = 0.0, E_localpp = 0.0, E_nonlocalpp;
        compute_vxc(rho, rhocore, ct.XC, ct.vtxc, vxc, ct.nspin );

        GetNewRho(Kptr, rho.data());
        rho.get_oppo();

        VhDriver(rho.data(), rhoc.data(), vh.data(), ct.vh_ext, 1.0e-12);

        GetTe (rho, rhocore, rhoc, vh, vxc, Kptr, true);

        GetVtotPsi (v_psi, vnuc.data(), Rmg_G->default_FG_RATIO);
        for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++) {
            Kptr[kpt]->ComputeHcore(v_psi, vxc_psi, &Hcore[kpt*nstates * nstates], &Hcore_kin[kpt*nstates * nstates], &Hcore_localpp[kpt * nstates * nstates]);

            for (int st = 0; st < nstates; st++)
            {
                double occ = Kptr[kpt]->Kstates[st].occupation[0] * Kptr[kpt]->kp.kweight;
                kin_energy += std::real(Hcore_kin[kpt * nstates * nstates + st * nstates + st]) * occ;
                pseudo_energy += std::real(Hcore[kpt * nstates * nstates + st * nstates + st]) * occ;
                E_localpp += std::real(Hcore_localpp[kpt * nstates * nstates + st * nstates + st]) * occ;
            }
        }
        kin_energy = rmg::sum_all(kin_energy, pct.kpsub_comm);
        kin_energy = rmg::sum_all(kin_energy, pct.spin_comm);
        pseudo_energy = rmg::sum_all(pseudo_energy, pct.kpsub_comm);
        pseudo_energy = rmg::sum_all(pseudo_energy, pct.spin_comm);
        E_localpp = rmg::sum_all(E_localpp, pct.kpsub_comm);
        E_localpp = rmg::sum_all(E_localpp, pct.spin_comm);

        pseudo_energy -= kin_energy;
        E_nonlocalpp = pseudo_energy - E_localpp;


        //Kptr[0]->ldaU->Ecorrect
        total_e = kin_energy + pseudo_energy + ct.ES + ct.XC + ct.II + ct.Evdw + ct.ldaU_E + ct.FOCK;
        /* Print contributions to total energies into output file */
        std::vector<double> occs;
        occs.resize(Kptr[0]->nstates);
        for(int i=0;i < Kptr[0]->nstates;i++) occs[i] = Kptr[0]->Kstates[i].occupation[0];
        // The Hartree-Fock energy and integrals written for QMCPACK use the bare Coulomb kernel
        // with a Madelung correction.
        ct.exxdiv_treatment = EXX_DIV_NONE;
        ct.gamma_extrapolation = false;
        Exxbase<OrbitalType> *Exx = NULL;
        Exx = new Exxbase<OrbitalType>(*Kptr[0]->G, *Rmg_halfgrid, *Kptr[0]->L, tempwave, Kptr[0]->nstates, occs.data(),
                Kptr[0]->orbital_storage, ct.exx_mode);
        Exx->UseBareCoulomb();
        if(ct.exx_mode == EXX_LOCAL_FFT)
            Exx->WriteWfsToSingleFile();
        if(ct.qmc_nband == 0) ct.qmc_nband = ct.num_states;
        if(ct.qmc_nband > ct.num_states)
            throw RmgFatalException() << "qmc_nband " << ct.qmc_nband << " is larger than ct.num_states " << ct.num_states << "\n";

        SetExxOccupations(Kptr, Exx);
        Exx->SetHcore(Hcore.data(), Hcore_kin.data(), nstates);
        if(ct.exx_int_flag)
        {
            Exx->Vexx_integrals(ct.exx_int_file);
        }
        ct.exx_fraction = 1.0;
        ct.exx_steps = 0;
        Exx->Vexx(Kptr[0]->vexx, false);
        double E_exchange = Exx->Exxenergy(Kptr[0]->vexx);

        rmg::printlog ("\n@@ TOTAL ENEGY Components \n");
        rmg::printlog ("@@ ION_ION            = %15.6f %s\n", efactor*ct.II, eunits);
        rmg::printlog ("@@ ELECTROSTATIC      = %15.6f %s\n", efactor*ct.ES, eunits);
        rmg::printlog ("@@ EXC                = %15.6f %s\n", efactor*ct.XC, eunits);
        rmg::printlog ("@@ Kinetic            = %15.6f %s\n", efactor*kin_energy, eunits);
        rmg::printlog ("@@ E_localpp          = %15.6f %s\n", efactor*E_localpp, eunits);
        rmg::printlog ("@@ E_nonlocalpp       = %15.6f %s\n", efactor*E_nonlocalpp, eunits);
        if(ct.vdw_corr)
            rmg::printlog ("@@ vdw correction     = %15.6f %s\n", efactor*ct.Evdw, eunits);
        if((ct.ldaU_mode != LDA_PLUS_U_NONE) && (ct.num_ldaU_ions > 0))
            rmg::printlog ("@@ LdaU correction    = %15.6f %s\n", efactor*ct.ldaU_E, eunits);
        rmg::printlog ("final total energy from direct =  %16.8f %s\n", efactor*total_e, eunits);
        ct.TOTAL_DIRECT = total_e;

        double Madelung = MadelungConstant();
        rmg::printlog ("MadelungConstant      =  %16.8f \n", Madelung);

        double vme = 0.5 * ct.nel * Madelung;
        total_e = kin_energy + pseudo_energy + ct.ES + E_exchange + ct.II + ct.Evdw + ct.ldaU_E;
        total_e += vme;
        rmg::printlog ("\n Hartree Fock total energy \n");
        rmg::printlog ("@@ ION_ION            = %15.6f %s\n", efactor*ct.II, eunits);
        rmg::printlog ("@@ ELECTROSTATIC      = %15.6f %s\n", efactor*ct.ES, eunits);
        rmg::printlog ("@@ Exchange           = %15.6f %s\n", efactor*E_exchange, eunits);
        rmg::printlog ("@@ Kinetic            = %15.6f %s\n", efactor*kin_energy, eunits);
        rmg::printlog ("@@ E_localpp          = %15.6f %s\n", efactor*E_localpp, eunits);
        rmg::printlog ("@@ E_nonlocalpp       = %15.6f %s\n", efactor*E_nonlocalpp, eunits);
        rmg::printlog ("@@ Madelung           = %15.6f %s\n", efactor*vme, eunits);
        if(ct.vdw_corr)
            rmg::printlog ("@@ vdw correction     = %15.6f %s\n", efactor*ct.Evdw, eunits);
        if((ct.ldaU_mode != LDA_PLUS_U_NONE) && (ct.num_ldaU_ions > 0))
            rmg::printlog ("@@ LdaU correction    = %15.6f %s\n", efactor*ct.ldaU_E, eunits);
        if(ct.BerryPhase) 
        {
            total_e += Rmg_BP->enthalpy_elec;
            rmg::printlog ("@@ Electric Enthalpy  = %15.6f %s\n", efactor*Rmg_BP->enthalpy_elec, eunits);
        }

        rmg::printlog ("total energy Hartree Fock(+Madelung)      =  %16.8f %s\n", efactor*total_e, eunits);
        rmg::printlog ("\n WARNING: Madelung term should not be included, add it to compare with qmcpack\n" );


        fflush(NULL);
        delete Exx;

    }

    delete [] v_psi;
    delete [] vxc_psi;


    /* output final eigenvalues with occupations */
    OutputEigenvalues (Kptr, 0, ct.scf_steps);
    OutputDos(Kptr);
    if(ct.LOPTICS)
    {
        EpsilonMatrix(Kptr);
    }
    
    rmg::printlog ("\nTotal charge in supercell = %16.8f\n", ct.tcharge);

    // Output RMSdV for convergence analysis
    if(pct.imgpe == 0) {
        // Write out convergence file
        std::string ConvergenceFile(ct.basename);
        ConvergenceFile = ConvergenceFile + ".rmsdv.xmgr";
        mode_t mode = O_CREAT |O_TRUNC |O_RDWR;
        //  if(ct.md_steps > 0) mode = O_RDWR | O_APPEND;
        static int fhand;
        if(!fhand) fhand = open(ConvergenceFile.c_str(), mode, S_IREAD | S_IWRITE);
        if (fhand < 0)
            throw RmgFatalException() <<  "Unable to write file in " << __FILE__ << " at line " << __LINE__ << "\n";
        char tbuf[100];

        int idx = 0;
        snprintf(tbuf, sizeof(tbuf), "@    title \"RMG convergence plot\"\n@    xaxis  label \"SCF steps\"@    yaxis  label \"log10(RMSdV)\"\n");

        for(auto it = RMSdV.begin();it != RMSdV.end();it++) {
            snprintf(tbuf, sizeof(tbuf), "%d %12.6f\n", idx, log10(*it));
            rmg::writefile(fhand, tbuf, strlen(tbuf));
            idx++;
        }

        snprintf(tbuf, sizeof(tbuf), "&\n");

    }

    if(ct.stress)
    {
        bool local_only = false;
        fgobj<double> vtot;
        for(int idx = 0; idx < FP0_BASIS; idx++) vtot[idx] = vh[idx] + vnuc[idx] + vxc[idx];
        Stress<OrbitalType> Stress_cal(Kptr, Rmg_L, *Rmg_G, *fine_pwaves, Atoms, Species, 
                ct.XC, vxc, rho, rhocore, vtot, ct.stress_tensor, local_only);
    }


    /*When running MD, force pointers need to be rotated before calculating new forces */
    if(compute_forces)
    {
        ct.fpt[0] = 0;
        ct.fpt[1] = 1;
        ct.fpt[2] = 2;
        ct.fpt[3] = 3;
        ct.sqrt_interpolation = false;

        spinobj<double> trho;
        trho = rho;
        GetNewRho(Kptr, trho.data());

        allatoms.rotate_forces();
        Force (trho.up.data(), trho.dw.data(), rhoc.data(), vh.data(), vh_in.data(), vxc.data(), vxc_in.data(), vnuc.data(), Kptr);
        /* output the forces */
        if (pct.imgpe == 0)
            write_force ();
        fgobj<double> vtot;
        for(int idx = 0; idx < vtot.pbasis; idx++)
        {
            vtot[idx] = vh[idx] + vxc[idx] + vnuc[idx];
        }

        get_ddd (vtot.data(), vxc.data(), true);

    }


    rmg::printlog (" volume and energy per atom = %18.8f  %18.8f eV\n", Rmg_L.get_omega()*a0_A*a0_A*a0_A/Atoms.size(),ct.TOTAL * Ha_eV/Atoms.size());


    /*Calculate and write dipole moment if requested*/
    if (ct.dipole_moment)
    {
        double dipole[3];
        get_dipole(rho.data(), rhoc.data(), dipole);

        double DEBYE_CONVERSION = 2.54174618772314;

        /*Now we need to convert to debye units */
        if (pct.imgpe==0)
        {
            rmg::printlog("\n\n Dipole moment [Debye]: (%16.8e,%16.8e, %16.8e)", 
                    DEBYE_CONVERSION *dipole[0], 
                    DEBYE_CONVERSION *dipole[1], 
                    DEBYE_CONVERSION *dipole[2]);
        }

    }

    WriteRestart (ct.outfile, vh.data(), rho.up.data(), rho.dw.data(), vxc.data(), Kptr);
    if(ct.wannier90)
    {
        int scdm = ct.wannier90_scdm;
        double scdm_mu = ct.wannier90_scdm_mu;
        double scdm_sigma = ct.wannier90_scdm_sigma;
        int n_wannier = ct.num_wanniers;

        Wannier<OrbitalType> Wan(*Kptr[0]->G, *Kptr[0]->L, "WfsForWannier90/wfs", Kptr[0]->nstates, 
                n_wannier, scdm, scdm_mu, scdm_sigma, Kptr[0]->orbital_storage, Kptr);
        for(int kpt = 0; kpt < ct.num_kpts_pe; kpt++) {
            int kpt_global = kpt + pct.kstart;
            Write_Wfs_forWannier(kpt_global, Kptr[kpt], Wan.exclude_bands, "WfsForWannier90/wfs");
        }
        Wan.AmnMmn("WfsForWannier90/wfs");

    }


    if(ct.verbose) {
        printf("PE: %d  done Quench \n", pct.gridpe);
        fflush(NULL);
    }

    return ct.scf_converged;

}                               /* end quench */


#if PLPLOT_LIBS
void PlotConvergence(std::vector<double> &RMSdV)
{
    if(pct.imgpe == 0) {
        std::vector<double> x;
        std::string ConvergencePlot(ct.basename);
        ConvergencePlot = ConvergencePlot + ".rmsdv.png";
        std::string ConvergenceTitle("RMG convergence:");
        if(ct.scf_converged) {
            ConvergenceTitle = ConvergenceTitle + " quench completed.";
        }
        else {
            ConvergenceTitle = ConvergenceTitle + " quenching electrons.";
        }
        LinePlotLog10y(ConvergencePlot.c_str(), "SCF Steps", "log10(RMS[dV])", ConvergenceTitle.c_str(), x, RMSdV);
    }
}
#endif


void ChargeAnalysis(spinobj<double> &rho, std::unordered_map<std::string, InputKey *>& ControlMap, Voronoi &Voronoi_charge)
{
    /*Perform charge analysis if requested*/
    if (ct.charge_analysis_period)
    {
        if (ct.scf_steps % ct.charge_analysis_period == 0)
        {
            if (Verify("charge_analysis","Voronoi", ControlMap))
            {
                double timex = my_crtc ();
                double *localrho = new double[Atoms.size()];
                if(ct.nspin == 1)
                {
                    Voronoi_charge.LocalCharge(rho.data(), localrho);
                    for(size_t ion = 0; ion < Atoms.size(); ion++)
                        Atoms[ion].partial_charge = Voronoi_charge.localrho_atomic[ion] - localrho[ion];
                }

                if(ct.nspin == 2)
                {
                    double *localrho_up = new double[Atoms.size()];
                    double *localrho_dn = new double[Atoms.size()];
                    Voronoi_charge.LocalCharge(rho.up.data(), localrho_up);
                    Voronoi_charge.LocalCharge(rho.dw.data(), localrho_dn);

                    for (size_t ion = 0, i_end = Atoms.size(); ion < i_end; ++ion)
                    {
                        Atoms[ion].mag = localrho_up[ion]-localrho_dn[ion];
                    }
                    for(size_t ion = 0; ion < Atoms.size(); ion++)
                        Atoms[ion].partial_charge = Voronoi_charge.localrho_atomic[ion] - localrho_up[ion] - localrho_dn[ion];
                    delete [] localrho_up;
                    delete [] localrho_dn;
                }

                if(ct.noncoll)
                {
                    Voronoi_charge.LocalCharge(rho.data(), localrho);
                    for(size_t ion = 0; ion < Atoms.size(); ion++)
                        Atoms[ion].partial_charge = Voronoi_charge.localrho_atomic[ion] - localrho[ion];
                    double *localrho_x = new double[Atoms.size()];
                    double *localrho_y = new double[Atoms.size()];
                    double *localrho_z = new double[Atoms.size()];

                    Voronoi_charge.LocalCharge(rho.cx.data(), localrho_x);
                    Voronoi_charge.LocalCharge(rho.cy.data(), localrho_y);
                    Voronoi_charge.LocalCharge(rho.cz.data(), localrho_z);
                    rmg::printlog("\n@ION  Ion  Species      Magnetization_xyz(Voronoi)\n");
                    for (size_t ion = 0, i_end = Atoms.size(); ion < i_end; ++ion)
                    {
                        ION &Atom = Atoms[ion];
                        SPECIES &AtomType = Species[Atom.species];

                        rmg::printlog ("@ION  %3lu  %4s        %7.3f  %7.3f  %7.3f\n",
                                ion + 1, AtomType.atomic_symbol,localrho_x[ion], localrho_y[ion], localrho_z[ion]);
                    }

                    delete [] localrho_x;
                    delete [] localrho_y;
                    delete [] localrho_z;
                }
                delete [] localrho;

                rmg::printlog("\n Vdd took %f seconds\n", my_crtc () - timex);
            }
            WriteChargeAnalysis();
        }
    }
}

