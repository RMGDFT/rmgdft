#pragma once
#ifndef RMG_rmg_tddft_orbital_h
#define RMG_rmg_tddft_orbital_h

#include <complex>
#include <string>
#include <vector>
#include "GridObject.h"
#include "transition.h"
#include "const.h"
#include "State.h"
#include "Kpoint.h"

namespace rmg
{
    // Real time TDDFT in which the occupied orbitals themselves are propagated on the wavefunction
    // grid with the Crank-Nicolson propagator. This is different from rmg::tddft, which propagates a
    // density matrix expanded in the ground state orbitals: there is no basis of ground state
    // orbitals here and no unoccupied states are needed.
    //
    //    (1 + i dt/2 H) psi(t+dt) = (1 - i dt/2 H) psi(t),     H = [H(t) + H(t+dt)]/2
    //
    // H(t+dt) depends on psi(t+dt) so each step is iterated to self consistency.
    class tddft_orbital {

    public:
        typedef std::complex<double> cplx;

        tddft_orbital(spinobj<double> &vxc,
                      fgobj<double> &vh,
                      fgobj<double> &vnuc,
                      spinobj<double> &rho,
                      fgobj<double> &rhocore,
                      fgobj<double> &rhoc,
                      Kpoint<cplx> **Kptr);
        ~tddft_orbital(void);
        void run(void);

    private:
        // Everything that is stored per k-point
        struct kdata
        {
            cplx *psi = NULL;             // psi(t)
            cplx *psi_new = NULL;         // psi(t+dt)
            std::vector<double> occ;      // occupations of the propagated orbitals
            std::vector<double> occ_gs;   // ground state occupations of the same orbitals
            std::vector<double> kin;      // kinetic energy operator in reciprocal space
            double eref = 0.0;            // zero of energy used by the propagator
            int nprop = 0;                // number of orbitals propagated
            FILE *occ_fi = NULL;
        };

        void check_input(void);
        void setup_kinetic(int kpt);
        void apply_h(int kpt, int n, cplx *psi, cplx *hpsi, double *v, double vecp);
        void add_velocity(int kpt, int n, cplx *psi, cplx *hpsi, double scale);
        void precondition(int kpt, int n, cplx *in, cplx *out, double vbar);
        int  solve(int kpt, int n, cplx *b, cplx *x, double *v, double vecp, double &max_res);
        void dots(int n, cplx *a, cplx *b, cplx *result);
        void propagate(int kpt, double *v, double vecp, int &iters, double &max_res);
        void update_density(bool use_new);
        void update_potential(double *v);
        void compute_current(double *current);
        double norm_error(void);
        void write_occupations(int kpt, double time);
        void write_checkpoint(int steps);
        int  read_checkpoint(void);
        std::string checkpoint_name(int kpt);

        spinobj<double> &vxc;
        fgobj<double> &vh;
        fgobj<double> &vnuc;
        spinobj<double> &rho;
        fgobj<double> &rhocore;
        fgobj<double> &rhoc;
        Kpoint<cplx> **Kptr;

        // Ground state quantities. Potentials are updated from their change with respect to these.
        spinobj<double> rho_ground;
        spinobj<double> vxc_ground;
        fgobj<double> vh_ground, vh_dipole, vh_dipole_ground;
        wfobj<double> v_ground;

        std::vector<kdata> kd;
        std::vector<double> v_kick;       // potential of an electric field or point charge kick
        std::vector<double> v_0, v_m1;    // local potential at t and t-dt on the wavefunction grid

        // Work space for one block of orbitals in the linear solver
        int block = 0;
        cplx *work = NULL;
        std::vector<cplx> fft_buf;

        double dt;
        double total_time = 0.0;
        double dipole_tot[3] = {0.0, 0.0, 0.0};
        int pbasis, FP0_BASIS, first;
        int pre_steps = 0;
        bool is_root;
        FILE *out_fi = NULL;
    };
}

#endif
