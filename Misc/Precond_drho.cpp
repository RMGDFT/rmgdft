#include <iostream>     // std::cout
#include <algorithm>    // std::rotate
#include <vector>       // std::vector
#include <math.h>       // std::vector
#include <mpi.h>       // std::vector
#include "blas.h"
#include "rmg_reduce.h"
#include "transition.h"
#include "RmgParallelFft.h"
#include "RmgException.h"

static void Precond_drho_one(double *drho);

// Collinear spin: each spin group holds its own density residual. The Kerker/Resta factor damps long
// wavelength charge sloshing driven by the Hartree term; the magnetization has no Hartree term, and damping
// it only slows down long wavelength magnetization (ferromagnets, slowly varying moments). So split the
// residual into charge and magnetization with the partner spin rank, precondition the charge only and
// recombine. Noncollinear: only the charge component is preconditioned. RMG_PRECOND_MAG=1 restores the old
// behavior (every component preconditioned).
void Precond_drho(double *drho)
{
    static const bool precond_mag = [](){ const char *e = std::getenv("RMG_PRECOND_MAG");
                                          return e && std::atoi(e) != 0; }();
    size_t pbasis = fine_pwaves->pbasis;
    if(!precond_mag && ct.nspin == 2 && !ct.AFM)
    {
        std::vector<double> other(pbasis), c(pbasis);
        MPI_Status status;
        int tag = pct.kpsub_rank * pct.grid_npes + pct.gridpe;
        int send_tag = pct.spinpe * pct.pe_kpoint * pct.grid_npes + tag;
        int recv_tag = (pct.spinpe+1)%2 * pct.pe_kpoint * pct.grid_npes + tag;
        MPI_Sendrecv(drho, (int)pbasis, MPI_DOUBLE, (pct.spinpe+1)%2, send_tag,
                     other.data(), (int)pbasis, MPI_DOUBLE, (pct.spinpe+1)%2, recv_tag, pct.spin_comm, &status);
        for(size_t i = 0;i < pbasis;i++) c[i] = drho[i] + other[i];
        Precond_drho_one(c.data());
        // own = (charge + magnetization)/2 with magnetization = own - other, on either spin group.
        for(size_t i = 0;i < pbasis;i++) drho[i] = 0.5 * (c[i] + (drho[i] - other[i]));
        return;
    }
    if(!precond_mag && ct.nspin == 4)
    {
        Precond_drho_one(drho);
        return;
    }
    for(int is = 0; is < ct.noncoll_factor * ct.noncoll_factor; is++) Precond_drho_one(&drho[is*pbasis]);
}

// Precondition one density component of fine_pwaves->pbasis points.
static void Precond_drho_one(double *drho)
{

    // Kerker preconditioning parameter q0 in unit of au^-1;
    double q0 = ct.drho_q0;
    double tpiba = 2.0 * PI / Rmg_L.celldm[0];
    double tpiba2 = tpiba * tpiba;

    double beta = ct.resta_beta;
    if(beta == 0.0)
    {
        beta = Rmg_L.celldm[0] * std::max(Rmg_L.celldm[1], Rmg_L.celldm[2]);
    }

    double ktf = std::pow(3.0 * PI * ct.nel / Rmg_L.get_omega(), 1.0/3.0);
    double kappa = sqrt(ktf / PI) / 2.0;
    double gamma = sinh(kappa*beta) / kappa / beta;
    size_t pbasis = fine_pwaves->pbasis;
    std::vector<std::complex<double>> c_fm;
    c_fm.resize(pbasis);

    //printf("GGGGGG  %14.8e  %14.8e  %14.8e  %14.8e\n",ktf, beta, kappa, gamma); 
    const int is = 0;
    {
        for(size_t ig=0; ig < pbasis; ig++) c_fm[ig] = std::complex<double>(drho[is*pbasis + ig], 0.0);
        fine_pwaves->FftForward(c_fm.data(), c_fm.data());

        if(ct.drho_precond_type == PRECOND_RESTA)
        {
            for(size_t ig=0;ig < pbasis;ig++) {
                double g2 = fine_pwaves->gmags[ig] * tpiba2;
                if( g2 < 1.0e-5) g2 =  tpiba2;

                double a1 = kappa*kappa*sin(sqrt(g2)*beta);
                double a2 = gamma*sqrt(g2)*beta;
                double alpha = a1/a2 + g2;
                alpha = alpha / (g2 + kappa*kappa);
                c_fm[ig] = c_fm[ig] * alpha;
            }
        }
        else
        {
            for(size_t ig=0;ig < pbasis;ig++) {
                // drho is the charge density difference, sums of them always equal to zero
                // so there is no G= 0 term.
                // it is not true for spin polarized case or rho_x(yz) in SOC 
                // so we choose the smallest g2 for G=0 term
                double g2 = fine_pwaves->gmags[ig] * tpiba2;
                if( g2 < 1.0e-5) g2 =  tpiba2;

                double alpha = g2/(g2+ q0 * q0);
                c_fm[ig] = c_fm[ig] * alpha;
                // if(!fine_pwaves->gmask[ig]) c_fm[ig]  = 0.0;
                //c_fm[ig] = c_fm[ig] * g2/(g2+this->ktf * this->ktf);
            }
        }

        fine_pwaves->FftInverse(c_fm.data(), c_fm.data());
        for(size_t i = 0;i < pbasis;i++) drho[is*pbasis + i] = std::real(c_fm[i])/(double)fine_pwaves->global_basis;
    }
}
