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

#include <math.h>
#include <float.h>
#include <complex>
#include <iostream>
#include <fstream>
#include <fcntl.h>
#include <sys/stat.h>
#include <algorithm>

#include "const.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "Functional.h"
#include "FiniteDiff.h"
#include "RmgException.h"
#include "RmgTimer.h"
#include "FiniteDiff.h"
#include "rmg_sum_all.h"
#include "RmgParallelFft.h"
#include "transition.h"
#if USE_LIBXC
#include "xc.h"
#endif
#include "rmg_mangling.h"

#define set_dft_from_name       RMG_FC_MODULE(funct,set_dft_from_name,mod_FUNCT,SET_DFT_FROM_NAME)
#define get_dft_name            RMG_FC_MODULE(funct,get_dft_name,mod_FUNCT,GET_DFT_NAME)
#define start_exx               RMG_FC_MODULE(dft_setting_routines,start_exx,mod_FUNCT,START_EXX)
#define stop_exx                RMG_FC_MODULE(dft_setting_routines,stop_exx,mod_FUNCT,STOP_EXX)
#define dft_is_gradient         RMG_FC_MODULE(dft_setting_routines,dft_is_gradient,mod_FUNCT,DFT_IS_GRADIENT)
#define dft_is_meta             RMG_FC_MODULE(dft_setting_routines,dft_is_meta,mod_FUNCT,DFT_IS_META)
#define dft_is_hybrid           RMG_FC_MODULE(dft_setting_routines,dft_is_hybrid,mod_FUNCT,DFT_IS_HYBRID)
#define get_exx_fraction        RMG_FC_MODULE(dft_setting_routines,xclib_get_exx_fraction,mod_FUNCT,GET_EXX_FRACTION)
#define set_exx_fraction        RMG_FC_MODULE(dft_setting_routines,xclib_set_exx_fraction,mod_FUNCT,SET_EXX_FRACTION)
#define set_rmg_epsg_guard      RMG_FC_MODULE(dft_setting_routines,set_rmg_epsg_guard,mod_FUNCT,SET_RMG_EPSG_GUARD)
#define set_rmg_epsg_guard_spin RMG_FC_MODULE(dft_setting_routines,set_rmg_epsg_guard_spin,mod_FUNCT,SET_RMG_EPSG_GUARD_SPIN)
#define igcc_is_lyp             RMG_FC_MODULE(dft_setting_routines,igcc_is_lyp,mod_FUNCT,IGCC_IS_LYP)
#define dft_has_finite_size_correction RMG_FC_MODULE(dft_setting_routines,dft_has_finite_size_correction,mod_FUNCT,DFT_HAS_FINITE_SIZE_CORRECTION)
#define dft_is_nonlocc          RMG_FC_MODULE(funct,dft_is_nonlocc,mod_FUNCT,DFT_IS_NONLOCC)
#define xc_spin                 RMG_FC_MODULE(funct,xc_spin,mod_FUNCT,XC)
#define nlc                     RMG_FC_MODULE(funct,nlc,mod_FUNCT,NLC)
#define xc_gcx                  RMG_FC_GLOBAL(xc_gcx, XC_GCX)
#define xc                      RMG_FC_GLOBAL(xc, XC)
#define xc_metagcx              RMG_FC_GLOBAL(xc_metagcx, XC_METAGCX)
#define xc_lsda                 RMG_FC_MODULE(qe_drivers_lda_lsda,xc_lsda,mod_FUNCT,XC_LSDA)
#define gcx_spin                RMG_FC_MODULE(qe_drivers_gga,gcx_spin,mod_FUNCT,GCX_SPIN)
#define gcc_spin_more           RMG_FC_MODULE(qe_drivers_gga,gcc_spin_more,mod_FUNCT,GCC_SPIN_MORE)
#define gcc_spin                RMG_FC_MODULE(qe_drivers_gga,gcc_spin,mod_FUNCT,GCC_SPIN)
#define tau_xc                  RMG_FC_MODULE(qe_drivers_mgga,tau_xc,mod_FUNCT,TAU_XC)
#define tau_xc_spin             RMG_FC_MODULE(qe_drivers_mgga,tau_xc_spin,mod_FUNCT,TAU_XC_SPIN)
#define get_inlc                RMG_FC_MODULE(funct,get_inlc,mod_FUNCT,GET_INLC)
#define get_gau_parameter       RMG_FC_MODULE(dft_setting_routines,get_gau_parameter,mod_FUNCT,GET_GAU_PARAMETER)
#define set_gau_parameter       RMG_FC_MODULE(dft_setting_routines,set_gau_parameter,mod_FUNCT,SET_GAU_PARAMETER)
#define get_screening_parameter       RMG_FC_MODULE(dft_setting_routines,get_screening_parameter,mod_FUNCT,GET_SCREENING_PARAMETER)
#define set_screening_parameter       RMG_FC_MODULE(dft_setting_routines,set_screening_parameter,mod_FUNCT,SET_SCREENING_PARAMETER)


extern "C" void set_dft_from_name( const char *name, std::size_t len );
extern "C" char *get_dft_name(void);
extern "C" void start_exx(void);
extern "C" void stop_exx(void);
extern "C" bool dft_is_gradient(void);
extern "C" bool dft_is_meta(void);
extern "C" bool dft_is_hybrid(void);
extern "C" double get_exx_fraction(void);
extern "C" void set_exx_fraction(double *frac);
extern "C" void set_rmg_epsg_guard(double *epsg_guard);
extern "C" void set_rmg_epsg_guard_spin(double *epsg_guard_spin);
extern "C" bool igcc_is_lyp(void);
extern "C" bool dft_has_finite_size_correction(void);
extern "C" bool dft_is_nonlocc(void);
extern "C" void xc (int *length, int *i1, int *i2, double *rho, double *ex, double *ec, double *vx, double *vc, bool *gargs);
extern "C" void xc_lsda (int *length, double *rho, double *zeta, double *ex, double *ec, double *vx, double *vc);
extern "C" void tau_xc (int *length, double *arho, double *grho2, double *atau, double *ex,
                        double *ec, double *v1x, double *v2x, double *v3x,
                        double *v1c, double *v2c, double *v3c);
extern "C" void xc_metagcx( int *length, int *ione, int *np, double *rho, double *grhof, 
                   double *ked, double *ex, double *ec, double *v1x, double *v2x, double *v3x,
                   double *v1c, double *v2c, double *v3c, int *gargs );

extern "C" void xc_spin (double *rho, double *zeta, double *ex, double *ec, double *vxup, double *vxdw, double *vcup, double *vcdw);

extern "C" void nlc (double *rho_valence, double *rho_core, int *nspin, double *ec, double *vx, double *vc);
extern "C" void xc_gcx (int *length, int*nspin, double *rho, double *grho, double *sx, double *sc, 
                                  double *v1x, double *v2x, double *v1c, double *v2c, double *v2cud, bool *gargs);
extern "C" void gcx_spin(double *rhoup, double *rhodown, double *grhoup, double *grhodown, double *sx,
                                  double *v1xup, double *v1xdw, double *v2xup, double *v2xdw);
extern "C" void gcc_spin_more( double *arho_up, double *arho_down,  double *grhoup, double *grhodw, double *grhoud,
                                  double *sc, double *v1cup, double *v1cdw, double *v2cup, double *v2cdw, double *v2cud );
extern "C" void gcc_spin( double *arho, double *zeta, double *grh2, double *sc, double *v1cup, double *v1cdw, double *v2c );
extern "C" void tb09cxc(double *rho, double *grho, double *tau, double *ex, double *ec, 
            double *v1x, double *v2x,double *v3x, double *v1c, double *v2c, double *v3c);
extern "C" int get_inlc(void);
extern "C" double get_gau_parameter(void);
extern "C" void set_gau_parameter(double *);
extern "C" double get_screening_parameter(void);
extern "C" void set_screening_parameter(double *);
#if __LIBXC
#define xclib_init_libxc        RMG_FC_MODULE(dft_setting_routines,xclib_init_libxc,mod_FUNCT,XCLIB_INIT_LIBXC)
extern "C" void xclib_init_libxc(int *nspin, int *domag);
#endif

bool Functional::dft_set=false;
bool Functional::exx_started=false;
std::string Functional::saved_dft_name;
double *Functional::vxc2;
double *Functional::v2cud;

double SMALL_CHARGE=1.0e-10;
double SMALL_MAG=1.0e-20;

void CToF_2d(int n, double *a, double *b)
{
    int kk=0;
    for(int i=0;i<3;i++)
    {
      for(int j=0;j < n;j++)b[i + j*3] = a[kk++];
    }
}

// Utility function to convert a c-string to a fixed length fortran string
void CstrToFortran(char* fstring, std::size_t flen, const char* cstring)
{
    std::size_t clen = std::strlen(cstring);
    std::size_t copylen = std::min(clen, flen);

    if (clen > flen)
    {
        // truncation error
    }

    std::copy(cstring, cstring + copylen, fstring);
    std::fill(fstring + copylen, fstring + flen, ' ');
}



Functional::Functional (
            rmg::grid &G,
            Lattice &L,
            TradeImages &T,
            bool gamma_flag)
{
    RmgTimer RT0("5-Functional");
#if __LIBXC
    static bool initialized;
    int domag = false;
    if(ct.nspin >= 2) domag = true;
    if(!initialized)
    {
        xclib_init_libxc(&ct.nspin, &domag);
        initialized = true;
    }
#endif
    this->Grid = &G;
    this->T = &T;
    this->L = &L;
    this->gammaflag = gamma_flag;

    this->fd_order = ct.kohn_sham_fd_order;
    this->pbasis = G.get_P0_BASIS(G.default_FG_RATIO);
    this->N = G.get_GLOBAL_BASIS(G.default_FG_RATIO);

    if(dft_set && dft_is_hybrid() && exx_started) start_exx();
    if(dft_set && dft_is_hybrid() && !exx_started) stop_exx();

    if(this->dft_is_gradient_rmg()) 
    {
        // These are static members so only allocated once
        if(!vxc2) vxc2 = new double[2 * this->pbasis]();
        if(!v2cud) v2cud = new double[this->pbasis]();
    }
}




Functional::~Functional(void)
{


}


void Functional::set_dft_from_name_rmg(char *newdft_name) 
{
    if(!Functional::dft_set) {
        set_dft_from_name(newdft_name, std::strlen(newdft_name) );
        saved_dft_name = newdft_name;
    }
    else {
        std::cout << "Warning! You have attempted to reset the dft type which is a programming error. Ignoring." << std::endl;
    }
    Functional::dft_set = true;
}

const std::string &Functional::get_dft_name_rmg(void)
{
    if(!dft_set) {
        throw RmgFatalException() << "Error! get_dft_name called before dft type was set." << " in " << __FILE__ << " at line " << __LINE__ << "\n";
    }
    return saved_dft_name;
}

void Functional::start_exx_rmg(void)
{
    exx_started = true;
    start_exx();
}

void Functional::stop_exx_rmg(void)
{
    exx_started = false;
    stop_exx();
}

bool Functional::is_exx_active(void)
{
    return exx_started;
}

void Functional::set_dft_from_name_rmg(std::string newdft_name)
{
    if(!Functional::dft_set) {
        set_dft_from_name(newdft_name.c_str(), std::strlen(newdft_name.c_str()) );
        saved_dft_name = newdft_name;
    }
    else {
        std::cout << "Warning! You have attempted to reset the dft type which is a programming error. Ignoring." << std::endl;
    }
    Functional::dft_set = true;
}

bool Functional::dft_is_gradient_rmg(void)
{
    return dft_is_gradient();
}

bool Functional::dft_is_meta_rmg(void)
{
    return dft_is_meta();
}

bool Functional::dft_is_hybrid_rmg(void)
{
    return dft_is_hybrid();
}

double Functional::get_exx_fraction_rmg(void)
{
    return get_exx_fraction();
}

void Functional::set_exx_fraction_rmg(double frac)
{
    set_exx_fraction(&frac);
}

void Functional::set_epsg_guard(double epsg_guard)
{
    set_rmg_epsg_guard(&epsg_guard);
}

void Functional::set_epsg_guard_spin(double epsg_guard_spin)
{
    set_rmg_epsg_guard_spin(&epsg_guard_spin);
}
double Functional::get_gau_parameter_rmg(void)
{
    return get_gau_parameter();
}

void Functional::set_gau_parameter_rmg(double p)
{
    set_gau_parameter(&p);
}

double Functional::get_screening_parameter_rmg(void)
{
    return get_screening_parameter();
}

void Functional::set_screening_parameter_rmg(double p)
{
    set_screening_parameter(&p);
}

bool Functional::igcc_is_lyp_rmg(void)
{
    return igcc_is_lyp();
}

bool Functional::dft_has_finite_size_correction_rmg(void)
{
    return dft_has_finite_size_correction();
}

bool Functional::dft_is_nonlocc_rmg(void)
{
    return dft_is_nonlocc();
}

extern Kpoint<double> **Kptr_g;
void Functional::v_xc(double *rho_in, double *rho_core, double &etxc, double &vtxc, double *v_out, int nspin)
{
    RmgTimer RT0("5-Functional");
    int ione = 1;
    int itwo = 2;
    int ifour = 4;
    const double epsr=1.0e-6;
    bool gargs=false;

    etxc = 0.0;
    vtxc = 0.0;
    for(int ix = 0;ix < nspin*this->pbasis;ix++) v_out[ix] = 0.0;

    double *rho_up=NULL, *rho_dw=NULL;
    double *v_up=NULL, *v_dw=NULL;



    // First get the local exchange and correlation
    RmgTimer *RT2 = new RmgTimer("5-Functional: 1ocal");
    if(nspin==1) {

        double rhonegl=0.0;
        // spin unpolarized  
        fgobj<double> ex, ec, vx, vc;
        int length = ex.pbasis;
        fgobj<double> trho;
        for(int ix=0;ix < this->pbasis;ix++) trho[ix] = rho_in[ix] + rho_core[ix];
        xc ( &length, &ione, &ione, trho.data(), ex.data(), ec.data(), vx.data(), vc.data(), &gargs);
        for(int ir=0;ir < ex.pbasis;ir++)
        {
            v_out[ir] = vx[ir] + vc[ir];
            etxc = etxc + ( ex[ir] + ec[ir])*trho[ir];
            vtxc = vtxc + v_out[ir]*rho_in[ir];
            if(rho_in[ir] < 0.0) rhonegl = rhonegl-rho_in[ir];
        }
    } 
    else if(nspin == 2)
    {
        double etxcl=0.0, vtxcl=0.0;
        // spin polarized
        fgobj<double> ex, ec;
        spinobj<double> vx, vc, trho;

        vx.set(0.0);
        vc.set(0.0);
        ex.set(0.0);
        ec.set(0.0);

        // QE routines expect total charge + magnetization stored sequentially.
        for(int ix=0;ix < this->pbasis;ix++)
            trho.up[ix] = rho_in[ix] + rho_in[ix+this->pbasis] + rho_core[ix];

        // for collinear case, spin up and down are in different processor groups.
        if(pct.spinpe == 0) {
            for(int ix=0;ix < this->pbasis;ix++) trho.dw[ix] = rho_in[ix] - rho_in[ix+this->pbasis];
            rho_up = rho_in;
            rho_dw = &rho_in[this->pbasis];
            v_up = v_out;
            v_dw = &v_out[this->pbasis];
        }
        else {
            for(int ix=0;ix < this->pbasis;ix++) trho.dw[ix] = rho_in[ix+this->pbasis] - rho_in[ix];
            rho_dw = rho_in;
            rho_up = &rho_in[this->pbasis];
            v_dw = v_out;
            v_up = &v_out[this->pbasis];
        }

        int length = this->pbasis;
        xc ( &length, &itwo, &itwo, trho.data(), ex.data(), ec.data(), vx.data(), vc.data(), &gargs);
        for(int ix=0;ix < this->pbasis;ix++)
        {
            double atrho = fabs(trho[ix]);
            if(atrho > SMALL_CHARGE)
            {
                v_up[ix] = vx.up[ix] + vc.up[ix];
                v_dw[ix] = vx.dw[ix] + vc.dw[ix];
                etxcl += (ex[ix] + ec[ix])*trho.up[ix];
                trho.up[ix] -= rho_core[ix];
                vtxcl += ((v_up[ix] + v_dw[ix])*trho.up[ix] +
                          (v_up[ix] - v_dw[ix])*trho.dw[ix] )*0.5;
            }
        }
        etxc += etxcl;
        vtxc += vtxcl;

    }
    else if(nspin == 4)
    {
        double etxcl=0.0, vtxcl=0.0;
        // spin-orbit
        fgobj<double> ex, ec;
        // wrap rho_in and v_out storage with spinobj for convenience
        spinobj<double> vx, vc, rho(rho_in), v(v_out);

        for(int ix=0;ix < this->pbasis;ix++) rho_in[ix] += rho_core[ix];
        xc(&this->pbasis, &ifour, &itwo, rho_in, ex.data(), ec.data(), vx.data(), vc.data(), &gargs);

        for(int ix=0;ix < this->pbasis;ix++)
        {
            double arho = std::abs(rho_in[ix]);
            if(arho < SMALL_CHARGE)
            {
                v.c0[ix] = 0.0;
                v.cx[ix] = 0.0;
                v.cy[ix] = 0.0;
                v.cz[ix] = 0.0;
                continue;
            }

            double vs = 0.5*( vx.up[ix] + vc.up[ix] - vx.dw[ix] - vc.dw[ix]);
            v.c0[ix] = (0.5*( vx.up[ix] + vc.up[ix] + vx.dw[ix] + vc.dw[ix]));
            double vtxc24;
            double amag = sqrt(rho.cx[ix]*rho.cx[ix] + rho.cy[ix]*rho.cy[ix] + rho.cz[ix]*rho.cz[ix]);
            if(amag > SMALL_MAG)
            {
                v.cx[ix] = vs * rho.cx[ix] / amag;
                v.cy[ix] = vs * rho.cy[ix] / amag;
                v.cz[ix] = vs * rho.cz[ix] / amag;
                vtxc24 = v[ix +   this->pbasis] * rho.cx[ix] +
                         v[ix + 2*this->pbasis] * rho.cy[ix] +
                         v[ix + 3*this->pbasis] * rho.cz[ix];
            }
            else
            {
                v.cx[ix] = 0.0;
                v.cy[ix] = 0.0;
                v.cz[ix] = 0.0;
                vtxc24 = 0.0;
            }
            etxcl += arho * (ex[ix] + ec[ix] );
            rho_in[ix]  = rho_in[ix] - rho_core[ix];
            //IF (rho%of_r(ir,1) < 0.D0 )  rhoneg1 = rhoneg1 - rho%of_r(ir,1)
            //IF ( amag / arho  > 1.D0 )  rhoneg2 = rhoneg2 + 1.D0/omega
            vtxcl += vtxc24 + v.c0[ix] * rho_in[ix];
        }
        etxc += etxcl;
        vtxc += vtxcl;
    }
    delete RT2;


    // Next add in any gradient corrections
    RmgTimer *RT3 = new RmgTimer("5-Functional: grad");
    if(nspin == 1) {
        this->gradcorr(rho_in, rho_core, etxc, vtxc, v_out);
    }
    else if(nspin == 2) {
        this->gradcorr_spin(rho_up, rho_dw, rho_core, etxc, vtxc, v_up, v_dw);
    }
    else if(nspin == 4)
    {
        spinobj<double> trho, rho(rho_in), v(v_out), vtmp;
        double mrho;
        vtmp.set(0.0);

        // The gradient correction works on rho_up/dw = (rho +- mu)/2. With mu = |m| the up and down
        // labels swap wherever the magnetization reverses, and |m| has a kink there, so the finite
        // difference gradients and the divergence of the gradient term are wrong in those regions
        // (in Fe for example, where the absolute magnetization exceeds the total). As in QE
        // (compute_ux / compute_rho with segni) a signed magnitude mu = s|m|, s = sign(m.ux), is used
        // when the starting moments of all atoms lie along one axis ux. It is smooth through the nodes
        // and gives exactly the collinear result for a moment along ux. Otherwise s = 1 (|m|).
        double ux[3] = {0.0, 0.0, 0.0};
        bool lsign = false;
        {
            const double *ref = NULL;
            double refnorm = 0.0;
            bool collinear = true;
            for(auto &Atom : Atoms)
            {
                double a[3] = {Atom.init_spin_x, Atom.init_spin_y, Atom.init_spin_z};
                double an = std::sqrt(a[0]*a[0] + a[1]*a[1] + a[2]*a[2]);
                if(an < 1.0e-8) continue;
                if(!ref)
                {
                    ref = &Atom.init_spin_x;
                    refnorm = an;
                    for(int i = 0;i < 3;i++) ux[i] = a[i] / an;
                    continue;
                }
                double cx = a[1]*ux[2] - a[2]*ux[1];
                double cy = a[2]*ux[0] - a[0]*ux[2];
                double cz = a[0]*ux[1] - a[1]*ux[0];
                if(std::sqrt(cx*cx + cy*cy + cz*cz) > 1.0e-6 * an) collinear = false;
            }
            lsign = (ref != NULL) && collinear && (refnorm > 0.0);
        }

        std::vector<double> segni(this->pbasis, 1.0);
        for(int ix = 0; ix < this->pbasis; ix++)
        {
            mrho = rho.cx[ix]*rho.cx[ix] + rho.cy[ix]*rho.cy[ix] + rho.cz[ix]*rho.cz[ix];
            mrho = std::sqrt(mrho);
            if(lsign)
            {
                double proj = rho.cx[ix]*ux[0] + rho.cy[ix]*ux[1] + rho.cz[ix]*ux[2];
                segni[ix] = (proj < 0.0) ? -1.0 : 1.0;
            }
            trho.up[ix] = 0.5*(rho.c0[ix] + segni[ix]*mrho);
            trho.dw[ix] = 0.5*(rho.c0[ix] - segni[ix]*mrho);
        }
        this->gradcorr_spin(trho.up.data(), trho.dw.data(), rho_core, etxc, vtxc, vtmp.up.data(), vtmp.dw.data());
        for(int ix = 0; ix < this->pbasis; ix++)
        {
            double vt = 0.5 * (vtmp.up[ix] + vtmp.dw[ix]);
            // d(E)/d(mu); with mu = s|m|, d(mu)/d(m) = s m/|m|.
            double vd = 0.5 * (vtmp.up[ix] - vtmp.dw[ix]) * segni[ix];

            mrho = rho.cx[ix]*rho.cx[ix] + rho.cy[ix]*rho.cy[ix] + rho.cz[ix]*rho.cz[ix];
            mrho = std::sqrt(mrho);

            v[ix] += vt;

            if(mrho > epsr)
            {
                v.cx[ix] += vd * rho.cx[ix] / mrho;
                v.cy[ix] += vd * rho.cy[ix] / mrho;
                v.cz[ix] += vd * rho.cz[ix] / mrho;
            }
        }

    }
    delete RT3;

    // And finally any non-local corrections
    RmgTimer *RT4 = new RmgTimer("5-Functional: nonlocal");
    if(this->dft_is_nonlocc_rmg()) {
        if(nspin == 4) 
        {
            throw RmgFatalException() << "vdw with noncollinear not programed. " << " in " << __FILE__ << " at line " << __LINE__ << "\n";

        }
        double netxc=0.0, nvtxc=0.0;
        fgobj<double> trho;
        for(int ix=0;ix < this->pbasis;ix++)
        {
            trho[ix] = rho_in[ix] + rho_core[ix];
         }
        if(nspin == 2)
        {
            for(int ix=0;ix < this->pbasis;ix++)
                trho[ix] += rho_in[ix+this->pbasis];
        }
        this->nlc_rmg(trho.data(), rho_core, netxc, nvtxc, v_out);
        vtxc += nvtxc;
        etxc += netxc;
    }
    delete RT4;

    RmgTimer *RT5 = new RmgTimer("5-Functional: FFT filter");
    vtxc = vtxc * L->omega / (double)this->N;
    etxc = etxc * L->omega / (double)this->N;

    vtxc = rmg::sum_all(vtxc, this->T->get_MPI_comm());
    etxc = rmg::sum_all(etxc, this->T->get_MPI_comm());

    if(Rmg_G->default_FG_RATIO > 1)
    {
        // Two spin components go through one complex transform pair
        if(nspin == 2)
            FftFilterPair(v_out, &v_out[pbasis], *fine_pwaves, *coarse_pwaves);
        else
            for(int is = 0; is < nspin; is++)
                FftFilter(&v_out[is*pbasis], *fine_pwaves, *coarse_pwaves, LOW_PASS);
    }
    delete RT5;

}

void Functional::v_xc_meta(double *rho_in, double *rho_core, double &etxc, double &vtxc, double *v, double *ked, int nspin)
{
    double eps8 = 1.0e-8, eps12 = 1.0e-12;
    etxc = 0.0;
    vtxc = 0.0;
    int np = 1;
    int ione = 1, itwo = 2;
    int gargs = false;
    if(nspin == 2) np=3;

    spinobj<double> ke_taur;
    if(nspin == 1)
    {
        fgobj<double> rho, grho2, lrho, d2rho;
        fgobj<double> hx, hy, hz, dh1, dh2, dh3;
        fgobj<double> ex, ec, v1x, v2x, v3x, v1c, v2c, v3c;
        double *gx = new double[3*this->pbasis];
        double *gy = gx + this->pbasis;
        double *gz = gy + this->pbasis;
        double *grhof = new double[3*this->pbasis];
        for(int ix=0;ix < rho.pbasis;ix++)rho[ix] = rho_in[ix] + rho_core[ix];
        ApplyGradient (rho.data(), gx, gy, gz, fd_order, "Fine");
        // Have to convert 2D array to Fortran order for QE routine.
        CToF_2d(this->pbasis, gx, grhof);

        for(int ix=0;ix < this->pbasis;ix++) grho2[ix] = gx[ix]*gx[ix] + gy[ix]*gy[ix] + gz[ix]*gz[ix];

        int length = this->pbasis;
        xc_metagcx( &length, &ione, &np, rho.data(), grhof, ked, 
                   ex.data(), ec.data(), v1x.data(), v2x.data(), v3x.data(),
                   v1c.data(), v2c.data(), v3c.data(), &gargs );

        for(int ix=0;ix < this->pbasis;ix++)
        {
            double arho = std::abs(rho[ix]);
            double atau = ked[ix];
            if ((arho > eps8) && (grho2[ix] > eps12) && (std::abs(atau) > eps8))
            {
                v[ix] +=  (v1x[ix] + v1c[ix]);
                // h contains D(rho*Exc)/D(|grad rho|) * (grad rho) / |grad rho|
                hx[ix] =  (v2c[ix] + v2x[ix])*gx[ix];
                hy[ix] =  (v2c[ix] + v2x[ix])*gy[ix];
                hz[ix] =  (v2c[ix] + v2x[ix])*gz[ix];
                ke_taur[ix] =  (v3x[ix] + v3c[ix]) * 0.5;
                etxc = etxc +  (ex[ix] + ec[ix]); // * segno
                vtxc = vtxc +  (v1x[ix]+v1c[ix])*rho_in[ix];
            }
            else
            {
                v[ix] = 0.0;
                hx[ix] = 0.0;
                hy[ix] = 0.0;
                hz[ix] = 0.0;
                ke_taur[ix] = 0.0;
            }
        }

        // A custom function could speed these three operations up but not sure its worth it
        ApplyGradient (hx.data(), dh1.data(), dh2.data(), dh3.data(), fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             double dh = dh1[ix];
             v[ix] -= dh;
             vtxc -= dh * rho_in[ix];
        }
        ApplyGradient (hy.data(), dh1.data(), dh2.data(), dh3.data(), fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             double dh = dh2[ix];
             v[ix] -= dh;
             vtxc -= dh * rho_in[ix];
        }
        ApplyGradient (hz.data(), dh1.data(), dh2.data(), dh3.data(), fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             double dh = dh3[ix];
             v[ix] -= dh;
             vtxc -= dh * rho_in[ix];
        }

        delete [] grhof;
        delete [] gx;
    }
    else if(nspin == 2)
    {
        fgobj<double> ex, ec;
        spinobj<double> v1x, v2x, v3x, v1c, v3c, trho;
        spinobj<double> rho, grho2, hx, hy, hz;
        fgobj<double> dh, dd1, dd2;
        double *rho_up, *rho_dw, *v_up, *v_dw;
        
        double *gx_up = new double[6*this->pbasis];
        double *gy_up = gx_up + this->pbasis;
        double *gz_up = gy_up + this->pbasis;
        double *gx_dw = gz_up + this->pbasis;
        double *gy_dw = gx_dw + this->pbasis;
        double *gz_dw = gy_dw + this->pbasis;
        double *grhof = new double[6*this->pbasis];
        double *v2c = new double[6*this->pbasis];

        if(pct.spinpe == 0) {
            rho_up = rho_in;
            rho_dw = &rho_in[this->pbasis];
            v_up = v;
            v_dw = &v[this->pbasis];
        }
        else {
            rho_dw = rho_in;
            rho_up = &rho_in[this->pbasis];
            v_dw = v;
            v_up = &v[this->pbasis];
        }
        for(int ix=0;ix < this->pbasis;ix++) trho.up[ix] = rho_up[ix] + 0.5*rho_core[ix];
        for(int ix=0;ix < this->pbasis;ix++) trho.dw[ix] = rho_dw[ix] + 0.5*rho_core[ix];

        ApplyGradient (trho.up.data(), gx_up, gy_up, gz_up, fd_order, "Fine");
        ApplyGradient (trho.dw.data(), gx_dw, gy_dw, gz_dw, fd_order, "Fine");
        CToF_2d(this->pbasis, gx_up, grhof);
        CToF_2d(this->pbasis, gx_dw, grhof+3*this->pbasis);
        int length = this->pbasis;
        xc_metagcx( &length, &itwo, &np, trho.data(), grhof, ked, 
                   ex.data(), ec.data(), v1x.data(), v2x.data(), v3x.data(),
                   v1c.data(), v2c, v3c.data(), &gargs );

        for(int ix=0;ix < this->pbasis;ix++)
        {
            v_up[ix] = v1x.up[ix] + v1c.up[ix];
            v_dw[ix] = v1x.dw[ix] + v1c.dw[ix];

            // h contains D(rho*Exc)/D(|grad rho|) * (grad rho) / |grad rho|
            hx.up[ix] =  gx_up[ix]*v2x.up[ix] + v2c[0 + ix*3];
            hy.up[ix] =  gy_up[ix]*v2x.up[ix] + v2c[1 + ix*3];
            hz.up[ix] =  gz_up[ix]*v2x.up[ix] + v2c[2 + ix*3];
            hx.dw[ix] =  gx_dw[ix]*v2x.dw[ix] + v2c[0 + ix*3 + 3*this->pbasis];
            hy.dw[ix] =  gy_dw[ix]*v2x.dw[ix] + v2c[1 + ix*3 + 3*this->pbasis];
            hz.dw[ix] =  gz_dw[ix]*v2x.dw[ix] + v2c[2 + ix*3 + 3*this->pbasis];

            ke_taur.up[ix] = (v3x.up[ix] + v3c.up[ix]) * 0.5;
            ke_taur.dw[ix] = (v3x.dw[ix] + v3c.dw[ix]) * 0.5;
            etxc = etxc +  (ex[ix] + ec[ix]);
            vtxc = vtxc +  (v1x.up[ix]+v1c.up[ix])*rho_up[ix] +
                           (v1x.dw[ix]+v1c.dw[ix])*rho_dw[ix];

        }

        // A custom function could speed these three operations up but not sure its worth it
        ApplyGradient<double> (hx.up.data(), dh.data(), NULL, NULL, fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             v[ix] -= dh[ix];
             vtxc -= dh[ix] * rho[ix];
        }
        ApplyGradient<double> (hy.up.data(), NULL, dh.data(), NULL, fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             v[ix] -= dh[ix];
             vtxc -= dh[ix] * rho[ix];
        }
        ApplyGradient<double> (hz.up.data(), NULL, NULL, dh.data(), fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             v[ix] -= dh[ix];
             vtxc -= dh[ix] * rho[ix];
        }

        ApplyGradient<double> (hx.dw.data(), dh.data(), NULL, NULL, fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             v[ix+this->pbasis] -= dh[ix];
             vtxc -= dh[ix] * rho[ix+this->pbasis];
        }
        ApplyGradient<double> (hy.dw.data(), NULL, dh.data(), NULL, fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             v[ix+this->pbasis] -= dh[ix];
             vtxc -= dh[ix] * rho[ix+this->pbasis];
        }

        ApplyGradient<double> (hz.dw.data(), NULL, NULL, dh.data(), fd_order, "Fine");
        for(int ix=0;ix < rho.pbasis;ix++)
        {
             v[ix+this->pbasis] -= dh[ix];
             vtxc -= dh[ix] * rho[ix+this->pbasis];
        }

        get_rho_oppo(v, &v[this->pbasis]);

        delete [] v2c;
        delete [] grhof;
    } 


    vtxc = vtxc * L->omega / (double)this->N;
    etxc = etxc * L->omega / (double)this->N;

    vtxc = rmg::sum_all(vtxc, this->T->get_MPI_comm());
    etxc = rmg::sum_all(etxc, this->T->get_MPI_comm());

    if(Rmg_G->default_FG_RATIO > 1)
    {
        int wf_pbasis = Rmg_G->get_P0_BASIS(1);
        for(int is = 0; is < nspin; is++)
        {
            FftFilter(&v[is*pbasis], *fine_pwaves, *coarse_pwaves, LOW_PASS);
            GetVtotPsi (&ke_taur_wf[is*wf_pbasis], 
                        ke_taur.data() + is*pbasis, Rmg_G->default_FG_RATIO);
        }
    }
}

// Applies non-local corrections for the correlation
void Functional::nlc_rmg(double *rho, double *rho_core, double &etxc, double &vtxc, double *v)
{
    int inlc = get_inlc();

    // No non-local correction just return
    if(inlc == 0) return;

    // inlc == 1 corresponds to vdW-DF1 and is the only one programmed currently
    if(inlc == 1) {
        Vdw *vdw = new Vdw (*this->Grid, *this->L, *this->T, 1, rho, rho_core, etxc, vtxc, v, this->gammaflag);
        delete vdw;
    }
    else {
        throw RmgFatalException() << "Non-local correlation correction type not programmed" << " in " << __FILE__ << " at line " << __LINE__ << "\n";

    }

}

// Applies any gradient corrections
void Functional::gradcorr(double *rho, double *rho_core, double &etxc, double &vtxc, double *v)
{
    if(!this->dft_is_gradient_rmg()) return;

    int ione = 1;
    double etxcgc = 0.0;
    double vtxcgc = 0.0;
    bool gargs = false;

    fgobj<double> rhoout, sx, sc, v1x, v2x, v1c, v2c, dh;
    double *grho = new double[3*this->pbasis]();
    double *gx = grho;
    double *gy = gx + this->pbasis;
    double *gz = gy + this->pbasis;
    double *grhof = new double[3*this->pbasis]();
    double *vxc2 = this->vxc2;

    // Get rho plus rhocore
    for(int ix=0;ix < this->pbasis;ix++) rhoout[ix] = rho[ix] + rho_core[ix];

    // calculate the gradient of rho + rho_core
    RmgTimer *RT2 = new RmgTimer("5-Functional: grad: apply gradient");
    ApplyGradient (rhoout.data(), gx, gy, gz, fd_order, "Fine");
    //FftGradientFine(rhoout.data(), gx, gy, gz);
    delete RT2;

    // Have to convert 2D array to Fortran order for QE routine.
    RmgTimer *RT4 = new RmgTimer("5-Functional: grad: gcx");
    CToF_2d(this->pbasis, grho, grhof);
    double *v2dummy=NULL;
    xc_gcx( &this->pbasis, &ione, rhoout.data(), grhof, sx.data(), sc.data(), v1x.data(),
            v2x.data(), v1c.data(), v2c.data(), v2dummy, &gargs);

    for(int k=0;k < this->pbasis;k++)
    {
        // ... first term of the gradient correction : D(rho*Exc)/D(rho)
        v[k] += v1x[k] + v1c[k];
        //  used later for second term of the gradient correction
        vxc2[k] = ( v2x[k] + v2c[k] );
        vtxcgc += (v1x[k] + v1c[k]) * (rhoout[k] - rho_core[k]);
        etxcgc += sx[k] + sc[k];
    } 
    delete RT4;

    // 
    // ... second term of the gradient correction :
    // ... \sum_alpha (D / D r_alpha) ( D(rho*Exc)/D(grad_alpha rho) )
    //
    // It is evaluated as the divergence of h = vxc2 * grad(rho), as in gradcorr_spin and in the
    // meta-GGA path, and not in the expanded form grad(vxc2).grad(rho) + vxc2*lap(rho). The expanded
    // form needs grad(vxc2), and vxc2 is not smooth: gcxc sets it to 0 at points cut by the density and
    // gradient thresholds (|grad rho|^2 <= 1e-10 at critical points of the density, e.g. bond centres)
    // and, for screened hybrids, to the short-range term there. The finite-difference grad(vxc2) then
    // spreads a spike from every cut point to its neighbours, so the expanded form was skipped at points
    // with rho <= 1e-6 or |grad rho|^2 <= 1e-10, which is not consistent with the energy. For HSE the cut
    // set changes from one SCF step to the next (rounding noise in the gradient at symmetric points) and
    // the potential jumped with it: unpolarized HSE did not converge in the EXX loop for Diamond8.
    // h is continuous through the cut points (grad rho is ~0 there), so the divergence form needs no
    // test and gives unpolarized results equal to spin-polarized ones at zero moment.
    RmgTimer *RT5 = new RmgTimer("5-Functional: grad: apply gradient");
    double *hx = grhof;
    double *hy = hx + this->pbasis;
    double *hz = hy + this->pbasis;
    for(int ix=0;ix < this->pbasis;ix++) {
        hx[ix] = vxc2[ix] * gx[ix];
        hy[ix] = vxc2[ix] * gy[ix];
        hz[ix] = vxc2[ix] * gz[ix];
    }

    double vtxcgc_1 = 0.0;
    ApplyGradient<double> (hx, dh.data(), NULL, NULL, fd_order, "Fine");
    for(int ix=0;ix < this->pbasis;ix++) {
        v[ix] -= dh[ix];
        vtxcgc_1 -= rho[ix] * dh[ix];
    }
    ApplyGradient<double> (hy, NULL, dh.data(), NULL, fd_order, "Fine");
    for(int ix=0;ix < this->pbasis;ix++) {
        v[ix] -= dh[ix];
        vtxcgc_1 -= rho[ix] * dh[ix];
    }
    ApplyGradient<double> (hz, NULL, NULL, dh.data(), fd_order, "Fine");
    for(int ix=0;ix < this->pbasis;ix++) {
        v[ix] -= dh[ix];
        vtxcgc_1 -= rho[ix] * dh[ix];
    }
    delete RT5;

    vtxc = vtxc + vtxcgc + vtxcgc_1;
    etxc = etxc + etxcgc;

    delete [] grhof;
    delete [] grho;

}

// Applies gradient corrections for spin case
void Functional::gradcorr_spin(double *rho_up, double *rho_down, double *rho_core, double &etxc, double &vtxc, double *v_up, double *v_down)
{
    if(!this->dft_is_gradient_rmg()) return;

    int itwo = 2;
    bool gargs = false;
    double etxcgc = 0.0;
    double vtxcgc = 0.0;

    //const double epsr=1.0e-6;
    //const double epsg = 1.0e-10;
    //double epsg_guard = ct.epsg_guard;

    double *grho_up = new double[6*this->pbasis];
    double *grho_down = grho_up + 3*this->pbasis;
    double *vxc2_up = this->vxc2;
    double *vxc2_down = vxc2_up + this->pbasis;
    double *v2cud = this->v2cud;
    double *rhoout_up = new double[this->pbasis];
    double *rhoout_down = new double[this->pbasis];

    double *gx_up = grho_up;
    double *gy_up = gx_up + this->pbasis;
    double *gz_up = gy_up + this->pbasis;
    double *gx_down = grho_down;
    double *gy_down = gx_down + this->pbasis;
    double *gz_down = gy_down + this->pbasis;

    // Get rho plus rhocore
    for(int ix=0;ix < this->pbasis;ix++) rhoout_up[ix] = rho_up[ix] + 0.5*rho_core[ix];
    for(int ix=0;ix < this->pbasis;ix++) rhoout_down[ix] = rho_down[ix] + 0.5*rho_core[ix];

    // calculate the gradient of rho + rho_core up
    RmgTimer *RT2 = new RmgTimer("5-Functional: grad: apply gradient");
    ApplyGradient (rhoout_up, gx_up, gy_up, gz_up, fd_order, "Fine");
    ApplyGradient (rhoout_down, gx_down, gy_down, gz_down, fd_order, "Fine");

    delete RT2;

    RmgTimer *RT3 = new RmgTimer("5-Functional: grad: gcx");
    fgobj<double> ex, ec;
    spinobj<double> v1x, v2x, v1c, v2c, trho;

    // QE routines expect total charge + magnetization stored sequentially.
    for(int ix=0;ix < this->pbasis;ix++) trho.up[ix] = rhoout_up[ix];
    for(int ix=0;ix < this->pbasis;ix++) trho.dw[ix] = rhoout_down[ix];

    double *grhof = new double[6*this->pbasis]();
    CToF_2d(this->pbasis, gx_up, grhof);
    CToF_2d(this->pbasis, gx_down, grhof + 3*this->pbasis);
    xc_gcx(&this->pbasis, &itwo, trho.data(), grhof, ex.data(), ec.data(),
            v1x.data(), v2x.data(), v1c.data(), v2c.data(), v2cud, &gargs);
    delete [] grhof;
    delete RT3;

    RmgTimer *RT4 = new RmgTimer("5-Functional: grad: libxc");
///#pragma omp parallel for reduction(+:etxcgc,vtxcgc)
    for(int k=0;k < this->pbasis;k++) {
        //double arho_up = fabs(rhoout_up[k]);
        //double arho_down = fabs(rhoout_down[k]);
        //double arho = arho_up + arho_down;
        //double grho2[2];
        //grho2[0] = gx_up[k]*gx_up[k] + gy_up[k]*gy_up[k] + gz_up[k]*gz_up[k];
        //grho2[1] = gx_down[k]*gx_down[k] + gy_down[k]*gy_down[k] + gz_down[k]*gz_down[k];

//        if((arho_up > epsr) && (arho_down > epsr) && (grho2[0] > epsg) && (grho2[1] > epsg))
        {

            // first term of the gradient correction : D(rho*Exc)/D(rho)
            v_up[k] += (v1x.up[k] + v1c.up[k]);
            v_down[k] += ( v1x.dw[k] + v1c.dw[k]);

            vtxcgc += (v1x.up[k] + v1c.up[k]) * ( rhoout_up[k] - 0.5*rho_core[k]);
            vtxcgc += (v1x.dw[k] + v1c.dw[k]) * ( rhoout_down[k] - 0.5*rho_core[k]);
            etxcgc += (ex[k] + ec[k]);

            //  used later for second term of the gradient correction
            vxc2_up[k] = (v2x.up[k] + v2c.up[k]);
            vxc2_down[k] = (v2x.dw[k] + v2c.dw[k]);
        }

    }

    delete [] rhoout_down;
    delete [] rhoout_up;

    double *h = new double[6*this->pbasis]();
#if 1

    double *hx_up = h;
    double *hy_up = h + this->pbasis;
    double *hz_up = h + 2* this->pbasis;
    double *hx_dw = h + 3* this->pbasis;
    double *hy_dw = h + 4* this->pbasis;
    double *hz_dw = h + 5* this->pbasis;

#pragma omp parallel for 
    for(int k=0;k < this->pbasis;k++) {
        hx_up[k] = vxc2_up[k] * gx_up[k] + v2cud[k] * gx_down[k];
        hy_up[k] = vxc2_up[k] * gy_up[k] + v2cud[k] * gy_down[k];
        hz_up[k] = vxc2_up[k] * gz_up[k] + v2cud[k] * gz_down[k];
        hx_dw[k] = vxc2_down[k] * gx_down[k] + v2cud[k] * gx_up[k];
        hy_dw[k] = vxc2_down[k] * gy_down[k] + v2cud[k] * gy_up[k];
        hz_dw[k] = vxc2_down[k] * gz_down[k] + v2cud[k] * gz_up[k];
    }

    // second term of the gradient correction
    RmgTimer *RT5 = new RmgTimer("5-Functional: grad: apply gradient");
    ApplyGradient (hx_up, gx_up, gy_up, gz_up, fd_order, "Fine");
    ApplyGradient (hx_dw, gx_down, gy_down, gz_down, fd_order, "Fine");
#pragma omp parallel for 
    for(int k=0;k < this->pbasis;k++) {
        v_up[k] -= gx_up[k];
        v_down[k] -= gx_down[k];
    }


    ApplyGradient (hy_up, gx_up, gy_up, gz_up, fd_order, "Fine");
    ApplyGradient (hy_dw, gx_down, gy_down, gz_down, fd_order, "Fine");
#pragma omp parallel for 
    for(int k=0;k < this->pbasis;k++) {
        v_up[k] -= gy_up[k];
        v_down[k] -= gy_down[k];
    }

    ApplyGradient (hz_up, gx_up, gy_up, gz_up, fd_order, "Fine");
    ApplyGradient (hz_dw, gx_down, gy_down, gz_down, fd_order, "Fine");
#pragma omp parallel for 
    for(int k=0;k < this->pbasis;k++) {
        v_up[k] -= gz_up[k];
        v_down[k] -= gz_down[k];
    }
    delete RT5;

#endif
    vtxc = vtxc + vtxcgc;
    etxc = etxc + etxcgc;
    delete RT4;

    delete [] h;
    delete [] grho_up;
}

void Functional::stress_vdW_DF (double *rho, double *rho_core, int nspin, double *sigma)
{
   int inlc = get_inlc();
        
    // No non-local correction just return
    if(inlc == 0) return;
    
    // inlc == 1 corresponds to vdW-DF1 and is the only one programmed currently
    if(inlc == 1) {
        double etxc, vtxc;
        double *v = new double[this->pbasis];
        Vdw *vdw = new Vdw (*this->Grid, *this->L, *this->T, 1, rho, rho_core, etxc, vtxc, v, this->gammaflag);
        vdw->stress_vdW_DF(rho, rho_core, nspin, sigma);
        delete vdw;
    }
    else { 
        throw RmgFatalException() << "Non-local correlation correction type not programmed" << " in " << __FILE__ << " at line " << __LINE__ << "\n";
    
    }

}

extern "C" const char *c_get_dft_name(void)
{
    return Functional::saved_dft_name.c_str();
}
