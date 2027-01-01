#pragma once
#ifndef RMG_SPECIES_H
#define RMG_SPECIES_H 1

#include "Pw.h"
#include <vector>
#include "Atomic.h"
#include "const.h"
#include "GaussianECP.h"

#include <boost/functional/hash.hpp>
#include <unordered_map>

// Used for managing the USPP augmentation functions
inline int lm_key(int l,int m) {return l*l + m;}
inline size_t qnm_key(int i, int j, int l) {return (size_t)(((size_t)i << 16) + ((size_t)j << 8) + (size_t)l);}
inline size_t qij_key(int i, int j) {return (size_t)(((size_t)i << 8) + ((size_t)j));}
inline int qnm_ival(size_t key) {return (int)(key >> 16);}
inline int qnm_jval(size_t key) {return (int)((key >> 8) & 255);}
inline int qnm_lval(size_t key) {return (int)(key & 255);}


// SPECIES inherits Atomic
class SPECIES : Atomic
{

private:
    void Init_fcoef(std::complex<double> *Umm, int tot_LM);
    void InitUmm(int lmax, std::complex<double> *Umm);
    void InitDelocalizedWeight (void);
    void InitLocalizedWeight (void);
    void InitLocalizedWeight_xyz (void);
    void InitDelocalizedOrbital(void);
    void InitLocalizedOrbital(void);

public:
    void Init_ddd0_so(void);
    void InitSpinOrbit (void);
    void InitPseudo (Lattice &L, rmg::grid *G, bool write_flag);
    void InitSemilocalBessel (void);
    void InitGaussianECP (Lattice &L);
    void InitGaussianECP_g (void);
    void InitWeights(bool localize)
    {
        if(localize)
            this->InitLocalizedWeight();
        else
            this->InitDelocalizedWeight();
    }
    void InitOrbitals(bool localize)
    {
        if(localize == LOCALIZED)
            this->InitLocalizedOrbital();
        else
            this->InitDelocalizedOrbital();
    }
    
    

    /* Index for back referencing if needed from iterators */
    unsigned index;

    /* Text header with extra information. For UPF pseudopotentials it is the PP_INFO node */
    std::string INFO;

    /* pseudopotential filename */
    std::string pseudo_filename;

    /* upf generated and author strings */
    std::string generated;
    std::string author;

    /* Pseudopotential file format. Types are UPF (0) and XML (QMC) (1) */
    int ftype;

    /* Grid type, 0=log, 1=linear */
    int gtype;

    /** Description of the species (e.g Atomic carbon generated using 
     * hamann's code with  rcs=0.80 rcp=0.85 bohr
     */
    std::string description;

    /** Atomic number */
    int atomic_number;

    /** Atomic symbol */
    char *atomic_symbol;

    /** Atomic mass */
    double atomic_mass;

    /** Norm conserving pp flag */
    int is_norm_conserving;

    /** semi-local pp flag */
    int is_semi_local;

    /** Gaussian semilocal ecp (e.g. ccECP) that is evaluated in closed form */
    bool is_gaussian_ecp = false;
    GaussianECP ecp;
    std::vector<EcpChannel> ecp_channels;

    /** is included in ldaU projections */
    bool is_ldaU;

    int is_spinorb;

    /** Number of ldaU orbitals */
    int num_ldaU_orbitals;

    /** ldaU l value */
    int ldaU_l;
    std::string ldaU_label;

    // Hubbard U and J
    double Hubbard_U;
    double Hubbard_J[3];
    
    // max L for lda+U is f orbitals so the ldaU_m = 7
    boost::multi_array<double, 4> u_matrix;

    /** Number of valence electrons */
    double zvalence;

    // Exchange correlation string as read from UPF or XML pseudopotential format
    std::string functional;

    // Exchange correlation type string as read from XML pseudopotential format
    std::string functional_type;

    /** Gaussian charge parameter used for compensating the 1/r Coulomb
     * tail of the pseudopotentials
     */

    double rc;

    /* Number of grid points in the local in each coordinate direction. 
     * These used to be L0_LDIM and L0_NLDIM.
     */
    //int ldim;
    int ldim_coar;
    int ldim;
    int ldim_fine;
    int nldim;
    int qdim;




    /* These are input parameters in the pseudopotential file. They represent the
     * real radii that are used in generating ldim and nldim.
     */
    double lradius;
    double nlradius;
    double qradius;

    /*Radius for milliken analysis*/
    double mill_radius;

    /*Radius in number of grid points*/
    int mill_dim;

    /*Number of radial atomic wave functions - these depend on l only, not on m*/
    int num_atomic_waves;

    /*l-numbers for states for which we have atomic orbitals*/
    std::vector<int> atomic_wave_l;
    std::vector<double> atomic_wave_j;

    /* total number of atomic wave functions including m-dependence */
    int num_atomic_waves_m;

    std::vector<double> atomic_wave_oc;
    std::vector<double> atomic_wave_energy;

    /* Finite difference auto tuning factors. One for each atomic orbital (including m-dependence) */
    std::vector<double> occ_weight;
    std::vector<double> fd_mins;
    std::vector<double> pd_mins;
    std::vector<std::array<double, 8> > fd_coeffs;
    std::vector<std::array<double, 8> > pd_coeffs;
    
    std::vector<std::string> atomic_wave_label;

    double *atomic_rho;
    
    /* Pseudo atomic wavefunctions read from PP file in log grid*/
    std::vector<double *> atomic_wave;

    /* Pseudo atomic wavefunctions on G-space log grid */
    std::vector<double *> atomic_wave_g;
    boost::multi_array<double, 3> r_atomic_wave_g;

    /*Sum of all atomic states (with different l or m numbers*/
    //int sum_atomic_waves;

    /*This will store name of atomic wavefunctions, such as s, px, py, pz, dxx etc*/
    //char atomic_wave_symbol[20][12];


    /** Number of radial grid points in the pseudopotential file */
    int rg_points;

    /* Log mesh parameter, where aa=exp(-aasf)/Z, bb=1.0/bbsf */
//    double aa, bb;

    /** Non-linear core correction flag */
    int nlccflag;

    /* Number of potentials */
    int num_potentials;

    /* L-values for the reference states */
    int lval[10];

    /* L-value for local pseudopotential state */
    int local;

    /*Number of grid points in the beta function */
    int kkbeta;

    /*matrix ddd0(nbeta,nbeta) */
    double_2d_array ddd0;
    bool is_ddd_diagonal;   // Per species. We also have is_ddd_non_diagonal in the main control structure

    /*matrix qqq(nbeta,nbeta) */
    double_2d_array qqq;

//  the following for arrays are for spin-orbit coupling  
//see ref. Dal Corso Mosca Conte PRB 71, 115106
    doubleC_3d_array ddd0_so;
    doubleC_3d_array fcoef_so;
    std::complex<double> *Umm;

    /*the number of L=|l1-l2|.....|l1+l2|, we limit nlc <=5 */
    int nlc;

    /*the number of component in polynomial of the pseudized Q_I(r) function we limit nqf<=10 */
    int nqf;

    /*L-independent inner coutoff radii rinner for Q_I(r) function */
    double *rinner;

    /* ultrosoft Vanderbilt Qnm_rad(r) function and */
    bool q_with_l;
    double *qnm;
    double *qnm_l;

    std::unordered_map<size_t, std::vector<double>> qnmlig;

    /* the coefficient for pseudosation of Qnm_L(r) */
    double *qfcoef;

    /* Logarithmic radial mesh information */
    double *r;
    double *rab;


    /* Local Pseudopotentials */
    std::vector<double> vloc0;

    /* Core charge radial grids */
    double *cr;



    /* Pseudo atomic core density */
    double *rspsco;

    /*the L-value for the beta function */
    std::vector<int> llbeta;
    std::vector<double> jjbeta;
    int max_l;

    /* Projectors on radial grid. KB for norm-conserving and beta_n(r) for Vanderbilt Ultrasoft. */
    //std::vector<double *> beta;
    std::vector<std::shared_ptr<double []>> beta;

    /* Difference potentials for semi-local dVl = V_l - V_local */
    std::vector<double *> dVl;

    /* l-value associated with each difference potential */
    std::vector<int> dVl_l;

    /* Atomic kinetic energy density for metagga functionals */
    std::vector<double> tau_atomic;   // for isolated atoms including core and valence
    std::vector<double> tau_core;     // core only

    /* Total number of radial projectors */
    int nbeta;


    /* Log interpolation storage for the compensated local potential
     * and for it's radial derivative.
     */
    std::vector<double> localig;

    /* Log interpolation storage for the core charge density and ke density with metagga */
    std::vector<double> rhocorelig;
    std::vector<double> tau_atomic_lig;
    std::vector<double> tau_core_lig;

    // projectors in G-space radial log grid
    std::vector<std::shared_ptr<double []>> beta_g;
    boost::multi_array<double *, 2> rbeta_g;

    // local pseudopotential (rhoc part not included ) in G-space radial log grid.
    double *localpp_g;
    double *der_localpp_g;
    double *arho_g;
    std::vector<double> mrho_g;
    double *rhocore_g;
    double *tau_atomic_g;
    double *tau_core_g;

    /*Grid spacing for atomic charge density on linear grid*/
    double drlig_arho;
    
    /*Grid spacing for atomic wave functions on linear grid*/
    double drlig_awave;

    // Flag indicating whether a particular orbital is included in LDA+U projectors
    bool *awave_is_ldaU;

    /* Pseudopotential filtering parameters */
    double qcut;                  /* Real space local cutoff for qfunctions */
    double rwidth;                /* Real-space width parameter */
    double gwidth;                /* G-space width parameter */

    /*Filtering parameters for atomic wavefunctions and charge density*/
    std::vector<double> aradius; 
    double agwidth;
    double arwidth;

    /* radius of atomic wavefunctions and charge in terms of number of grid points*/
    int adim_rho;
    int adim_wave;


    /* Total number of 3D projectors for this atomic species */
    int num_projectors;

    /* Total number of 3D atomic orbitals for this atomic species */
    int num_orbitals;

    // total number of atoms with this species
    int num_atoms;

    fftw_complex *phase = NULL;

    /*This will store results of forward fourier transform on the coarse grid */
    fftw_complex *forward_beta=NULL;
    fftw_complex *forward_beta_r[3] = {NULL, NULL, NULL};
    fftw_complex *forward_orbital[4]={NULL, NULL, NULL, NULL};
    fftw_complex *forward_orbital_gamma=NULL;

    /*Some parameters for Q function*/
    std::vector<int> indv;
    std::vector<int> nhtol;
    std::vector<int> nhtom;
    std::vector<double> nhtoj;
    std::vector<int> nh_l2m;
    int nh;

    /*Atomic charge densities on linear grid*/
    std::vector<double> arho_lig;
    std::vector<double> mrho_lig;
    
    /* Point to plane wave object used for localized projectors */
    Pw *prj_pwave;

    /* Point to local rmg::grid object */
    rmg::grid *OG;
    
};
#endif
