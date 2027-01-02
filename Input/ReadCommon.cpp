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



#include <iostream> 
#include <fstream>
#include <sstream>
#include <iterator>
#include <string> 
#include <cfloat> 
#include <climits> 
#include <unordered_map>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/xml_parser.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/classification.hpp>
#include <boost/lexical_cast.hpp>
#include "rmg_grid.h"
#include "transition.h"

#include "const.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "rmg_error.h"
#include "CheckValue.h"
#include "RmgException.h"
#include "RmgInputFile.h"
#include "InputOpts.h"
#include "rmg_error.h"



/**********************************************************************

   The RMG input file consists of a set of key-value pairs of the form.

   name=scalar    where scalar can be an integer, double or boolean value
   period_of_diagonalization=1
   charge_density_mixing = 0.5
   initial_diagonalization = true
   
   
   There are also strings and arrays which are delineated by double quotes so an integer array
   with three elements would be
   processor_grid = "2 2 2"

   while a string example would be
   description = "64 atom diamond cell test run at the gamma point"

   strings can span multiple lines so
   description = "
     64 atom diamond cell test run at the gamma point
     Uses Vanderbilt ultrasoft pseudopotential"

   would also be valid.

   Strong error checking is enforced on scalar types. This is done by
   registering the type before the input file is loaded and parsed. A class
   of type RmgInputFile If(cfile) is declared and the keys registered using
   the RegisterInputKey method. The method is overloaded and takes different
   arguments depending on what type of data is being read. For example scalar
   values are registered in the following way.

   RmgInputFile If(inputfile);
   If.RegisterInputKey("potential_grid_refinement", &lc.FG_RATIO, 0, 3, 2,
                     CHECK_AND_FIX, OPTIONAL,
                     "Ratio of the fine grid to the wavefunction grid.",
                     "potential_grid_refinement must be in the range (1 <= ratio <= 2). Resetting to the default value of 2.\n");

   No matter what type of key is being registered the first argument of RegisterInputKey
   always consists of the key name as used in the input file. The second argument is
   always the destination where the data will be written. The last two arguments are a help
   message and an error message respectively.

   For integer and double scalar values the 3rd, 4th, and 5th values are the min, max and default
   values respectively. The sixth argument specifies the action to take if the value obtained
   from the input file does not fall within the acceptable range. CHECK_AND_FIX means set the 
   value to the default and continue execution while CHECK_AND_TERMINATE ends the program. The
   7th argument specifies whether the key is OPTIONAL or REQUIRED. If the key is REQUIRED the
   default value is ignored.

**********************************************************************/

// Auxiliary function used to convert input file names into a full path
void MakeFullPath(char *fullpath, PE_CONTROL& pelc)
{
    if(fullpath[0] !='/')
    {
        std::string temp = std::format("{}{}", 
                pelc.image_path[pelc.thisimg], fullpath);
        std::strncpy(fullpath, temp.c_str(), MAX_PATH);
    }
}
void MakeFullPath(std::string &fullpath, PE_CONTROL& pelc)
{
    if(fullpath[0] != '/')
    {
        fullpath = std::string(pelc.image_path[pelc.thisimg]) + fullpath;
    }
}


namespace Ri = RmgInput;

void ReadCommon(char *cfile, CONTROL& lc, PE_CONTROL& pelc, std::unordered_map<std::string, InputKey *>& InputMap)
{

    RmgInputFile If(cfile, InputMap, pelc.img_comm);
    std::string CalculationMode;
    std::string DiscretizationType;
    std::string EnergyOutputType;
    std::string Description;
    std::string Infile;
    std::string Outfile;
    std::string Infile_tddft;
    std::string Outfile_tddft;
    std::string wfng_file;
    std::string rhog_file;
    std::string vxc_file;
    std::string Weightsfile;
    std::string Qfunctionfile;
    std::string Workfile;
    std::string Orbitalfile;
    std::string ExxIntfile;
    std::string PseudoPath;
    std::string VdwKernelfile;
 
    static Ri::ReadVector<int> ProcessorGrid;
    Ri::ReadVector<int> DefProcessorGrid({{1,1,1}});
    static Ri::ReadVector<int> WavefunctionGrid;
    Ri::ReadVector<int> DefWavefunctionGrid({{1,1,1}});
    Ri::ReadVector<int> kpoint_mesh;
    Ri::ReadVector<int> def_kpoint_mesh({{1,1,1}});
    Ri::ReadVector<int> kpoint_is_shift;
    Ri::ReadVector<int> def_kpoint_is_shift({{0,0,0}});
    Ri::ReadVector<int> exx_qpoint_mesh;
    Ri::ReadVector<int> def_exx_qpoint_mesh({{0,0,0}});
    Ri::ReadVector<int> ldos_start_grid;
    Ri::ReadVector<int> ldos_end_grid;
    Ri::ReadVector<int> sts_start_grid;
    Ri::ReadVector<int> sts_end_grid;
    Ri::ReadVector<int> def_ldos_start_grid({{-1,-1,-1}});
    Ri::ReadVector<int> def_ldos_end_grid({{-1,-1,-1}});

    static Ri::ReadVector<int> DipoleCorrection;
    Ri::ReadVector<int> DefDipoleCorrection({{0,0,0}});

    static Ri::ReadVector<int> Cell_movable;
    Ri::ReadVector<int> DefCell_movable({{0,0,0,0,0,0,0,0,0}});

    double celldm[6] = {1.0,1.0,1.0,0.0,0.0,0.0};
    static double grid_spacing;
    double a0[3], a1[3], a2[3], omega;

 
    If.RegisterInputKey("description", &Description, "",
                     CHECK_AND_FIX, OPTIONAL,
                     "Description of the run. ", 
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("pseudopotential", NULL , "",
                     CHECK_AND_FIX, OPTIONAL,
                     "External pseudopotentials may be specified with this input key. The format uses the atomic symbol followed by the pseudopotential file name.    pseudopotential = \"Ni Ni.UPF  O O.UPF\"", 
                     "", PSEUDO_OPTIONS);

    If.RegisterInputKey("Hubbard_U", NULL , "",
                     CHECK_AND_FIX, OPTIONAL,
"Hubbard U parameter for each atomic species using the format &"
"Hubbard_U=\"Ni  6.5  3d  0.0  0.0  0.0\"",
                     "LDA+U prameters: elements, U value, orbital label, J[0-3]", LDAU_OPTIONS);

    If.RegisterInputKey("input_wave_function_file", &Infile, "Waves/wave.out",
                     CHECK_AND_FIX, OPTIONAL,
                     "Input file/path to  read wavefunctions and other binary data from on a restart. ", 
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("input_tddft_file", &Infile_tddft, "Waves/wave_tddft.out",
                     CHECK_AND_FIX, OPTIONAL,
                     "Input file/path to read TDDFT restart data from (restart_tddft). ",
                     "", CONTROL_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("exx_integrals_filepath", &ExxIntfile, "afqmc_rmg",
                     CHECK_AND_FIX, OPTIONAL,
                     "File/path for exact exchange integrals. ", 
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("vdwdf_kernel_filepath", &VdwKernelfile, "vdW_kernel_table",
                     CHECK_AND_FIX, OPTIONAL,
                     "File/path for vdW_kernel_table data. ", 
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("pseudo_dir", &PseudoPath, ".",
                     CHECK_AND_FIX, OPTIONAL,
                     "Directory where pseudopotentials are stored. ", 
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("output_wave_function_file", &Outfile, "Waves/wave.out",
                     CHECK_AND_FIX, OPTIONAL,
                     "Output file/path to store wavefunctions and other binary data. ", 
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("output_tddft_file", &Outfile_tddft, "Waves/wave_tddft.out",
                     CHECK_AND_FIX, OPTIONAL,
                     "Output file/path for TDDFT restart data. ",
                     "", CONTROL_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("tddft_mode", NULL, &lc.tddft_mode, "electric field",
                     CHECK_AND_TERMINATE, OPTIONAL,tddft_mode, 
                     "Perturbation that drives the TDDFT run: electric field (see electric_field_tddft), point charge "
                     "(see tddft_qpos and tddft_qgau), vector potential (see tddft_laser_pulse_para) or EH pair "
                     "(an electron-hole pair excitation, see tddft_ehpair). ",
                     "tddft_mode must be 'electric field', 'point charge', 'vector potential' or 'EH pair'. Terminating. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("tddft_propagator", NULL, &lc.tddft_propagator, "magnus",
                     CHECK_AND_TERMINATE, OPTIONAL, tddft_propagator,
                     "Time propagation method for TDDFT. magnus propagates the density matrix in the basis of the "
                     "ground state orbitals. crank-nicolson propagates the occupied orbitals directly on the "
                     "wavefunction grid, so the result does not depend on the number of unoccupied states. It always "
                     "uses complex orbitals, also at the gamma point. ",
                     "tddft_propagator must be 'magnus' or 'crank-nicolson'. Terminating. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("restart_tddft", &lc.restart_tddft, false, 
                        "restart TDDFT", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_gpu", &lc.tddft_gpu, true, 
                        "Use the GPU for the TDDFT electron dynamics.", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_predictor", &lc.tddft_predictor, false, 
                        "tddft predictor", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_tiledMM", &lc.tddft_tiledMM, false, 
                        "use TiledM distribution for TDDFT matrix", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_laser_pulse", &lc.tddft_laser_pulse, false, 
                        "use laser pulse in TDDFT", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_floatprecision", &lc.tddft_floatprecision, false, 
                        "use floatprecision for TDDFT matrix update", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_noscf", &lc.tddft_noscf, false, 
                        "TDDFT run read data directly from the last scf job", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    If.RegisterInputKey("tddft_energy", &lc.tddft_energy, false, 
                        "flag to calculate total energy at each tddft step", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("stress", &lc.stress, false, 
                        "Compute the stress tensor.", CONTROL_OPTIONS);

    If.RegisterInputKey("cell_relax", &lc.cell_relax, false, 
                        "flag to control unit cell relaxation", CONTROL_OPTIONS);

    If.RegisterInputKey("davidson_1stage_ortho", &lc.davidson_1stage_ortho, true, 
            "Flag that improves davidson convergence for hard cases. Defaults to true but can be disabled for well behaved systems enabling higher performance.", CONTROL_OPTIONS);

    If.RegisterInputKey("davidson_2stage_ortho", &lc.davidson_2stage_ortho, false, 
            "Flag to further improve davidson convergence for hard cases. Experimental. ", CONTROL_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("processor_grid", &ProcessorGrid, &DefProcessorGrid, 3, OPTIONAL, 
                     "Three-D (x,y,z) layout of the MPI processes. ", 
                     "You must specify a triplet of (X,Y,Z) dimensions for the processor grid. ", CELL_OPTIONS);

    If.RegisterInputKey("wavefunction_grid", &WavefunctionGrid, &DefWavefunctionGrid, 3, OPTIONAL, 
                     "Three-D (x,y,z) dimensions of the grid the wavefunctions are defined on. ", 
                     "You must specify a triplet of (X,Y,Z) dimensions for the wavefunction grid. ", CELL_OPTIONS);

    If.RegisterInputKey("dipole_correction", &DipoleCorrection, &DefDipoleCorrection, 3, OPTIONAL, 
                     "Dipole correction: 1 1 1 applies it in all directions (isolated molecules); the default 0 0 0 applies none. "
                     "Other combinations are not implemented. ",
                     "dipole_correction needs three integers. ");

    If.RegisterInputKey("cell_movable", &Cell_movable, &DefCell_movable, 9, OPTIONAL, 
                     "Nine flags (0 or 1), one for each Cartesian component of the three lattice vectors, selecting which may "
                     "change in a cell relaxation (cell_relax). If all are 0 (the default), every non-zero component may change. ",
                     "cell_movable needs nine integers. ", CELL_OPTIONS);

    If.RegisterInputKey("ldos_start_grid", &ldos_start_grid, &def_ldos_start_grid, 3, OPTIONAL, 
                     "Grid point (ix0, iy0, iz0) where the LDOS line starts. ", 
                     "You must specify a triplet of grid index ix0, iy0, iz0 . ", CELL_OPTIONS);
    If.RegisterInputKey("ldos_end_grid", &ldos_end_grid, &def_ldos_end_grid, 3, OPTIONAL, 
                     "Grid point (ix1, iy1, iz1) where the LDOS line ends. ", 
                     "You must specify a triplet of grid index ix1, iy1, iz1 . ", CELL_OPTIONS);

    If.RegisterInputKey("sts_start_grid", &sts_start_grid, &def_ldos_start_grid, 3, OPTIONAL, 
                     "Grid point (ix0, iy0, iz0) where the STS line starts. ", 
                     "You must specify a triplet of grid index ix0, iy0, iz0 . ", CELL_OPTIONS);
    If.RegisterInputKey("sts_end_grid", &sts_end_grid, &def_ldos_end_grid, 3, OPTIONAL, 
                     "Grid point (ix1, iy1, iz1) where the STS line ends. The start and end points must form a line on the real space grid. ", 
                     "You must specify a triplet of grid index ix1, iy1, iz1 . start and end points must form a line on real space grids ", CELL_OPTIONS);

    If.RegisterInputKey("kpoint_mesh", &kpoint_mesh, &def_kpoint_mesh, 3, OPTIONAL, 
                     "Three-D layout of the kpoint mesh. ", 
                     "You must specify a triplet of coordinate dimensions for the kpoint_mesh. ", CELL_OPTIONS);

    If.RegisterInputKey("kpoint_is_shift", &kpoint_is_shift, &def_kpoint_is_shift, 3, OPTIONAL, 
                     "Three-D layout of the kpoint shift. ", 
                     "You must specify a triplet of coordinate dimensions for kpoint_is_shift. ", CELL_OPTIONS);

    int ibrav;
    If.RegisterInputKey("bravais_lattice_type", NULL, &ibrav, "None",
                     CHECK_AND_TERMINATE, OPTIONAL, bravais_lattice_type,
                     "Bravais Lattice Type. ", 
                     "bravais_lattice_type not found. ", CELL_OPTIONS);

    If.RegisterInputKey("vdw_corr", NULL, &lc.vdw_corr, "None",
                     CHECK_AND_TERMINATE, OPTIONAL, vdw_corr,
                     "Van der Waals correction: None, DFT-D2 (Grimme-D2 is the same) or DFT-D3 (variant set by dftd3_version). ",
                     "vdw_corr must be None, DFT-D2, Grimme-D2 or DFT-D3. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("dftd3_version", &lc.dftd3_version, 2, 6, 3, 
            CHECK_AND_FIX, OPTIONAL, 
            "Variant of Grimme's correction used with vdw_corr DFT-D3: 2 DFT-D2, 3 DFT-D3 with zero damping, "
            "4 DFT-D3 with Becke-Johnson damping, 5 and 6 the modified zero and Becke-Johnson damping of "
            "Sherrill and coworkers (zerom, bjm). ",
            "dftd3_version must lie in the range (2,6). Resetting to the default value of 3. ", MISC_OPTIONS);

    If.RegisterInputKey("start_mode", NULL, &lc.runflag, "LCAO Start",
                     CHECK_AND_TERMINATE, OPTIONAL, start_mode,
                     "How the wavefunctions are initialized. LCAO Start (the default) uses the atomic orbitals of the "
                     "pseudopotentials, Random Start random wavefunctions, and Restart From File reads the files "
                     "named by input_wave_function_file. The TDDFT start modes are experimental. ",
                     "start_mode is not one of the allowed values. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("atomic_orbital_type", NULL, &ct.atomic_orbital_type, "delocalized",
                     CHECK_AND_TERMINATE, OPTIONAL, atomic_orbital_type,
                     "Atomic Orbital Type. Choices are localized and delocalized. ", 
                     "atomic_orbital_type not found. ", PSEUDO_OPTIONS);

    If.RegisterInputKey("internal_pseudo_type", NULL, &ct.internal_pseudo_type, "sg15",
                     CHECK_AND_TERMINATE, OPTIONAL, internal_pseudo_type,
                     "Internal pseudopotential type. Choices are sg15, ultrasoft, pd_precision, pd_standard, nc_accuracy, nc_standard, nc_default, ccecp, ccecp_soft or all_electron. "
                     "ccecp_soft uses the lower cutoff ccECP-soft versions for Cr-Zn and is otherwise the same as ccecp. ", 
                     "internal pseudopotential type not found. ", PSEUDO_OPTIONS);

    If.RegisterInputKey("subdiag_driver", NULL, &lc.subdiag_driver, "auto",
                     CHECK_AND_FIX, OPTIONAL, subdiag_driver,
                     "Driver for the subspace diagonalization. auto (the default) selects cusolver in CUDA builds, and "
                     "otherwise lapack for fewer than 128 states and elpa (when RMG is built with ELPA) or scalapack "
                     "for more. rocsolver uses the GPU in HIP builds. magma and elpa fall back to auto when RMG "
                     "was not built with them. ",
                     "subdiag_driver is not one of the allowed values. Resetting to auto. ", DIAG_OPTIONS);

    If.RegisterInputKey("kohn_sham_solver", NULL, &lc.kohn_sham_solver, "multigrid",
                     CHECK_AND_FIX, OPTIONAL, kohn_sham_solver,
"RMG supports a pure multigrid Kohn-Sham solver (the default) as "
"well as a multigrid preconditioned davidson solver. The multigrid "
"solver works well for both small and large problems. The davidson "
"solver can be faster for small problems but can be much slower "
"for large ones. With hybrid functionals the davidson solver uses "
"the ACE exchange operator (exx_ace defaults to on with davidson); "
"the multigrid solver can use either ACE or slot-vector exchange.",
                     "kohn_sham_solver must be multigrid or davidson. Resetting to multigrid. ", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("gpu_density", NULL, &lc.gpu_density, "auto",
                     CHECK_AND_FIX, OPTIONAL, gpu_density,
"Where the new charge density is built in CUDA and HIP builds. auto "
"uses the GPU and builds it on the host only when the estimated "
"device memory of the GPU multigrid path (coalesce_type full, see the "
"memory report in the log) would not fit otherwise. gpu always uses "
"the GPU when the prolongation settings allow it. host always builds "
"it on the host, which is slower but frees the density scratch and "
"the fine-grid density on each GPU (two to three fine grids, which "
"does not fall with more GPUs).",
                     "gpu_density must be auto, gpu or host. Resetting to auto. ", PERF_OPTIONS);

    If.RegisterInputKey("poisson_solver", NULL, &lc.poisson_solver, "pfft",
                     CHECK_AND_FIX, OPTIONAL, poisson_solver,
                     "Solver for the Hartree potential: pfft (FFT based, the default) or multigrid. ",  
                     "poisson_solver must be multigrid or pfft. Resetting to pfft. ", POISSON_OPTIONS);

    If.RegisterInputKey("kpoint_units", NULL, &lc.kpoint_units, "Reciprocal lattice",
                     CHECK_AND_FIX, OPTIONAL, kpoint_units,
                     "Units of the k-points given with kpoints and kpoints_bandstructure: Reciprocal lattice (fractions of the "
                     "reciprocal lattice vectors) or 2pi/alat. ",
                     "kpoint_units must be Reciprocal lattice or 2pi/alat. Resetting to Reciprocal lattice. ", CELL_OPTIONS);

    If.RegisterInputKey("crds_units", NULL, NULL, "Bohr",
                     CHECK_AND_FIX, OPTIONAL, crds_units,
                     "Units for the atomic coordinates. ", 
                     "Coordinates must be specified in either Bohr or Angstrom. ", CELL_OPTIONS);

    If.RegisterInputKey("lattice_units", NULL, NULL, "Bohr",
                     CHECK_AND_FIX, OPTIONAL, lattice_units,
                     "Units for the lattice vectors: Bohr, Angstrom or Alat. ",  
                     "lattice vectors' unit  must be specified in either Bohr or Angstrom, or Alat. ", CELL_OPTIONS);

    If.RegisterInputKey("charge_mixing_type", NULL, &lc.charge_mixing_type, "Auto",
                     CHECK_AND_TERMINATE, OPTIONAL, charge_mixing_type,
"RMG supports Broyden, Pulay and Linear mixing. "
"When the davidson Kohn-Sham solver is selected Broyden or "
"Pulay are preferred. For the multigrid solver Broyden is "
"usually the best choice. Auto (the default) selects Broyden. Broyden and Pulay "
"build a model of the response from the previous SCF steps and need the orbitals to be well converged "
"in each step. With the multigrid solver for metals, if Broyden stalls or the residual oscillates late in "
"the SCF, increase kohn_sham_mucycles (e.g. to 6) or use Linear mixing, which tolerates less converged "
"orbitals. With hybrid functionals and slot-vector exchange (exx_ace off) the inner EXX loops always use "
"linear mixing.",
                     "charge_mixing_type must be \"Auto\", \"Broyden\", \"Linear\" or \"Pulay\". Terminating. ", MIXING_OPTIONS);
    
    If.RegisterInputKey("ldau_mixing_type", NULL, &lc.ldau_mixing_type, "Linear",
                     CHECK_AND_TERMINATE, OPTIONAL, charge_mixing_type,
"Mixing of the DFT+U occupations: Linear (the default) or Pulay. Broyden and Auto, accepted because the "
"choices are shared with charge_mixing_type, also use Pulay. ",
                     "ldau_mixing_type must be either \"Linear\" or \"Pulay\". Terminating. ", MIXING_OPTIONS);

    If.RegisterInputKey("charge_analysis", NULL, &lc.charge_analysis_type, "Voronoi",
                     CHECK_AND_TERMINATE, OPTIONAL, charge_analysis,
                     "Type of charge analysis to use. Only Voronoi deformation density is currently available. ", 
                     "charge_analysis must be either \"Voronoi\" or \"None\". Terminating. ");
    
    If.RegisterInputKey("charge_analysis_period", &lc.charge_analysis_period, 0, 500, 10,
                     CHECK_AND_FIX, OPTIONAL,
                     "How often (in SCF steps) to perform and write out the charge analysis. 0 turns it off. ",
                     "charge_analysis_period must lie in the range (0,500). Resetting to the default value of 10. ", OUTPUT_OPTIONS);
    
    If.RegisterInputKey("dipole_moment", &lc.dipole_moment, false, 
                        "Turns on calculation of dipole moment for the entire cell.");

    If.RegisterInputKey("vdwdf_grid_type", NULL, NULL, "Fine",
                     CHECK_AND_TERMINATE, OPTIONAL, vdwdf_grid_type,
                     "Type of grid to use when computing vdw-df correlation. ", 
                     "vdwdf_grid_type be either \"Coarse\" or \"Fine\". Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("relax_mass", NULL, &lc.relax_mass, "Atomic",
                     CHECK_AND_TERMINATE, OPTIONAL, relax_mass,
"Mass to use for structural relaxation, either atomic masses, or the mass of carbon for all atoms. ", 
                     "relax_mass must be either \"Atomic\" or \"Equal\". Terminating. ", MD_OPTIONS);

    If.RegisterInputKey("md_integration_order", NULL, &lc.mdorder, "5th Beeman-Velocity Verlet",
                     CHECK_AND_TERMINATE, OPTIONAL, md_integration_order,
                     "Integration order for molecular dynamics. ", 
                     "md_integration_order must be either \"2nd Velocity Verlet\", \"3rd Beeman-Velocity Verlet\" or \"5th Beeman-Velocity Verlet\". Terminating. ", MD_OPTIONS);

    If.RegisterInputKey("all_electron_parm", &lc.all_electron_parm, 1, 12, 4,
                     CHECK_AND_FIX, OPTIONAL,
                     "Gygi all electron parameter.",
                     "all_electron_parm must lie in the range (1,12). Resetting to the default value of 4. ",
                     PSEUDO_OPTIONS|EXPERIMENTAL_OPTION|EXPERT_OPTION);

    If.RegisterInputKey("z_average_output_mode", NULL, &lc.zaverage, "None",
                     CHECK_AND_TERMINATE, OPTIONAL, z_average_output_mode,
                     "Write averages over the xy planes along z: None, the potential and charge density, or the wave functions. ",  
                     "z_average_output_mode not supported. Terminating. ");

    If.RegisterInputKey("atomic_coordinate_type", NULL, &lc.crd_flag, "Absolute",
                     CHECK_AND_TERMINATE, OPTIONAL, atomic_coordinate_type,
                     "Flag indicated whether or not atomic coordinates are absolute or cell relative. ", 
                     "atomic_coordinate_type must be either \"Absolute\" or \"Cell Relative\". Terminating. ", CELL_OPTIONS);

    if(lc.forceflag != NEB_RELAX) 
        If.RegisterInputKey("calculation_mode", NULL, &lc.forceflag, "Quench Electrons",
                CHECK_AND_TERMINATE, OPTIONAL, calculation_mode,
                "Type of calculation to perform. ", 
                "calculation_mode not available. ", CONTROL_OPTIONS);

    If.RegisterInputKey("ldaU_mode", NULL, &lc.ldaU_mode, "None",
            CHECK_AND_TERMINATE, OPTIONAL, ldaU_mode,
            "Type of lda+u implementation. ", 
            "lda+u type not available. ", LDAU_OPTIONS);

    If.RegisterInputKey("relax_method", NULL, &lc.relax_method, "LBFGS",
            CHECK_AND_TERMINATE, OPTIONAL, relax_method,
            "Type of relaxation method to use for structural optimizations. ", 
            "relax_method not supported. ", MD_OPTIONS);

    If.RegisterInputKey("md_temperature_control", NULL, &lc.tcontrol, "Nose Hoover Chains",
            CHECK_AND_TERMINATE, OPTIONAL, md_temperature_control,
            "Type of temperature control method to use in molecular dynamics. ", 
            "md_temperature_control type not supported. ", MD_OPTIONS);

    If.RegisterInputKey("md_temperature", &lc.nose.temp, 0.0, DBL_MAX, 300.0,
            CHECK_AND_FIX, OPTIONAL,
            "Target MD Temperature. ",
            "md_temperature must be a positive number. ", MD_OPTIONS);

    If.RegisterInputKey("md_nose_oscillation_frequency_THz", &lc.nose.fNose, 0.0, DBL_MAX, 15.59,
            CHECK_AND_FIX, OPTIONAL,
            "Oscillation frequency (THz) of the Nose-Hoover thermostats. ",
            "md_nose_oscillation_frequency_THz must be a positive real number.", MD_OPTIONS);

    If.RegisterInputKey("energy_output_units", &EnergyOutputType, &lc.energy_output_units, "Hartrees",
            CHECK_AND_FIX, OPTIONAL, energy_output_units,
            "Units to be used when writing energy values to the output file. "
            " Hartrees or Rydbergs are available.", 
            "energy_output_units must be either \"Hartrees\" or \"Rydbergs\". Setting to \"Hartrees\". ", CONTROL_OPTIONS);

    If.RegisterInputKey("boundary_condition_type", NULL, &lc.boundaryflag, "Periodic",
            CHECK_AND_TERMINATE, OPTIONAL, boundary_condition_type,
            "Boundary condition type Only periodic is currently implemented. ", 
            "discretization_type must be Periodic. ");

    If.RegisterInputKey("exchange_correlation_type", NULL, &lc.xctype, "AUTO_XC",
            CHECK_AND_TERMINATE, OPTIONAL, exchange_correlation_type,
            "Most pseudopotentials specify the exchange correlation type they "
            "were generated with and the default value of AUTO_XC means that "
            "the type specified in the pseudopotial is what RMG will use. That "
            "can be overridden by specifying a value here. Some options require "
            "that RMG be linked with an external libxc library and will fail "
            "at runtime if this has not been done.",
            "exchange_correlation_type not supported. Terminating. ", XC_OPTIONS);

    If.RegisterInputKey("dos_broading", &lc.gaus_broad, 0.0, 1.0, 0.1,
            CHECK_AND_FIX, OPTIONAL,
            "Gaussian broadening in eV for the density of states with dos_method Gaussian. ",
            "dos_broading must lie in the range (0.0,1.0). Resetting to the default value of 0.1. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("dos_method", NULL, &lc.dos_flag, "tetrahedra",
            CHECK_AND_TERMINATE, OPTIONAL, dos_method,
            "Method for the density of states: tetrahedra (see tetra_method) or Gaussian (see dos_broading). ",
            "dos_method not supported. Terminating. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("occupations_type", NULL, &lc.occ_flag, "Fermi Dirac",
            CHECK_AND_TERMINATE, OPTIONAL, occupations_type,
            "RMG supports several different ways of specifying orbital occupations. "
            "For a spin polarized system one may specify the occupations for up and "
            "down separately. In the case of a non-zero electronic temperature these "
            "will be adjusted as the calculation proceeds based on this setting. ",
            "occupations_type not supported. Terminating. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("interpolation_type", NULL, &lc.interp_flag, "FFT",
            CHECK_AND_TERMINATE, OPTIONAL, interpolation_type,
            "Interpolation method for transferring data between the potential grid "
            "and the wavefunction grid. Mostly for diagnostic purposes.", 
            "interpolation_type not supported. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("exx_mode", NULL, &lc.exx_mode, "Local fft",
            CHECK_AND_TERMINATE, OPTIONAL, exx_mode,
            "FFT mode for exact exchange computations.",
            "exx mode not supported. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("ExxIntCholosky", &lc.ExxIntChol, true, 
            "if set true, Exx integrals are Cholesky factorized to 3-index ");

    If.RegisterInputKey("exxdiv_treatment", NULL, &lc.exxdiv_treatment, "gygi-baldereschi",
            CHECK_AND_TERMINATE, OPTIONAL, exxdiv_treatment,
            "Exact exchange method for handling exx divergence at G=0. ",
            "Method not supported. Terminating. ", XC_OPTIONS);

    If.RegisterInputKey("x_gamma_extrapolation", &lc.gamma_extrapolation, true, 
            "if set true, use exx extrapolation to gamma ", XC_OPTIONS);

    If.RegisterInputKey("exx_qpoint_mesh", &exx_qpoint_mesh, &def_exx_qpoint_mesh, 3, OPTIONAL,
            "q-point mesh for the exact exchange sum (QE nqx1 nqx2 nqx3). Each entry must divide "
            "the corresponding kpoint_mesh entry. 0 0 0 uses the full kpoint mesh. ",
            "You must specify a triplet of dimensions for exx_qpoint_mesh. ", XC_OPTIONS);

    If.RegisterInputKey("ExxCholMax", &lc.exxchol_max, 1, 64, 8, 
            CHECK_AND_FIX, OPTIONAL, 
            "Maximum number of Cholesky vectors for the exact exchange integrals, in units of the number of states. ",
            "ExxCholMax must lie in the range (1,64). Resetting to the default value of 8. ");

    If.RegisterInputKey("exx_fraction", &lc.exx_fraction, -1.0, 1.0, -1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Fraction of exact exchange in a hybrid functional. A negative value (the default) uses the fraction defined by the functional. ",
            "exx_fraction must lie in the range (-1.0,1.0). Resetting to the default value of -1.0. ", XC_OPTIONS);

    If.RegisterInputKey("charge_pulay_Gspace", &lc.charge_pulay_Gspace, true, 
            "if set true, charge density mixing the residual in G space ", MIXING_OPTIONS);

    If.RegisterInputKey("drho_precond", &lc.drho_precond, true, 
            "if set true, charge density residual is preconded with q^2/(q^2+q0^2) ", MIXING_OPTIONS);

    If.RegisterInputKey("drho_precond_type", NULL, &lc.drho_precond_type, "Resta",
            CHECK_AND_TERMINATE, OPTIONAL, drho_precond_type,
            "Density mixing preconditioner method. Resta or Kerker are supported. ",
            "Method not supported. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("cube_rho", &lc.cube_rho, false, 
            "if set true, charge density is printed out in cube format ");

    If.RegisterInputKey("cube_vh", &lc.cube_vh, false, 
            "if set true, hartree potential is printed out in cube format ");

    If.RegisterInputKey("cube_pot", &lc.cube_vh, false, 
            "if set true, total potential is printed out in cube format ");

    std::string states_list;

    If.RegisterInputKey("cube_states_list", &states_list, "",
            CHECK_AND_FIX, OPTIONAL,
            "List of states to write in cube format. ", "");

    If.RegisterInputKey("exx_int_flag", &lc.exx_int_flag, false, 
            "If set true, calculate the exact exchange integrals. ");

    If.RegisterInputKey("noncollinear_magnetization", NULL, &lc.noncoll_magnetization, "Automatic",
            CHECK_AND_TERMINATE, OPTIONAL, noncoll_magnetization,
            "Treatment of the magnetization density in noncollinear and spin-orbit calculations. "
            "Free lets the magnetization vary. Zero holds it at zero everywhere so that only the charge "
            "density enters exchange-correlation, which is the correct and much faster converging choice "
            "for nonmagnetic systems (QE domag=.false.). Collinear keeps the magnetization along the axis of "
            "the initial atomic moments (which must all be parallel or antiparallel), projecting out any "
            "transverse part at every step; without spin-orbit coupling this is the collinear spin polarized "
            "problem solved with spinors, and it stops the free rotation of the moment. Automatic selects Zero "
            "when every atom has a zero initial spin polarization and Free otherwise.",
            "noncollinear_magnetization must be Automatic, Free, Zero or Collinear. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("noncollinear", &lc.noncoll, false, 
            "If set true, noncollinear calculation. ", CONTROL_OPTIONS);

    If.RegisterInputKey("spinorbit", &lc.spinorbit, false, 
            "If set true, spinorbit coupling calculation. ", CONTROL_OPTIONS);

    If.RegisterInputKey("AFM", &lc.AFM, false, 
            "If true, antiferromagnetic order will be forced by symmetry operation if possible. ", CONTROL_OPTIONS);
   
    If.RegisterInputKey("a_length", &celldm[0], 0.0, DBL_MAX, 0.0, 
            CHECK_AND_TERMINATE, OPTIONAL, 
            "First lattice constant, used with bravais_lattice_type (see lattice_units for the units). ", 
            "a_length must be a positive number. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("b_length", &celldm[1], 0.0, DBL_MAX, 0.0, 
            CHECK_AND_TERMINATE, OPTIONAL, 
            "Second lattice constant, used with bravais_lattice_type (see lattice_units for the units). ", 
            "b_length must be a positive number. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("c_length", &celldm[2], 0.0, DBL_MAX, 0.0, 
            CHECK_AND_TERMINATE, OPTIONAL, 
            "Third lattice constant, used with bravais_lattice_type (see lattice_units for the units). ", 
            "c_length must be a positive number. Terminating. ", CONTROL_OPTIONS);


    Ri::ReadVector<double> def_lattice_vector({{0.0,0.0,0.0, 0.0,0.0,0.0, 0.0,0.0,0.0}});
    Ri::ReadVector<double> lattice_vector;
    If.RegisterInputKey("lattice_vector", &lattice_vector, &def_lattice_vector, 9, OPTIONAL,
            "The simulation cell may be specified using either lattice vectors, "
            "a0, a1, a2 or by lattice constants and a bravais lattice type. "
            "If lattice vectors are used they should be entered as a 3x3 matrix.",
            "Optional Lattice vector input as 3x3 matrix or 9 numbers", CELL_OPTIONS);

    If.RegisterInputKey("grid_spacing", &grid_spacing, 0.0, DBL_MAX, 0.35, 
            CHECK_AND_TERMINATE, OPTIONAL, 
            "Approximate grid spacing (bohr). ", 
            "grid_spacing must be a positive number. Terminating. ", CELL_OPTIONS);

    If.RegisterInputKey("filter_factor", &lc.filter_factor, 0.06, 1.0, 1.0, 
            CHECK_AND_TERMINATE, OPTIONAL, 
            "Fraction of the largest |G|^2 of the wavefunction grid (inscribed sphere) kept when filtering in G space. "
            "1.0 (the default) keeps them all. ",
            "filter_factor must lie in the range (0.06, 1.0). Terminating. ", PSEUDO_OPTIONS|EXPERT_OPTION);

    // Default of zero is OK because this means to try to set it automatically later on.
    // The max value of 128 covers any possible hardware scenario I can imagine currently but might
    // need to be adjusted at some point in the future.
    If.RegisterInputKey("omp_threads_per_node", &lc.OMP_THREADS_PER_NODE, 0, 64, 0, 
            CHECK_AND_FIX, OPTIONAL, 
            "Number of Open MP threads each MPI process will use. A value of 0 selects automatic setting. ", 
            "threads_per_node cannnot be a negative number and must be less than 64. ", CONTROL_OPTIONS);

    If.RegisterInputKey("fd_allocation_limit", &lc.fd_allocation_limit, 1024, 262144, 65536, 
            CHECK_AND_FIX, OPTIONAL, 
            "Not used in this version. ", 
            "fd_allocation_limit must lie in the range 1024 to 262144. ", PERF_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("rmg_threads_per_node", &lc.MG_THREADS_PER_NODE, 0, 64, 0, 
            CHECK_AND_FIX, OPTIONAL, 
            "Number of Multigrid/Davidson threads each MPI process will use. A value of 0 means set automatically.", 
            "threads_per_node cannnot be a negative number and must be less than 64. ", PERF_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("potential_grid_refinement", &lc.FG_RATIO, 1, 4, 2, 
            CHECK_AND_FIX, OPTIONAL, 
            "Ratio of the potential grid density to the wavefunction grid "
            "density. For example if the wavefunction grid is (72,72,72) and "
            "potential_grid_refinement = \"2\" then the potential grid would be "
            "(144,144,144). The default value is 2 but it may sometimes be "
            "beneficial to adjust this. (For USPP the minimum value is also 2 "
            "and it cannot be set lower. NCPP can be set to 1).",
            "potential_grid_refinement must be in the range (1 <= ratio <= 4) ", CELL_OPTIONS);

    If.RegisterInputKey("davidson_multiplier", &lc.davidx, 0, 6, 0, 
            CHECK_AND_FIX, OPTIONAL, 
            "The davidson solver expands the eigenspace with the maximum expansion "
            "factor being set by the value of davidson_multiplier. Larger values "
            "often lead to faster convergence but because the computational cost "
            "of the davidson diagonalization step scales as the cube of the number of "
            "eigenvectors the optimal value based on the fastest time to solution "
            "depends on the number of orbitals. If not specified explicitly or set "
            "to 0 or 1 RMG uses the following algorithm to set the value. "
            " & &"
            "Number of orbitals <= 600 davidson_multiplier= \"4\"&"
            "600 < Number of orbitals <= 900    davidson_multiplier = \"3\"&"
            "Number of orbitals > 900           davidson_multiplier = \"2\"&"
            " &"
            "For very large problems the N^3 scaling makes even a factor of 2 "
            "prohibitively costly and the multigrid solver is a better choice. ",
            "davidson_multiplier must be in the range (0 <= davidson_multiplier <= 6).", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("davidson_max_steps", &lc.david_max_steps, 5, 20, 8, 
            CHECK_AND_FIX, OPTIONAL, 
            "Maximum number of iterations for davidson diagonalization.", 
            "davidson_max_steps must be in the range (5 <= davidson_max_steps <= 20). ", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("davidson_premg", &lc.davidson_premg, 0, 8, 0, 
            CHECK_AND_FIX, OPTIONAL, 
            "If the davidson solver is selected this parameter controls the number of multigrid steps to use before enabling davidson.", 
            "davidson_premg must be in the range (0 <= davidson_premg <= 8). ", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("ldaU_radius", &lc.ldaU_radius, 1.0, 12.0, 9.0, 
            CHECK_AND_FIX, OPTIONAL, 
            "Not used in this version. ",
            "ldaU_range must lie in the range (1.0, 12.0). Resetting to the default value of 9.0. ", LDAU_OPTIONS);

    If.RegisterInputKey("potential_acceleration_constant_step", &lc.potential_acceleration_constant_step, 0.0, 4.0, 0.0, 
            CHECK_AND_FIX, OPTIONAL, 
            "Deprecated and ignored: potential acceleration is always off and the option will be "
            "removed. It applied a band by band update of the self-consistent potential in the "
            "CPU multigrid solver only (not in the GPU solver or with davidson). ",
            "potential_acceleration_constant_step must lie in the range (0.0, 4.0). It is deprecated and ignored. ", MIXING_OPTIONS);

    Ri::ReadVector<double> def_laser_pulse({{1.0,10.0,10.0}});
    Ri::ReadVector<double> laser_pulse;
    If.RegisterInputKey("tddft_laser_pulse_para", &laser_pulse, &def_laser_pulse, 3, OPTIONAL,
            "Laser pulse parameters omega (eV), t0 and tau (atomic units) for tddft_laser_pulse: "
            "E(t) = E_0 cos(omega t) exp[-(t-t0)^2/tau^2], with E_0 from electric_field_tddft. ",
            "tddft_laser_pulse_para needs three values: omega, t0 and tau. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("tddft_cn_tolerance", &lc.tddft_cn_tolerance, 1.0e-14, 1.0e-4, 1.0e-10,
            CHECK_AND_FIX, OPTIONAL,
            "Relative residual at which the linear solver of the crank-nicolson TDDFT propagator stops. ",
            "tddft_cn_tolerance must be between 1.0e-14 and 1.0e-4. Resetting to the default value of 1.0e-10. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("tddft_time_step", &lc.tddft_time_step, 0.0, DBL_MAX, 0.2, 
            CHECK_AND_TERMINATE, OPTIONAL,
            "Time step of the TDDFT propagation in atomic units. ",
            "tddft_time_step must be a positive number. Terminating. ", MD_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("ionic_time_step", &lc.iondt, 0.0, DBL_MAX, 50.0, 
            CHECK_AND_TERMINATE, OPTIONAL,
            "Ionic time step for use in molecular dynamics and structure optimizations. ",
            "ionic_time_step must be greater than 0.0. ", MD_OPTIONS);

    If.RegisterInputKey("ionic_time_step_increase", &lc.iondt_inc, 1.0, 3.0, 1.1,
            CHECK_AND_FIX, OPTIONAL,
            "Factor by which ionic timestep is increased when dynamic timesteps are enabled. ",
            "ionic_time_step_increase must lie in the range (1.0,3.0). Resetting to the default value of 1.1. ", MD_OPTIONS);

    If.RegisterInputKey("ionic_time_step_decrease", &lc.iondt_dec, 0.0, 1.0, 0.5,
            CHECK_AND_FIX, OPTIONAL,
            "Factor by which ionic timestep is decreased when dynamic timesteps are enabled. ",
            "ionic_time_step_decrease must lie in the range (0.0,1.0). Resetting to the default value of 0.5. ", MD_OPTIONS);

    If.RegisterInputKey("max_ionic_time_step", &lc.iondt_max, 0.0, 150.0, 150.0,
            CHECK_AND_FIX, OPTIONAL,
            "Maximum ionic time step to use for molecular dynamics or structural optimizations. ",
            "max_ionic_time_step must lie in the range (0.0,150.0). Resetting to the default value of 150.0. ", MD_OPTIONS);

    If.RegisterInputKey("qmc_nband", &lc.qmc_nband, 0, INT_MAX, 0, 
            CHECK_AND_FIX, OPTIONAL, 
            "Number of bands written for the QMCPACK interface. 0 (the default) writes all states. ",
            "qmc_nband must be 0 or larger. ", CONTROL_OPTIONS);

    If.RegisterInputKey("unoccupied_states_per_kpoint", &lc.num_unocc_states, -INT_MAX, INT_MAX, -1, 
            CHECK_AND_FIX, OPTIONAL, 
            "Number of unoccupied states per k-point. The default (-1, or any negative value) uses 20% of the number "
            "of occupied states or 10, whichever is larger, and at least an estimate from the atomic configurations "
            "that allows for empty d and f shells. RMG prints a warning when fewer are given. For metals with the "
            "multigrid solver the default can be too small: the highest states in the subspace converge least well, "
            "and with no gap above the Fermi level the subspace diagonalization mixes their errors into the "
            "partly occupied states, which can make convergence slow or fail. Use enough unoccupied states that the "
            "total number of states exceeds the number of LCAO starting orbitals by a margin (16 atom bcc Fe with "
            "128 occupied states converged well with 64 unoccupied, 32 above the 160 LCAO orbitals, and slowly or not at all with "
            "fewer). The Davidson solver is much less sensitive to this. ",
            "unoccupied_states_per_kpoint must be an integer. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("state_block_size", &lc.state_block_size, 1, INT_MAX, 64, 
            CHECK_AND_FIX, OPTIONAL, 
            "State block size used in nlforce. Larger values require more memory but can "
            "be faster. For best results the value should be 2^n. ",
            "state_block_size must be a positive integer. Resetting to the default value of 64. ", PERF_OPTIONS|EXPERT_OPTION);


    If.RegisterInputKey("extra_random_lcao_states", &lc.extra_random_lcao_states, 0, INT_MAX, 0, 
            CHECK_AND_TERMINATE, OPTIONAL, 
            "LCAO (Linear Combination of Atomic Orbitals) is the default startup method "
            "for RMG. The atomic orbitals are obtained from the pseudopotentials but in some "
            "cases better convergence may be obtained by adding extra random wavefunctions "
            "in addition to the atomic orbitals. See also random_unoccupied_start.",  
            "extra_random_lcao_states must be greater than 0. Terminating. ", DIAG_OPTIONS);

    If.RegisterInputKey("subdiag_groups", &lc.subdiag_groups, 1, 16, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Number of scalapack or elpa groups.",
            "subdiag_groups must be in the range (1 <= subdiag_groups <= 16). ", DIAG_OPTIONS);

    If.RegisterInputKey("system_charge", &lc.system_charge, -DBL_MAX, DBL_MAX, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Number of excess holes in the system (useful for doped systems). Example: 2 means system is missing two electrons ",
            "system_charge must be a real number. ", CONTROL_OPTIONS);

    If.RegisterInputKey("max_run_seconds", &lc.max_run_seconds, 0.0, DBL_MAX, 0.0,
            CHECK_AND_TERMINATE, OPTIONAL,
            "Wall time in seconds after which an electronic quench stops at the end of the current "
            "scf step, writes its restart files and exits, so that it can be continued with "
            "start_mode=\"Restart From File\" (QE max_seconds). 0 means no limit. ",
            "max_run_seconds must be non-negative. Terminating. ", CONTROL_OPTIONS);

    If.RegisterInputKey("tot_magnetization", &lc.tot_magnetization, -10000.0, 10000.0, -10000.0,
            CHECK_AND_TERMINATE, OPTIONAL,
            "Fixed total magnetization (number of up minus down electrons) for a spin polarized "
            "calculation with smeared occupations; each spin gets its own Fermi level. "
            "The default -10000 leaves the magnetization free. ",
            "tot_magnetization must lie in the range (-10000.0,10000.0). Terminating. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("occupation_electron_temperature_eV", &lc.occ_width, 0.0, 2.0, 0.04,
            CHECK_AND_FIX, OPTIONAL,
            "Target electron temperature when not using fixed occupations.  ",
            "occupation_electron_temperature_eV must lie in the range (0.0,2.0). Resetting to the default value of 0.04. ", OCCUPATION_OPTIONS);

    std::string stm_bias_str;
    If.RegisterInputKey("STM_bias", &stm_bias_str, "-1.0 1.0",
            CHECK_AND_FIX, OPTIONAL,
            "Bias values (V) for the STM calculation; the density is integrated over the energy window EF to EF+bias. ",
            "", CONTROL_OPTIONS);
    std::string stm_height_str;
    If.RegisterInputKey("STM_height", &stm_height_str, "2.0 4.0",
            CHECK_AND_FIX, OPTIONAL,
            "Height range for the STM calculation, measured above the largest z coordinate of the atoms. The vacuum must be along z. ",
            "", CONTROL_OPTIONS);

    If.RegisterInputKey("occupation_number_mixing", &lc.occ_mix, 0.0, 1.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Mixing parameter for orbital occupations when not using fixed occupations. ",
            "occupation_number_mixing must lie in the range (0.0,1.0). Resetting to the default value of 1.0. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("afd_cfac", &lc.afd_cfac, 0.0, 10.0, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Manual setting for the adaptive finite differencing parameter. ",
            "afd_cfac must lie in the range (0.0,10.0). Resetting to auto. ", CONTROL_OPTIONS);

    If.RegisterInputKey("adaptive_cmix", &lc.cmix, 0.0, 10.0, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Manual setting for the adaptive interpolation parameter. ",
            "adaptive_cmix must lie in the range (0.0,10.0). Resetting to auto. ", CONTROL_OPTIONS);

    If.RegisterInputKey("use_cmix", &lc.use_cmix, true, 
            "Use adaptive interpolation "
            "can improve energies/forces for some but not all systems. ", MISC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("semilocal_projectors", &lc.semilocal_projectors, 6, 40, 10,
            CHECK_AND_FIX, OPTIONAL,
            "Controls the number of semilocal projectors.",
            "semilocal_factor must lie in the range (6,40). Resetting to the default value of 10 ", CONTROL_OPTIONS);

    If.RegisterInputKey("MP_order", &lc.mp_order, 0, 5, 2, 
            CHECK_AND_FIX, OPTIONAL, 
            "Order of the Methfessel-Paxton occupation function (occupations_type MethfesselPaxton). 0 gives the "
            "Gaussian (error function) distribution. ",
            "MP_order must lie in the range (0,5). Resetting to the default value of 2. ", OCCUPATION_OPTIONS);

    If.RegisterInputKey("period_of_diagonalization", &lc.diag, 0, INT_MAX, 1, 
            CHECK_AND_FIX, OPTIONAL, 
            "Diagonalization period (per scf step). Mainly for debugging and should not be changed for production.", 
            "Diagonalization period must be greater than 0. Resetting to the default value of 1. ", DIAG_OPTIONS);

    If.RegisterInputKey("max_scf_steps", &lc.max_scf_steps, 0, INT_MAX, 100,
            CHECK_AND_FIX, OPTIONAL, 
            "Maximum number of self consistent steps to perform. Inner loop for hybrid functionals. ", 
            "max_scf_steps must be greater than 0. Resetting to the default value of 100 ", CONTROL_OPTIONS);

    If.RegisterInputKey("freeze_ldaU_steps", &lc.freeze_ldaU_steps, 1, INT_MAX, 500,
            CHECK_AND_FIX, OPTIONAL, 
            "Freeze the DFT+U occupations ns_occ after this SCF step. ", 
            "freeze_ldaU_steps must be greater than 1. Resetting to the default value of 500 ", CONTROL_OPTIONS);

    If.RegisterInputKey("max_exx_steps", &lc.max_exx_steps, 1, INT_MAX, 100,
            CHECK_AND_FIX, OPTIONAL, 
            "Maximum number of exact exchange outer steps (exchange operator updates) with hybrid functionals. "
            "Each outer step runs an inner SCF loop limited by max_scf_steps. ",
            "max_exx_steps must be greater than 0. Resetting to the default value of 100 ", CONTROL_OPTIONS);

    If.RegisterInputKey("tddft_steps", &lc.tddft_steps, 0, INT_MAX, 2000,
            CHECK_AND_FIX, OPTIONAL, 
            "Maximum number of tddft steps to perform. ", 
            "tddft steps must be greater than 0. Resetting to the default value of 2000 ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("tddft_start_state", &lc.tddft_start_state, 0, INT_MAX, 0,
            CHECK_AND_FIX, OPTIONAL, 
            "First state propagated in the TDDFT dynamics. Lower states keep fixed occupations and "
            "their contribution to the charge density does not change during the TDDFT run. ",
            "tddft_start_state must be 0 or larger. Resetting to 0. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("charge_pulay_order", &lc.charge_pulay_order, 1, 10, 5,
            CHECK_AND_FIX, OPTIONAL,
            "Number of previous steps to use when Pulay mixing is used to update the charge density.",
            "", MIXING_OPTIONS);

    If.RegisterInputKey("ldau_pulay_order", &lc.ldau_pulay_order, 1, 10, 5,
            CHECK_AND_FIX, OPTIONAL,
            "Number of previous steps to use when Pulay mixing is used to update the ldau occupation .",
            "", MIXING_OPTIONS);

    If.RegisterInputKey("ldau_pulay_scale", &lc.ldau_pulay_scale, 0.0, 1.0, 1.00,
            CHECK_AND_FIX, OPTIONAL,
            "Mixing factor applied to the residual in Pulay mixing of the DFT+U occupations. ",
            "ldau_pulay_scale must lie in the range (0.0,1.0). Resetting to the default value of 1.00 ", MIXING_OPTIONS);

    If.RegisterInputKey("unoccupied_tol_factor", &lc.unoccupied_tol_factor, 1.0, 100000.0, 1000.0,
            CHECK_AND_FIX, OPTIONAL,
            "When using the Davidson Kohn-Sham solver unoccupied states are converged to a less stringent tolerance than occupied orbitals with the ratio set by this parameter.",
            "unoccupied_tol_factor must lie in the range (1.0,100000.0). Resetting to the default value of 1000.0 ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("charge_pulay_refresh", &lc.charge_pulay_refresh, 1, INT_MAX, 100,
            CHECK_AND_FIX, OPTIONAL,
            "charge Pulay mixing reset steps.",
            "", MIXING_OPTIONS);
    If.RegisterInputKey("ldau_pulay_refresh", &lc.ldau_pulay_refresh, 1, INT_MAX, 100,
            CHECK_AND_FIX, OPTIONAL,
            "ldau pulay mixing reset steps",
            "", MIXING_OPTIONS);

    If.RegisterInputKey("charge_broyden_order", &lc.charge_broyden_order, 1, 12, 10,
            CHECK_AND_FIX, OPTIONAL,
            "Number of previous steps to use when Broyden mixing is used to update the charge density.",
            "", MIXING_OPTIONS);

    If.RegisterInputKey("charge_broyden_mag_weight", &lc.charge_broyden_mag_weight, 0.0, 100.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Weight of the magnetization density in the Broyden mixing metric for spin-polarized and "
            "noncollinear calculations. The charge enters the metric through its Hartree energy; the "
            "magnetization enters as (weight/pi) times the integral of |dm|^2, so the default of 1.0 "
            "matches the convention used by Quantum ESPRESSO. With 0 only the charge is in the metric "
            "(the behavior before version 8.0) and the magnetization is in effect mixed linearly, which "
            "can stall or diverge for magnetic systems. Values well below 1 can stall close to "
            "convergence and large values slow convergence. Ignored for non-spin-polarized runs and "
            "for Linear and Pulay mixing. The environment variable RMG_BROYDEN_MAG_WEIGHT overrides it.",
            "charge_broyden_mag_weight must lie in the range (0.0,100.0). Resetting to the default value of 1.0 ",
            MIXING_OPTIONS);

    If.RegisterInputKey("projector_expansion_factor", &lc.projector_expansion_factor, 0.5, 3.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "When using localized projectors the radius can be adjusted with this parameter. ",
            "projector_expansion_factor must lie in the range (0.5,3.0). Resetting to the default value of 1.0 ", PSEUDO_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("write_data_period", &lc.checkpoint, -5, 50000, -1,
            CHECK_AND_FIX, OPTIONAL,
            "How often to write checkpoint files during the initial quench in units of SCF steps. 0 or a negative "
            "value (the default -1) means every 5 steps (500 for TDDFT). During structural relaxations or molecular "
            "dynamics checkpoints are written each ionic step.",
            "", CONTROL_OPTIONS);

    If.RegisterInputKey("write_eigvals_period", &lc.write_eigvals_period, 1, 100, 5,
            CHECK_AND_FIX, OPTIONAL,
            "How often to output eigenvalues in units of scf steps. ",
            "write_eigvals_period must lie in the range (1,100). Resetting to the default value of 5. ", OUTPUT_OPTIONS);

    If.RegisterInputKey("max_md_steps", &lc.max_md_steps, 0, INT_MAX, 100,
            CHECK_AND_TERMINATE, OPTIONAL,
            "Maximum number of molecular dynamics steps to perform.",
            "max_md_steps must be a positive value. Terminating. ", MD_OPTIONS);

    If.RegisterInputKey("hartree_max_sweeps", &lc.hartree_max_sweeps, 5, 100, 10,
            CHECK_AND_FIX, OPTIONAL,
            "Maximum number of hartree iterations to perform per scf step. ",
            "hartree_max_sweeps must lie in the range (5,100). Resetting to the default value of 10. ", POISSON_OPTIONS);

    If.RegisterInputKey("hartree_min_sweeps", &lc.hartree_min_sweeps, 0, 5, 5,
            CHECK_AND_FIX, OPTIONAL,
            "Minimum number of hartree iterations to perform per scf step. ",
            "hartree_min_sweeps must lie in the range (0.5). Resetting to the default value of 5. ", POISSON_OPTIONS);

    If.RegisterInputKey("kohn_sham_pre_smoothing", &lc.eig_parm.gl_pre, 1, 5, 2,
            CHECK_AND_FIX, OPTIONAL,
            "Number of global grid pre-smoothing steps to perform before a "
            "multigrid preconditioner iteration. ",
            "kohn_sham_pre_smoothing must lie in the range (1,5). Resetting to the default value of 2. ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("kohn_sham_post_smoothing", &lc.eig_parm.gl_pst, 1, 5, 2,
            CHECK_AND_FIX, OPTIONAL,
            "Number of global grid post-smoothing steps to perform after a "
            "multigrid preconditioner iteration. ",
            "kohn_sham_post_smoothing must lie in the range (1,5). Resetting to the default value of 2. ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("kohn_sham_mucycles", &lc.eig_parm.mucycles, 1, 6, 3,
            CHECK_AND_FIX, OPTIONAL,
            "Number of multigrid preconditioned updates of the orbitals in each SCF step with the multigrid "
            "Kohn-Sham solver. Each update applies the Hamiltonian, the multigrid preconditioner and an "
            "orthogonalization. More updates converge the orbitals further per SCF step at a higher cost per step. "
            "For metals, if Broyden or Pulay mixing stalls or the residual oscillates late in the SCF, increasing "
            "this value (e.g. to 6) usually restores convergence, often in fewer SCF steps: the density mixing "
            "needs the orbitals converged well beyond the change in the density from step to step. Linear mixing "
            "is less sensitive to this. ",
            "kohn_sham_mucycles must lie in the range (1,6). Resetting to the default value of 3. ", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("kohn_sham_fd_order", &lc.kohn_sham_fd_order, 6, 12, 8,
            CHECK_AND_FIX, OPTIONAL,
            "RMG uses finite differencing to represent the kinetic energy operator "
            "and the accuracy of the representation is controllable by the "
            "kohn_sham_fd_order parameter. The default is 8 and is fine for most "
            "purposes but higher accuracy is obtainable with 10th or 12th order at "
            "the cost of some additional computational expense.",
            "kohn_sham_fd_order must lie in the range (6,12). Resetting to the default value of 8. ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("prolong_order", &lc.prolong_order, 0, 12, 10,
            CHECK_AND_FIX, OPTIONAL,
            "Debug option that controls interpolation order used to form the "
            "charge density and to compute the kinetic component of stress. "
            "If a value of 0 is selected then an FFT will be used. ",
            "prolong_order must lie in the range (0,12). Resetting to the default value of 10. ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("use_gpu_fd", &lc.use_gpu_fd, false, 
            "Use gpus for kohn-sham orbital finite differencing. Depending on the "
            "balance of hardware characteristics this can provide a significant "
            "speedup but individual testing is required. Experimental.", MISC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("force_grad_order", &lc.force_grad_order, 0, 12, 8,
            CHECK_AND_FIX, OPTIONAL,
            "Atomic forces may be computed to varying degrees of accuracy depending "
            "on the requirements of a specific problem. A value of 0 implies highest "
            "accuracy which is obtained by using FFTs in place of finite differencing. A value "
            "other than 0 must equal kohn_sham_fd_order, otherwise FFTs (0) are used. ",
            "force_grad_order must lie in the range (0,12). Resetting to the default value of 8. ", MD_OPTIONS);

    If.RegisterInputKey("kohn_sham_coarse_time_step", &lc.eig_parm.sb_step, 0.0, 1.2, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Time step to use in the kohn-sham multigrid solver on the coarse levels. ",
            "kohn_sham_coarse_time_step must lie in the range (0.0,1.2). Resetting to the default value of 1.0. ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("kohn_sham_time_step", &lc.eig_parm.gl_step, 0.0, 2.0, 0.66,
            CHECK_AND_FIX, OPTIONAL,
            "Smoothing timestep to use on the fine grid in the kohn-sham multigrid preconditioner. ",
            "kohn_sham_time_step must lie in the range (0.0,2.0). Resetting to the default value of 0.66. ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("kohn_sham_mg_timestep", &lc.eig_parm.mg_timestep, 0.0, 2.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "timestep for multigrid correction. ",
            "kohn_sham_mg_step must lie in the range (0.0,2.0). Resetting to the default value of 1.0 ", KS_SOLVER_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("poisson_pre_smoothing", &lc.poi_parm.gl_pre, 1, 6, 2,
            CHECK_AND_FIX, OPTIONAL,
            "Number of global hartree grid pre-smoothing steps to perform before a multigrid iteration. ",
            "poisson_pre_smoothing must lie in the range (1,6). Resetting to the default value of 2. ", POISSON_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("poisson_post_smoothing", &lc.poi_parm.gl_pst, 1, 6, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Number of global hartree grid post-smoothing steps to perform after a multigrid iteration. ",
            "", POISSON_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("poisson_mucycles", &lc.poi_parm.mucycles, 1, 4, 3,
            CHECK_AND_FIX, OPTIONAL,
            "Number of mu (also known as W) cycles to use in the hartree multigrid solver. ",
            "poisson_mucycles must lie in the range (1,4). Resetting to the default value of 3. ", POISSON_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("poisson_finest_time_step", &lc.poi_parm.gl_step, 0.4, 1.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Time step to use in the poisson multigrid solver on the finest level. ",
            "poisson_finest_time_step must lie in the range (0.4,1.0). Resetting to the default value of 1.0. ", POISSON_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("poisson_coarse_time_step", &lc.poi_parm.sb_step, 0.4, 1.0, 0.8,
            CHECK_AND_FIX, OPTIONAL,
            "Time step to use in the poisson multigrid solver on the coarse levels. ",
            "poisson_coarse_time_step must lie in the range (0.4,1.0). Resetting to the default value of 0.8. ", POISSON_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("poisson_coarsest_steps", &lc.poi_parm.coarsest_steps, 10, 100, 25,
            CHECK_AND_FIX, OPTIONAL,
            "Number of smoothing steps to use on the coarsest level in the hartree multigrid solver. ",
            "poisson_coarsest_steps must lie in the range (10,100). Resetting to the default value of 25. ", POISSON_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("kohn_sham_mg_levels", &lc.eig_parm.levels, -1, 6, -1,
            CHECK_AND_FIX, OPTIONAL,
            "Number of multigrid levels to use in the kohn-sham multigrid preconditioner. -1 (the default) selects it automatically. ",
            "kohn_sham_mg_levels must lie in the range (-1,6) where -1=automatic. Resetting to the default value of automatic (-1). ", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("poisson_mg_levels", &lc.poi_parm.levels, -1, 6, -1,
            CHECK_AND_FIX, OPTIONAL,
            "Number of multigrid levels to use in the hartree multigrid solver. -1 (the default) selects it automatically. ",
            "poisson_mg_levels must lie in the range (-1,6) where -1=automatic. Resetting to the default value of automatic (-1). ",
            POISSON_OPTIONS);

    If.RegisterInputKey("scalapack_block_factor", &lc.scalapack_block_factor, 0, 256, 0,
            CHECK_AND_FIX, OPTIONAL,
            "Block size to use with scalapack. Optimal value is dependent on matrix size and system hardware. ",
            "scalapack_block_factor must lie in the range (0,256). The default value of 0 means autoset. ", DIAG_OPTIONS);

    If.RegisterInputKey("non_local_block_size", &lc.non_local_block_size, -1, 40000, -1,
            CHECK_AND_FIX, OPTIONAL,
            "Number of states per block when applying the non-local and S operators, "
            "and per call of the multigrid solver (including the GPU solver, whose "
            "device memory grows with it; see the memory report in the log). By "
            "default (-1) it is set automatically to about a third of the states, "
            "and to all states for hybrid functionals and the davidson solver, which "
            "always use all states. A value set here is rounded up to a multiple of "
            "the number of threads times the coalesce factor. Larger values can be "
            "faster but need more memory. Expert option. ",
            "non_local_block_size must be -1 (automatic) or lie in the range (1,40000). Resetting to automatic. ", PERF_OPTIONS);

    If.RegisterInputKey("E_POINTS", &lc.E_POINTS, 1, INT_MAX, 201,
            CHECK_AND_FIX, OPTIONAL,
            "number of E points for ldos and sts calculation",
            "");

    If.RegisterInputKey("md_number_of_nose_thermostats", &lc.nose.m, 5, 5, 5,
            CHECK_AND_FIX, OPTIONAL,
            "Number of Nose thermostats to use during Constant Volume and Temperature MD.",
            "", MD_OPTIONS);

    If.RegisterInputKey("dynamic_time_delay", &lc.relax_steps_delay, 5, 5, 5,
            CHECK_AND_FIX, OPTIONAL,
            "Internal: steps before the dynamic ionic time step may increase. Fixed at 5. ",
            "", MD_OPTIONS);

    If.RegisterInputKey("dynamic_time_counter", &lc.relax_steps_counter, 0, 0 , 0,
            CHECK_AND_FIX, OPTIONAL,
            "Internal: dynamic time step counter written to restart files. Not for user input. ",
            "", MD_OPTIONS);

    If.RegisterInputKey("scf_steps_offset", &lc.scf_steps, 0, 0, 0,
            CHECK_AND_FIX, OPTIONAL,
            "Internal step counter. Not for user input. ",
            "");

    If.RegisterInputKey("total_scf_steps_offset", &lc.total_scf_steps, 0, 0, 0,
            CHECK_AND_FIX, OPTIONAL,
            "Internal step counter. Not for user input. ",
            "");

    If.RegisterInputKey("md_steps_offset", &lc.md_steps, 0, 0, 0,
            CHECK_AND_FIX, OPTIONAL,
            "Internal step counter. Not for user input. ",
            "");

    If.RegisterInputKey("nccl_num_nodes", &pelc.nccl_num_nodes, 1, INT_MAX, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Number of nodes in each NCCL communicator. 1 (the default) uses NCCL only within a node. ",
            "nccl_num_nodes must be a positive integer. Resetting to 1. ", CONTROL_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("coalesce_factor", &pelc.coalesce_factor, 1, 24, 4,
            CHECK_AND_FIX, OPTIONAL,
            "Number of MPI ranks whose grids are combined with coalesce_type partial. ",
            "coalesce_factor must lie in the range (1,24). Resetting to default value of 4.", CONTROL_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("coalesce_type", NULL, &lc.coalesce_type, "auto",
                     CHECK_AND_TERMINATE, OPTIONAL, coalesce_type,
"Grid coalescence for the multigrid solver. full runs the "
"multigrid solver on the GPU with all grid points of a state "
"on one GPU (wavefunctions are transposed with MPI_Alltoallv); "
"it needs a CUDA or HIP build and norm-conserving "
"pseudopotentials and works best with GPU aware MPI. partial "
"combines the grids of coalesce_factor MPI ranks and must be set "
"up manually (see coalesce_factor); it can be used with or "
"without GPUs. "
"none turns coalescence off. auto (the default) selects full "
"for CUDA and HIP builds and none otherwise (CPU and SYCL "
"builds). ",
                     "coalesce_type must be either \"auto\", \"none\", \"full\" or \"partial\". Terminating. ", CONTROL_OPTIONS|EXPERT_OPTION);
    
    If.RegisterInputKey("charge_density_mixing", &lc.init_mix, 0.0, 1.0, 0.5,
            CHECK_AND_FIX, OPTIONAL,
            "Proportion of the current charge density to replace with the new density after each scf step when linear mixing is used. ",
            "charge_density_mixing must lie in the range (0.0, 1.0) Resetting to the default value of 0.5. ", MIXING_OPTIONS);

    If.RegisterInputKey("ldau_mixing", &lc.ldau_mix, 0.0, 1.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Proportion of the current ldau occupation to replace with the new ones after each scf step when linear mixing is used. ",
            "charge_density_mixing must lie in the range (0.0, 1.0) Resetting to the default value of 1.0. ", MIXING_OPTIONS);

    If.RegisterInputKey("drho_precond_q0", &lc.drho_q0, 0.0, 10.0, 0.25,
            CHECK_AND_FIX, OPTIONAL,
            "Kerker type preconditioning the charge density residual by q^2/(q^2+q0^2) "
            "See Kresse and Furthmueller,  Computational Materials Science 6 (1996) 15-50  ",
            "drho_precond_q0 must lie between (0.0,10.0). Resetting to the default value of 0.25. ", MIXING_OPTIONS);

    If.RegisterInputKey("resta_beta", &lc.resta_beta, 0.0, 1000.0, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Beta parameter for resta charge density preconditioning. The default value "
            "of 0.0 means the value is determined automatically. ",
            "resta_beta must lie between (0.0, 1000.0). Resetting to the default value of 0.0. ", MIXING_OPTIONS);

    If.RegisterInputKey("folded_spectrum_width", &lc.folded_spectrum_width, 0.10, 1.0, 0.3,
            CHECK_AND_FIX, OPTIONAL,
            "Submatrix width to use as a fraction of the full spectrum. "
            "The folded spectrum width ranges from 0.10 to 1.0. For insulators and "
            "semiconductors a value of 0.3 is appropriate. For metals values between "
            "0.15 to 0.2 tend to be better. The default value is 0.3 ",
            "folded_spectrum_width must lie in the range (0.10,1.0). Resetting to the default value of 0.3. ", DIAG_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("folded_spectrum_iterations", &lc.folded_spectrum_iterations, 0, 20, 2,
            CHECK_AND_FIX, OPTIONAL,
            "Number of folded spectrum iterations to perform. ",
            "folded_spectrum_iterations must lie in the range (0,20). Resetting to the default value of 2. ", DIAG_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("use_cpdgemr2d", &lc.use_cpdgemr2d, true, 
            "if set to true, we use Cpdgemr2d to change matrix distribution");

    //RMG2BGW options
    If.RegisterInputKey("use_symmetry", &lc.is_use_symmetry, 0, 2, 2, 
            CHECK_AND_FIX, OPTIONAL,
            "0: never use symmetry, 1: always use symmetry, 2 (the default): use symmetry except for gamma point calculations. ",
            "use_symmetry must be 0, 1 or 2. Resetting to 2. ", CELL_OPTIONS);

    If.RegisterInputKey("frac_symmetry", &lc.frac_symm, true, 
            "For supercell calculation, one can disable the fractional translation symmetry", CELL_OPTIONS);

    If.RegisterInputKey("rmg2bgw", &lc.rmg2bgw, false, 
            "Write wavefunction in G-space to BerkeleyGW WFN file.", MISC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("ecutrho", &lc.ecutrho, 0.0, 10000.0, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "ecut for rho in unit of Ry. ",
            " ");

    If.RegisterInputKey("ecutwfc", &lc.ecutwfc, 0.0, 10000.0, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "ecut for wavefunctions in unit of Ry. ",
            " ");

    If.RegisterInputKey("vxc_diag_nmin", &lc.vxc_diag_nmin, 1, 10000, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Minimum band index for diagonal Vxc matrix elements. ",
            "vxc_diag_nmin must lie in the range (1, 10000). Resetting to the default value of 1. ");

    If.RegisterInputKey("vxc_diag_nmax", &lc.vxc_diag_nmax, 1, 10000, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Maximum band index for diagonal Vxc matrix elements. ",
            "vxc_diag_nmax must lie in the range (1, 10000). Resetting to the default value of 1. ");

    If.RegisterInputKey("max_nlradius", &lc.max_nlradius, 2.0, 10000.0, 10000.0,
            CHECK_AND_FIX, OPTIONAL,
            "maximum radius for non-local projectors ",
            " ", PSEUDO_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("min_nlradius", &lc.min_nlradius, 1.0, 10000.0, 2.0,
            CHECK_AND_FIX, OPTIONAL,
            "minimum radius for non-local projectors ",
            " ", PSEUDO_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("max_qradius", &lc.max_qradius, 2.0, 10000.0, 10000.0,
            CHECK_AND_FIX, OPTIONAL,
            "maximum radius for qfunc in ultra-pseudopotential ",
            " ", PSEUDO_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("min_qradius", &lc.min_qradius, 1.0, 10000.0, 2.0,
            CHECK_AND_FIX, OPTIONAL,
            "minimum radius for qfunc in ultra-pseudopotential ",
            " ", PSEUDO_OPTIONS|EXPERT_OPTION);

    // Testing options
    If.RegisterInputKey("test_energy", &lc.test_energy, -1.0e9, 1.0e9, (double)NAN,
            CHECK_AND_FIX, OPTIONAL,
            "Expected final energy for testing. ",
            "test_energy must lie in the range (-1.0e9,1.0e9). Ignoring. ", TESTING_OPTIONS);

    If.RegisterInputKey("test_energy_tolerance", &lc.test_energy_tolerance, 1.0e-8, 1.0e-4, 1.0e-7,
            CHECK_AND_FIX, OPTIONAL,
            "Test final energy tolerance. ",
            "test_energy_tolerance must lie in the range (1.0e-8,1.0e-4). Resetting to the default value of 1.0e-7. ", TESTING_OPTIONS);

    If.RegisterInputKey("test_steps", &lc.test_steps, 0, 1000, 0,
            CHECK_AND_FIX, OPTIONAL,
            "Expected number of scf steps for testing. ",
            "test_steps must lie in the range (0,1000). Ignoring. ", TESTING_OPTIONS);

    If.RegisterInputKey("test_steps_tolerance", &lc.test_steps_tolerance, 0, 10, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Test scf steps tolerance. ",
            "test_steps_tolerance must lie in the range (0,10). Ignoring. ", TESTING_OPTIONS);

    If.RegisterInputKey("test_bond_length", &lc.test_bond_length, 0.0 , 20.0, (double)NAN,
            CHECK_AND_FIX, OPTIONAL,
            "Expected dimer bond length for testing. ",
            "bond length must lie in the range (0.0, 20.0). Ignoring. ", TESTING_OPTIONS);

    If.RegisterInputKey("test_bond_length_tolerance", &lc.test_bond_length_tolerance, 1.0e-4, 1.0e-1, 1.0e-3,
            CHECK_AND_FIX, OPTIONAL,
            "Test bond length tolerance. ",
            "test_bond_length_tolerance must lie in the range (1.0e-4,1.0e-1). Resetting to the default value of 1.0e-3. ", TESTING_OPTIONS);

    If.RegisterInputKey("epsg_guard", &lc.epsg_guard, 0.0, 1.0e-5, 1.0e-7,
            CHECK_AND_FIX, OPTIONAL,
            "GGA guard value for low density regions. ",
            "epsg_guard must lie in the range (0.0,1.0e-5). Ignoring. ", CONTROL_OPTIONS);

    If.RegisterInputKey("epsg_guard_spin", &lc.epsg_guard_spin, 0.0, 1.0e-5, 4.0e-7,
            CHECK_AND_FIX, OPTIONAL,
            "GGA guard value for low density regions used by the spin-polarized (and noncollinear) "
            "gradient exchange, on the same scale as epsg_guard. The default keeps strongly polarized "
            "systems with vacuum stable. Set it equal to epsg_guard to bring spin-polarized and unpolarized "
            "results at zero polarization close together; differences of order 1e-5 Ha for a 64-atom cell remain "
            "because the spin-polarized and unpolarized correlation formulas are evaluated differently. ",
            "epsg_guard_spin must lie in the range (0.0,1.0e-5). Ignoring. ", CONTROL_OPTIONS);


    // Booleans next. Booleans are never required.

#if CUDA_ENABLED || HIP_ENABLED || SYCL_ENABLED
    If.RegisterInputKey("use_cublasxt", &lc.use_cublasxt, false,
            "This flag enables the use of the cublasxt library in place of the standard cublas library with cuda enabled builds. With hip and sycl enabled builds matrix multiplications use the Tiled-MM library instead. Intended for use when GPU memory is constrained.", CONTROL_OPTIONS);

    If.RegisterInputKey("projectors_on_host", &lc.projectors_on_host, false,
            "Keep the nonlocal projectors (beta functions) in host memory only instead of also storing a copy in GPU memory. "
            "Delocalized projectors in large cells can need more GPU memory than everything else combined. Requires "
            "use_cublasxt=\"true\", which moves them through the GPU in tiles. This is slower than keeping them on the "
            "GPU, so use it only when they do not fit. ", CONTROL_OPTIONS);
#endif

    If.RegisterInputKey("use_rmm_diis", &lc.use_rmm_diis, true,
            "Flag indicating whether or not to use the RMM-DIIS algorithm in the multigrid solver.", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("random_unoccupied_start", &lc.random_unoccupied_start, true,
            "Multigrid solver with an LCAO start: after the initial subspace diagonalization the upper half "
            "of the unoccupied states (at least 8) is replaced by smooth random states. The multigrid solver "
            "converges each state to the eigenvector nearest its start, and in metals and high symmetry cells "
            "the atomic orbitals can miss states, which the SCF then never finds or finds late (a 32 atom Cu "
            "cell converged 0.22 Ha too high). Occupied states and the lower unoccupied states keep their LCAO "
            "start. Not used with davidson, for restarts or for band structure runs. ", KS_SOLVER_OPTIONS);

#if SYCL_ENABLED
    const bool batch_default = true;
#else
    const bool batch_default = false;
#endif
    If.RegisterInputKey("batch_preconditioner", &lc.batch_preconditioner, batch_default,
            "Apply the Davidson multigrid preconditioner to all unconverged states at once (complex orbitals, "
            "collinear). On the GPU in SYCL builds (single precision, as the per-state preconditioner), on the "
            "host threads otherwise. In SYCL builds the halo exchange passes device buffers to MPI, which needs a "
            "GPU-aware MPI (the default on Aurora). Default true for SYCL builds and false otherwise. ", PERF_OPTIONS);

    If.RegisterInputKey("batch_density", &lc.batch_density, batch_default,
            "Interpolate the orbitals to the density grid and accumulate the density for all occupied states at "
            "once (complex orbitals, collinear, density grid ratio 2, orthogonal cells). On the GPU in SYCL builds, "
            "on the host threads otherwise. In SYCL builds the halo exchange passes device buffers to MPI, which "
            "needs a GPU-aware MPI (the default on Aurora). Default true for SYCL builds and false otherwise. ", PERF_OPTIONS);

    If.RegisterInputKey("exx_ace", &lc.exx_ace, false,
            "Use the adaptively compressed exchange operator (ACE) in the inner SCF loop of hybrid functional "
            "calculations. After every exact exchange step the exchange vectors V_x psi_i are compressed into a "
            "Hermitian operator -xi xi^H that acts on any vector. Without it each orbital gets its own fixed "
            "exchange vector (slot vectors), which only works with the multigrid solver and uses linear charge "
            "mixing and one mu-cycle per step. With ACE the davidson solver can be used while exact exchange is "
            "active, the multigrid solver keeps all its mu-cycles, Pulay or Broyden charge mixing is used in the "
            "inner loop and all states are diagonalized as one block (as with slot vectors). Neither is better in "
            "general: ACE often needs fewer outer steps, but slot-vector inner steps with the multigrid solver are "
            "several times cheaper, and which is faster in wall-clock time depends on the system. Both converge "
            "to the same total energy within the convergence criteria. exx_energy_convergence_criterion then applies to the change of "
            "the total energy, and the outer loop energies are printed with 9 decimals. Default: on with the "
            "davidson kohn_sham_solver (without it the exact exchange steps would fall back to the multigrid "
            "solver), off with multigrid; setting it in the input overrides both. ",
            XC_OPTIONS);

    If.RegisterInputKey("use_block_diag", &lc.use_block_diag, true,
            "Flag indicating whether or not to use block diagonalization.", KS_SOLVER_OPTIONS);

    If.RegisterInputKey("use_bessel_projectors", &lc.use_bessel_projectors, false,
            "When a semi-local pseudopotential is being used projectors will be generated using Bloechl's procedure with Bessel functions as the basis set if this is true.", PSEUDO_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("ecp_projector_tolerance", &lc.ecp_projector_tolerance, 1.0e-8, 1.0e-2, 1.0e-4,
            CHECK_AND_FIX, OPTIONAL,
            "Gaussian effective core potentials such as ccECPs (pseudopotential files with a .nwchem or .ecp extension) are "
            "converted to separable form by diagonalizing the exact kernel. This sets the accuracy of the separable "
            "form in Ha for the low energy components that dominate the wavefunctions. Smaller values are more accurate but generate more non-local projectors. ",
            "ecp_projector_tolerance must lie in the range (1.0e-8,1.0e-2). Resetting to the default value of 1.0e-4. ", PSEUDO_OPTIONS);

    If.RegisterInputKey("write_orbital_overlaps", &lc.write_orbital_overlaps, false,
            "If true the orbital overlap matrix from successive MD steps is written.", OUTPUT_OPTIONS);

    If.RegisterInputKey("kohn_sham_ke_fft", &lc.kohn_sham_ke_fft, false,
            "Special purpose flag which will force use of an FFT for the kinetic energy operator.", MISC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("fast_density", &lc.fast_density, false,
            "Use a faster but less accurate method to generate the charge density from the electronic wavefunctions. "
            "As the cutoff (grid-density) increases this method improves in accuracy. This option should be set to "
            "false if you receive warnings about negative charge densities after interpolation.", MISC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("adaptive_convergence", &lc.adaptive_convergence, false,
            "Parameters that control initial SCF convergence are adaptively modified. "
            "Affected parameters include density mixing and preconditioning and electron temperature.", MISC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("lcao_use_empty_orbitals", &lc.lcao_use_empty_orbitals, false,
            "Some pseudopotentials contain unbound atomic orbitals and this flag indicates "
            "whether or not they should be used for LCAO starts.", MISC_OPTIONS);

    If.RegisterInputKey("write_serial_restart", &lc.write_serial_restart, false,
            "RMG normally writes parallel restart files. These require that restarts have the "
            "same processor topology. If write_serial_restart = \"true\" then RMG will also "
            "write a serial restart file that can be used with a different processor topology ", CONTROL_OPTIONS);

    If.RegisterInputKey("read_serial_restart", &lc.read_serial_restart, false,
            "Directs RMG to read from serial restart files. Normally used when changing "
            "the processor topology used during a restart run ", CONTROL_OPTIONS);

    If.RegisterInputKey("write_qmcpack_restart", &lc.write_qmcpack_restart, false,
            "If true then a QMCPACK restart file is written at the end of the run. "
            "The legacy writer (qmcpack_restart_parallel = \"false\") also writes serial restart files. "
            "This also sets localize_localpp = \"false\" for the whole run, which changes the total "
            "energy slightly; set localize_localpp = \"false\" in runs without the QMCPACK file "
            "whose energies are compared with it.", CONTROL_OPTIONS);

    If.RegisterInputKey("qmcpack_restart_parallel", &lc.qmcpack_restart_parallel, true,
            "If true the QMCPACK restart file is written by all MPI ranks directly from memory, "
            "without serial restart files. Runs with spinors, AFM, coalescing or several images "
            "use the legacy writer.", CONTROL_OPTIONS);

    If.RegisterInputKey("qmcpack_restart_states", &lc.qmcpack_restart_states, 0, INT_MAX, 0,
            CHECK_AND_FIX, OPTIONAL,
            "Number of states per k-point and spin written to the QMCPACK restart file by the parallel writer. "
            "0 writes all states.",
            "qmcpack_restart_states must be 0 or positive. Resetting to 0. ", CONTROL_OPTIONS);

    If.RegisterInputKey("write_qmcpack_restart_localized", &lc.write_qmcpack_restart_localized, false,
            "If true then a QMCPACK restart file for localized orbitals", CONTROL_OPTIONS);

    If.RegisterInputKey("compressed_infile", &lc.compressed_infile, true,
            "Flag indicating whether or not parallel restart wavefunction file uses compressed format.", CONTROL_OPTIONS);

    If.RegisterInputKey("compressed_outfile", &lc.compressed_outfile, true,
            "Flag indicating whether or not  parallel output wavefunction file uses compressed format.", CONTROL_OPTIONS);

    If.RegisterInputKey("alt_laplacian", &lc.alt_laplacian, true,
            "Flag indicating whether or not to use alternate laplacian weights for some operators.", MISC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("use_alt_zgemm", &lc.use_alt_zgemm, false,
            "Flag indicating whether or not to use alternate zgemm implementation.", PERF_OPTIONS);

    If.RegisterInputKey("sqrt_interpolation", &lc.sqrt_interpolation, false,
            "Flag indicating whether or not to use square root technique for density interpolation.", MISC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("renormalize_forces", &lc.renormalize_forces, true,
            "Flag indicating whether or not to renormalize forces.", MD_OPTIONS);

    If.RegisterInputKey("coalesce_states", &lc.coalesce_states, false,
            "Flag indicating whether or not to coalesce states.", CONTROL_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("localize_projectors", &lc.localize_projectors, true,
            "The Beta function projectors for a particular ion decay rapidly "
            "in real-space with increasing r. For large cells truncating the "
            "real-space representation of the projector can lead to "
            "significant computational savings with a small loss of accuracy. "
            "For smaller cells the computational cost is the same for localized "
            "or delocalized projectors so it is better to set localize_projectors "
            "to false.", PSEUDO_OPTIONS);

    If.RegisterInputKey("localize_localpp", &lc.localize_localpp, true,
            "The local potential associated with a particular ion also decays "
            "rapidly in real-space with increasing r. As with beta projectors "
            "truncating the real-space representation for large cells can lead "
            "to significant computational savings with a small loss of accuracy "
            "but it should be set to false for small cells.", PSEUDO_OPTIONS);

    If.RegisterInputKey("write_pseudopotential_plots", &lc.write_pp_flag, false,
            "Flag to indicate whether or not to write pseudopotential plots. ", OUTPUT_OPTIONS);

    If.RegisterInputKey("equal_initial_density", &lc.init_equal_density_flag, false,
            "Specifies whether to set initial up and down density to be equal.");

    If.RegisterInputKey("write_pdos", &lc.pdos_flag, false,
            "Flag to write partial density of states.", OUTPUT_OPTIONS);

    If.RegisterInputKey("initial_diagonalization", &lc.initdiag, true, 
            "Perform initial subspace diagonalization.", DIAG_OPTIONS);

    If.RegisterInputKey("verbose", &lc.verbose, false,
            "Flag for writing out extra information ", CONTROL_OPTIONS);

    If.RegisterInputKey("flush_output", &lc.flush_output, false,
            "If set to true SCF output is immediately flushed to stdout and the log file is synced to "
            "storage (fsync) after every SCF step, which can be useful for debugging or for following a run "
            "that may crash, but can degrade performance badly on a busy parallel file system. Without it the "
            "log is still flushed after every SCF step and can be followed while the run goes on. ", CONTROL_OPTIONS);

    If.RegisterInputKey("folded_spectrum", &lc.use_folded_spectrum, false, 
            "When the number of eigenvectors is large using folded_spectrum is "
            "substantially faster than standard diagonalization. It also tends "
            "to converge better for metallic systems. It works with the "
            "multigrid kohn_sham_solver but not the davidson solver. ", DIAG_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("use_energy_correction", &lc.use_energy_correction, false, 
            "Experimental energy correction term ", CONTROL_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("use_numa", &lc.use_numa, false, 
            "Numa stands for Non Uniform Memory Access and means that the main "
            "memory of a computer is organized into seperate distinct banks. "
            "Each bank is then attached to a CPU core or group of cores and "
            "while all cores can normally access all banks the access speed "
            "is faster for directly attached banks. Ensuring that individual "
            "CPU cores mostly access memory in banks they are directly attached "
            "to can have a large impact on performance. Process mapping that "
            "does this can normally be done when jobs are submitted and run "
            "via arguments to mpirun/mpiexec but if this is not done setting "
            "use_numa to true will cause RMG to attempt it. ",
            PERF_OPTIONS);

    If.RegisterInputKey("use_hwloc", &lc.use_hwloc, false, 
            "Use internal hwloc setup if available. If both this and use_numa are true hwloc takes precedence.", PERF_OPTIONS);

    If.RegisterInputKey("use_async_allreduce", &lc.use_async_allreduce, true, 
            "RMG uses MPI_Allreduce function calls in several places and for "
            "large problems these can account for a significant fraction of the "
            "total run time. In most cases using the asynchronous MPI versions "
            "of the functions is faster but this is not true for all platforms "
            "and in that case setting this flag to false can improve performance.", PERF_OPTIONS);

    If.RegisterInputKey("mpi_queue_mode", &lc.mpi_queue_mode, true, 
            "Use mpi queue mode.", PERF_OPTIONS);

    If.RegisterInputKey("spin_manager_thread", &lc.spin_manager_thread, true, 
            "When mpi_queue_mode is enabled the manager thread spins instead of sleeping.", PERF_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("spin_worker_threads", &lc.spin_worker_threads, true, 
            "When mpi_queue_mode is enabled the worker threads spin instead of sleeping.", PERF_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("relax_dynamic_timestep", NULL, false,
            "Flag indicating whether or not to use dynamic timesteps in relaxation mode. ", MD_OPTIONS);

    If.RegisterInputKey("freeze_occupied", NULL, false,
            "Flag indicating whether or not to freeze the density and occupied orbitals after a restart. ", MISC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("relax_max_force", &lc.thr_frc, 0.0, DBL_MAX, 2.5E-3,
            CHECK_AND_FIX, OPTIONAL,
            "Force value at which an ionic relaxation is considered to be converged. ",
            "relax_max_force must be a positive value. Resetting to default value of 2.5e-03. ", MD_OPTIONS);

    If.RegisterInputKey("md_randomize_velocity", &lc.nose.randomvel, true,
            "The initial ionic velocities for a molecular dynamics run are randomly initialized to the target temperature.", MD_OPTIONS);

    If.RegisterInputKey("rms_convergence_criterion", &lc.thr_rms, 0.0, 1.0e-3, 1.0e-7,
            CHECK_AND_FIX, OPTIONAL,
            "The RMS value of the change in the total potential from step to step "
            "where we assume self consistency has been achieved.",
            "rms_convergence_criterion must lie in the range (0.0,1.0e-3). Resetting to default value of 1.0e-7. ", CONTROL_OPTIONS);

    If.RegisterInputKey("stress_convergence_criterion", &lc.thr_stress, 0.0, 5.0e+1, 0.5,
            CHECK_AND_FIX, OPTIONAL,
            "Cell relaxations are converged when every movable stress tensor component (see cell_movable) is below this value in kbar. ",
            "stress_convergence_criterion must lie in the range (0.0,50). Resetting to default value of 0.5. ", CONTROL_OPTIONS);

    If.RegisterInputKey("energy_convergence_criterion", &lc.thr_energy, 1.0e-20, 1.0e-7, 1.0e-10,
            CHECK_AND_FIX, OPTIONAL,
            "The RMS value of the estimated change in the total energy per step where we assume self "
            "consistency has been achieved. ",
            "energy_convergence_criterion must lie in the range (1.0e-20,1.0e-7). Resetting to default value of 1.0e-10. ", CONTROL_OPTIONS);

    If.RegisterInputKey("energy_convergence_count", &lc.energy_convergence_count, 1, 10, 2,
            CHECK_AND_FIX, OPTIONAL,
            "Number of consecutive SCF steps for which the estimated energy change must stay below "
            "energy_convergence_criterion (or the EXX inner loop threshold) before the SCF is considered "
            "converged. The estimate fluctuates from step to step, so a single small value can end a run "
            "early. 1 gives the old behavior. ",
            "energy_convergence_count must lie in the range (1,10). Resetting to the default value of 2. ", CONTROL_OPTIONS);

    If.RegisterInputKey("exx_convergence_criterion", &lc.exx_convergence_criterion, 1.0e-12, 1.0e-6, 1.0e-9,
            CHECK_AND_FIX, OPTIONAL,
            "EXX outer loop exit criterion on vexx_rms, the RMS change of the exchange vectors V_x psi_i from one "
            "outer step to the next (printed as vexx_rms). It is used only on outer steps that replace the exchange "
            "(exx_vexx_mixing 1, see there), and not with exx_ace when exx_energy_convergence_criterion is set. "
            "This is a test on the exchange potential, not on an energy; exx_energy_convergence_criterion is the "
            "corresponding test in Ha. Whichever criterion is met first ends the outer loop. ",
            "exx_convergence_criterion must lie in the range (1.0e-12,1.0e-6). Resetting to default value of 1.0e-9. ", XC_OPTIONS);

    If.RegisterInputKey("exx_filter_fraction", &lc.exx_filter_fraction, 0.1, 1.0, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "The wavefunctions used for the exact exchange kernel are filtered in G-space "
            "by this fraction with the default value of 1.0 meaning no filtering. ",
            "exx_filter_fraction must lie in the range (0.1, 1.0). Resetting to default value of 1.0. ",
            XC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("exx_energy_convergence_criterion", &lc.exx_energy_convergence_criterion, 0.0, 1.0e-2, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Optional EXX outer loop exit criterion in Ha. With slot-vector exchange (exx_ace off) it applies to "
            "exx_delta = |f1 - (f0+f2)/2|, where f0, f1 and f2 are the Fock energies of the previous and current "
            "orbitals (the quantity Quantum ESPRESSO calls dexx), which has to stay below it on two consecutive "
            "outer steps; setting it also turns on the over-relaxation of exx_vexx_mixing. With exx_ace it applies "
            "to the total energy instead: two consecutive changes between outer steps below it (exx_delta is far "
            "smaller than the energy error with ACE). 0 disables it, and the outer loop then stops "
            "on exx_convergence_criterion or on a single total energy change below 1e-7 Ha. ",
            "exx_energy_convergence_criterion must lie in the range (0,1.0e-2). Resetting to default value of 0. ", XC_OPTIONS);

    If.RegisterInputKey("exx_energy_stop", &lc.exx_energy_stop, true,
            "Slot-vector exchange only (not exx_ace). "
            "Let the EXX outer loop also stop once the total energy has converged: two consecutive changes of the "
            "total energy between outer steps below 10 times exx_energy_convergence_criterion, with exx_delta "
            "within 10 times that criterion. Near convergence exx_delta can decrease slowly while the energy no "
            "longer changes. Set it to false for the tightest consistency between the orbitals and their exchange, "
            "e.g. for QMCPACK: the outer loop then runs until exx_delta (twice in a row) or vexx_rms is below its "
            "criterion, and the single-step energy test used without exx_energy_convergence_criterion is off too.",
            XC_OPTIONS);

    If.RegisterInputKey("exx_vexx_mixing", &lc.exx_vexx_mixing, 0.0, 2.0, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Mixing of the exchange potential at each EXX outer step: vexx = a*vexx_new + (1-a)*vexx_old, where "
            "vexx_old is the previous exchange applied to the current orbitals. 0 (the default) over-relaxes with "
            "a = 1.2 from the second outer step on in collinear runs with exx_energy_convergence_criterion set "
            "(1 for noncollinear and spin-orbit runs, and without that criterion), and "
            "falls back to 1 if the exchange residual (vexx_rms) grows by more than 2x in one step or on two "
            "consecutive steps (growth within 10x of exx_convergence_criterion is ignored as noise). With a factor other than 1, vexx_rms measures the error of the extrapolation, not "
            "the change of the exchange, and exx_convergence_criterion does not end the outer loop. Any other value is used as a fixed factor: 1 "
            "replaces the exchange (no mixing), values below 1 damp the outer loop (e.g. 0.5 for spin-polarized "
            "systems with states at the Fermi level whose outer loop cycles), values above 1 over-relax it (try "
            "1.0 or 1.1 if the default makes the outer loop oscillate). ",
            "exx_vexx_mixing must lie in the range (0,2.0). Resetting to the default of 0. ", XC_OPTIONS);

    If.RegisterInputKey("vexx_fft_threshold", &lc.vexx_fft_threshold, 1.0e-14, 1.0e-1, 1.0e-14,
            CHECK_AND_FIX, OPTIONAL,
            "Exact exchange FFTs use single precision while |exx_delta| is above this value and double "
            "precision below it. The default (1e-14) keeps single precision until vexx_fft_precision_switch "
            "moves the outer loop to double precision; that switch is the usual control. Single precision "
            "biases the total energy at the 1e-5 Ha level (see vexx_fft_precision_switch). ",
            "vexx_fft_threshold must lie in the range (1.0e-14,1.0e-1). Resetting to default value of 1.0e-14. ", XC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("vexx_fft_precision_switch", &lc.vexx_fft_precision_switch, 0.0, 1.0e4, 10.0,
            CHECK_AND_FIX, OPTIONAL,
            "Adaptive precision of the exact exchange FFTs. Vexx uses single precision FFTs (unless "
            "vexx_fft_threshold says otherwise) until vexx_rms falls below this factor times "
            "exx_convergence_criterion, or until the outer loop would stop, and double precision for the rest of "
            "the outer loop. Single precision biases the total energy (NiO64 HSE: 1.3e-5 Ha, NiO512: 2.8e-5 Ha) "
            "but is much cheaper on hardware with weak double precision; the switch keeps that speed for most of "
            "the run and removes the bias from the final energy. After the switch the stop tests only compare "
            "quantities computed in double precision, which costs one or two extra outer steps. 0 turns the switch "
            "off (single precision throughout, the previous behavior). ",
            "vexx_fft_precision_switch must lie in the range (0, 1.0e4). Resetting to the default value of 10. ",
            XC_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("preconditioner_threshold", &lc.preconditioner_thr, 1.0e-14, 1.0e-1, 1.0e-10,
            CHECK_AND_FIX, OPTIONAL,
            "Threshold for switching the multigrid solver and preconditioner from single to double precision: "
            "the switch happens when the RMS change of the total potential (RMS[dV]) or the estimated SCF "
            "accuracy (including its magnetization part) falls below it. The GPU density accumulation and the "
            "subspace reduction follow the same switch, so a step never mixes precisions. Within an SCF loop the "
            "switch is one-way; every new SCF loop (each EXX inner loop, each ionic or MD step) starts again in "
            "single precision. Larger values switch earlier (more double precision work, more robust near "
            "convergence); very small values keep the whole run in single precision. Noncollinear and spin-orbit "
            "runs raise values below 1.0e-7 to 1.0e-7, and ultrasoft pseudopotentials with RMM-DIIS set it to 1.0e-1. "
            "Because the estimated SCF accuracy is energy-like, the switch usually comes well before RMS[dV] "
            "reaches the threshold.",
            "preconditioner_threshold must lie in the range (1.0e-14,1.0e-1). Resetting to default value of 1.0e-10. ", PERF_OPTIONS|EXPERT_OPTION);

    If.RegisterInputKey("gw_residual_convergence_criterion", &lc.gw_threshold, 1.0e-14, 4.0e-4, 1.0e-6,
            CHECK_AND_FIX, OPTIONAL,
            "The max value of the residual for unoccupied orbitals when performing a GW calculation. ",
            "gw_residual_convergence_criterion must lie in the range (1.0e-14,4.0e-4). Resetting to default value of 1.0e-6. ", MISC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("gw_residual_fraction", &lc.gw_residual_fraction, 0.0, 1.0, 0.90,
            CHECK_AND_FIX, OPTIONAL,
            "Not used in this version. ",
            "gw_residual_fraction must lie in the range (0.0,1.0). Resetting to default value of 0.90. ", MISC_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("hartree_rms_ratio", &lc.hartree_rms_ratio, 1000.0, DBL_MAX, 100000.0,
            CHECK_AND_FIX, OPTIONAL,
            "Ratio between target RMS for get_vh and RMS total potential. ",
            "hartree_rms_ratio must be in the range (1000.0, 1000000.0). Resetting to default value of 100000.0. ", POISSON_OPTIONS);

    Ri::ReadVector<double> def_tddft_qpos({{0.0,0.0,0.0}});
    Ri::ReadVector<double> tddft_qpos;
    If.RegisterInputKey("tddft_qpos", &tddft_qpos, &def_tddft_qpos, 3, OPTIONAL,
            "Cartesian coordinates of the point charge for tddft_mode point charge. ",
            "You must specify a triplet of (X,Y,Z) dimensions. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);
    Ri::ReadVector<int> def_tddft_ehpair({{0,0,0,1}});
    Ri::ReadVector<int> tddft_ehpair;
    If.RegisterInputKey("tddft_ehpair", &tddft_ehpair, &def_tddft_ehpair, 4, OPTIONAL,
            "Electron-hole pair excited for tddft_mode EH pair: the k-point, the state counted down from the "
            "valence band maximum and the state counted up from the conduction band minimum. 0 0 0 excites "
            "from the valence band maximum to the conduction band minimum at the first k-point. ",
            "tddft_ehpair needs the k-point and the valence and conduction band offsets. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("tddft_qgau", &lc.tddft_qgau, 0.0, DBL_MAX, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Width parameter of the Gaussian charge that replaces the point charge of tddft_mode point charge. ",
            "", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("BerryPhase", &lc.BerryPhase, false, 
            "Turn on the Berry phase calculation. ", CONTROL_OPTIONS);
    If.RegisterInputKey("BerryPhaseCycle", &lc.BerryPhaseCycle, 1, 10, 1,
            CHECK_AND_FIX, OPTIONAL,
            "Berry Phase loop without updating rho and potentials", 
            "", CONTROL_OPTIONS);
    If.RegisterInputKey("BerryPhaseDirection", &lc.BerryPhase_dir, 0, 2, 2,
            CHECK_AND_FIX, OPTIONAL,
            "Berry phase direction (reciprocal lattice vector 0, 1 or 2). With a non-zero electric_field the field "
            "direction is used instead. ",
            "BerryPhaseDirection must be 0, 1 or 2. Resetting to 2. ", CONTROL_OPTIONS);
    Ri::ReadVector<double> def_electric_field({{0.0,0.0,0.0}});
    Ri::ReadVector<double> electric_field;
    If.RegisterInputKey("electric_field", &electric_field, &def_electric_field, 3, OPTIONAL,
            "Components of the electric field in reciprocal lattice direction and unit of Ha/bohr. ",
            "You must specify a triplet of (X,Y,Z) dimensions for the electric field vector. only one can be non-zero ");

    Ri::ReadVector<double> electric_field_tddft;
    If.RegisterInputKey("electric_field_tddft", &electric_field_tddft, &def_electric_field, 3, OPTIONAL,
            "Electric field for TDDFT along the reciprocal lattice directions in Ha/bohr. Only one component can be non-zero. ",
            "You must specify a triplet of (X,Y,Z) dimensions for the electric field vector. Only one can be non-zero. ", TDDFT_OPTIONS|EXPERIMENTAL_OPTION);

    If.RegisterInputKey("Emin", &lc.Emin, -100.0, 100.0, -6.0,
            CHECK_AND_TERMINATE, OPTIONAL,
            "Lower end (eV, relative to the Fermi level) of the energy window for the projected density of states "
            "and the LDOS and STS output. E_POINTS sets the number of points. ",
            "Emin must lie in the range (-100,100). Terminating. ");

    If.RegisterInputKey("Emax", &lc.Emax, -100.0, 100.0, 0.0,
            CHECK_AND_TERMINATE, OPTIONAL,
            "Upper end (eV, relative to the Fermi level) of the energy window for the projected density of states "
            "and the LDOS and STS output (see Emin). ",
            "Emax must lie in the range (-100,100). Terminating. ");

    If.RegisterInputKey("lambda_multiplier", &lc.lambda_mul, 1.0, 2.0, 1.25,
            CHECK_AND_TERMINATE, OPTIONAL,
            "Chebyshev smoothing multiplier. Don't change unless you know what you're doing.",
            "", EXPERT_OPTION);

    If.RegisterInputKey("energy_cutoff_parameter", &lc.cparm, 0.6, 1.0, 0.8,
            CHECK_AND_FIX, OPTIONAL,
            "Not used in this version. ",
            "energy_cutoff_parameter must be in the range (0.6,1.0). Resetting to default value of 0.8. ", PSEUDO_OPTIONS|EXPERT_OPTION);

    std::string Occup, Occdown;
    std::string Occ;

    If.RegisterInputKey("states_count_and_occupation_spin_up", &Occup, "",
            CHECK_AND_FIX, OPTIONAL,
            "Occupation string for spin up states. Format is the same as for states_count_and_occupation. Total number of states must match spin down occupation string.",
            "", OCCUPATION_OPTIONS);

    If.RegisterInputKey("states_count_and_occupation_spin_down", &Occdown, "",
            CHECK_AND_FIX, OPTIONAL,
            "Occupation string for spin down states. Format is the same as for states_count_and_occupation. Total number of states must match spin up occupation string.",
            "", OCCUPATION_OPTIONS);


    If.RegisterInputKey("states_count_and_occupation", &Occ, "",
            CHECK_AND_FIX, OPTIONAL,
            "Occupation string for states. Format for a system with 240 electrons and 20 unoccupied states would be. \"120 2.0 20 0.0\" ",
            "", OCCUPATION_OPTIONS);

    If.RegisterInputKey("kpoint_distribution", &pelc.pe_kpoint, -INT_MAX, INT_MAX, -1,
            CHECK_AND_FIX, OPTIONAL,
            "This option affects kpoint parallelization. If there are M MPI procs then N = M/kpoint_distribution procs "
            " are assigned to each kpoint. M must be evenly divisible by kpoint_distribution.", 
            "", CELL_OPTIONS);

    If.RegisterInputKey("time_reversal", &lc.time_reversal, true,
            "if false, no k -> -k symmetry", CONTROL_OPTIONS);
    If.RegisterInputKey("wannier90", &lc.wannier90, false,
            "set up informations for wannier90 interface", CONTROL_OPTIONS);
    If.RegisterInputKey("LOPTICS", &lc.LOPTICS, false,
            "calculate epsilon_2 in DFT level without local field correction", CONTROL_OPTIONS);
    If.RegisterInputKey("num_wanniers", &lc.num_wanniers, 0, INT_MAX, 0, 
            CHECK_AND_FIX, OPTIONAL, 
            "Number of Wannier functions for the wannier90 interface. ",
            "num_wanniers must be 0 or larger. ");

    If.RegisterInputKey("wannier90_scdm_mu", &lc.wannier90_scdm_mu, -DBL_MAX, DBL_MAX, 0.0,
            CHECK_AND_FIX, OPTIONAL,
            "Center of the SCDM energy window for the wannier90 interface, usually near the Fermi energy. ",
            "", CONTROL_OPTIONS);
    If.RegisterInputKey("wannier90_scdm_sigma", &lc.wannier90_scdm_sigma, 0.0, DBL_MAX, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Width of the SCDM energy window (Gaussian or erfc filter of the bands) for the wannier90 interface. ",
            "");
    If.RegisterInputKey("wannier90_scdm", &lc.wannier90_scdm, -INT_MAX, 2, 0,
            CHECK_AND_FIX, OPTIONAL,
            "SCDM method for the trial Wannier functions: 0 isolated, 1 Gaussian, 2 erfc. ",
            "wannier90_scdm must be 0, 1 or 2. ");

    If.RegisterInputKey("tetra_method", NULL, &lc.tetra_method, "Bloechl",
            CHECK_AND_TERMINATE, OPTIONAL, tetra_method,
            "Tetrahedron method for occupations_type Tetrahedron and dos_method tetrahedra. ",
            "tetra_method must be one of  \"Bloechl\", \"Linear\", or \"Optimized\". Terminating. ",
            OCCUPATION_OPTIONS);

    // Command line help request?
    bool cmdline = (std::find(ct.argv.begin(), ct.argv.end(), std::string("--help")) != ct.argv.end());
    bool markdown = (std::find(ct.argv.begin(), ct.argv.end(), std::string("--markdown")) != ct.argv.end());
    if(cmdline || markdown)
    {

        // These keys are parsed in another file but we want to register them here just so they show up in the
        // documentation. If you change the documentation in the other location make sure to change it here as well.
        std::string KpointArray;
        If.RegisterInputKey("kpoints", &KpointArray, "",
                CHECK_AND_FIX, REQUIRED,
                "Normally kpoints are specified using the kpoint_mesh and kpoint_is_shift options but one can also enter a list of kpoints and their weights with this option. If kpoint_mesh is not specified or this is a bandstructure calculation this is required otherwise it is optional. \n", "");

        If.RegisterInputKey("kpoints_bandstructure", &KpointArray, "",
                CHECK_AND_FIX, OPTIONAL,
                "List of kpoints to use in a bandstructure calculation. For more detailed information look at the github wiki page on kpoint calculations.\n", "");

        if(pct.imgpe == 0 && cmdline) WriteInputOptions(InputMap, std::string("cmdline"));
        if(pct.imgpe == 0 && markdown) WriteInputOptions(InputMap, std::string("markdown"));
        MPI_Barrier(MPI_COMM_WORLD);
        exit(0);
    }

    If.LoadInputKeys();

    // With the davidson solver the EXX inner loops need the ACE operator: with slot vectors Scf falls back to
    // the multigrid solver for every step with exact exchange active, so a hybrid run asked for davidson ran
    // mostly with multigrid. Unless the input sets exx_ace, use ACE with davidson (exx_ace="false" keeps the
    // old behavior). It only matters for hybrid functionals.
    lc.exx_ace_auto = false;
    if(lc.kohn_sham_solver == DAVIDSON_SOLVER && !If.IsSet("exx_ace"))
    {
        lc.exx_ace = true;
        lc.exx_ace_auto = true;
    }

    // Check items that require custom handling
    // Some hacks here to deal with code branches that are still in C
    if(!Description.length()) Description = "RMG electronic structure calculation.";
    lc.description = Description;

    if(!Infile.length()) Infile = "Waves/wave.out";
    std::strncpy(lc.infile, Infile.c_str(), sizeof(lc.infile)-1);
    MakeFullPath(lc.infile, pelc);

    if(!Outfile.length()) Outfile = "Waves/wave.out";
    std::strncpy(lc.outfile, Outfile.c_str(), sizeof(lc.outfile)-1);
    MakeFullPath(lc.outfile, pelc);

    lc.exx_int_file = ExxIntfile;
    MakeFullPath(lc.exx_int_file, pelc);

    lc.vdW_kernel_file = VdwKernelfile;
    MakeFullPath(lc.vdW_kernel_file, pelc);

    if(!Infile_tddft.length()) Infile = "Waves/wave_tddft.out";
    std::strncpy(lc.infile_tddft, Infile_tddft.c_str(), sizeof(lc.infile_tddft)-1);
    MakeFullPath(lc.infile_tddft, pelc);

    if(!Outfile_tddft.length()) Outfile = "Waves/wave_tddft.out";
    std::strncpy(lc.outfile_tddft, Outfile_tddft.c_str(), sizeof(lc.outfile_tddft)-1);
    MakeFullPath(lc.outfile_tddft, pelc);


    lc.pseudo_dir = PseudoPath;
    if(lc.pseudo_dir.length()) lc.pseudo_dir.append("/");

    if((Occup.length() != 0) && (Occdown.length() != 0) && (Occ.length() == 0)) lc.spin_flag = 1;

    if((Occup.length() != 0) && (Occdown.length() != 0) && (Occ.length() != 0))
    {
        rmg::error("You have specified occupations for spin-up spin-down and non-spin cases which is ambiguous. Terminating.");
    }

    if(lc.spinorbit) ct.noncoll = true;
    // A noncollinear (or spin-orbit) run carries its spin in the spinors and the four component
    // density, so it cannot also be a collinear spin polarized run. With both set, nspin ended up 2
    // while noncoll_factor was 2, and the four component grid objects had no magnetization parts.
    if(lc.noncoll && lc.spin_flag)
        rmg::error("noncollinear (or spinorbit) and spin_polarization cannot both be true. Remove "
                   "spin_polarization from a noncollinear input: the magnetization is set with the atomic "
                   "spin inputs and noncollinear_magnetization. Terminating.\n");
    lc.nspin = 1;
    lc.noncoll_factor = 1;
    if(lc.noncoll) 
    {
        lc.nspin = 4;
        lc.noncoll_factor = 2;
    }
    if(lc.spin_flag) {

        lc.nspin = 2;
        std::strncpy(lc.occupation_str_spin_up, Occup.c_str(), sizeof(lc.occupation_str_spin_up)-1);
        std::strncpy(lc.occupation_str_spin_down, Occdown.c_str(), sizeof(lc.occupation_str_spin_down)-1);

    }
    else {

        std::strncpy(lc.occupation_str, Occ.c_str(), sizeof(lc.occupation_str)-1);

    }


    try {
        for(int ix = 0;ix < 3;ix++) {
            lc.kpoint_mesh[ix] = kpoint_mesh.vals.at(ix);
            lc.kpoint_is_shift[ix] = kpoint_is_shift.vals.at(ix);
            lc.qpoint_mesh[ix] = exx_qpoint_mesh.vals.at(ix);
            lc.ldos_start_grid[ix] = ldos_start_grid.vals.at(ix);
            lc.ldos_end_grid[ix] = ldos_end_grid.vals.at(ix);
            lc.sts_start_grid[ix] = sts_start_grid.vals.at(ix);
            lc.sts_end_grid[ix] = sts_end_grid.vals.at(ix);
        }
    }
    catch (const std::out_of_range& oor) {
        throw RmgFatalException() << "You must specify a triplet of (X,Y,Z) dimensions for kpoint_mesh and kpoint_is_shift.\n";
    }


    // This is an ugly hack but it's necessary for now since we want to print the
    // original options back out for reuse and the code modifies these
    static double orig_celldm[3];
    orig_celldm[0] = celldm[0];
    orig_celldm[1] = celldm[1];
    orig_celldm[2] = celldm[2];
    InputKey *ik = InputMap["a_length"];
    ik->Readdoubleval = &orig_celldm[0];
    ik = InputMap["b_length"];
    ik->Readdoubleval = &orig_celldm[1];
    ik = InputMap["c_length"];
    ik->Readdoubleval = &orig_celldm[2];

    if (Verify ("lattice_units", "Angstrom", InputMap) && Verify ("crds_units", "Bohr", InputMap))
    {
        std::cout <<"WARNING:: lattice_unit Angstrom and  crds_unit Bohr"<<std::endl; 
    }
    if (Verify ("lattice_units", "Bohr", InputMap) && Verify ("crds_units", "Angstrom", InputMap))
    {
        std::cout <<"WARNING:: lattice_unit Bohr and  crds_unit Angstrom"<<std::endl; 
    }

    // Check if a lattice vector was specified and if not 
    if(lattice_vector.vals == def_lattice_vector.vals && ibrav == No_Lattice)
        rmg::error("\nNeither a lattice_vector or a lattice type was specified. Terminating.\n");

    // If ibrav is none then the user entered in a set of lattice vectors rather than a
    // lattice type with parameters so the next code block is used to set those up.
    if(ibrav == No_Lattice)
    {
        double Lunit = 1.0;
        if (Verify ("lattice_units", "Angstrom", InputMap))
            Lunit = A_a0;
        if (Verify ("lattice_units", "Alat", InputMap))
            Lunit = celldm[0];

        if(Lunit < 1.0e-10)    
            throw RmgFatalException() << "lattice units = Alat, but Alat(a_length) = 0.0" << "\n";

        for (int i = 0; i < 3; i++)
        {
            a0[i] = Lunit * lattice_vector.vals.at(i);
            a1[i] = Lunit * lattice_vector.vals.at(i+3);
            a2[i] = Lunit * lattice_vector.vals.at(i+6);
        }
        // Save copy of scaled input vectors
        Rmg_L.save_vectors(a0, a1, a2);

        // Next detect ibrav and also generate a,b,c,cosab,cosac,cosbc
        ibrav = Rmg_L.lat2ibrav (a0, a1, a2);
        Rmg_L.set_ibrav_type(ibrav);
        if(pct.imgpe==0) printf("Detected ibrav %d from lattice vectors.\n",ibrav);

        // Next generate the celldm using alat=1.0
        Rmg_L.lat2celldm(ibrav, 1.0, a0, a1, a2);

        // Take care of rotations
        Rmg_L.rotate_vectors(a0, a1, a2);

        // Get celldm and set it up for later call to latgen
        for(int i=0;i < 6;i++) celldm[i] = Rmg_L.get_celldm(i);
        // Set up the lattice vectors
        Rmg_L.latgen(celldm, &omega, a0, a1, a2, true);
        Rmg_L.save_vectors(Rmg_L.a0, Rmg_L.a1, Rmg_L.a2);
        if(ct.verbose && pct.gridpe==0) printf("CELLDM0 = %f  %f  %f  %f  %f  %f\n",celldm[0],celldm[1],celldm[2],celldm[3],celldm[4],celldm[5]);
    }
    else
    {
        // Transform to atomic units, which are used internally if input is in angstrom 
        if (Verify ("lattice_units", "Angstrom", InputMap))
        {
            celldm[0] *= A_a0;
            celldm[1] *= A_a0;
            celldm[2] *= A_a0;
        }
        celldm[1] /= celldm[0];
        celldm[2] /= celldm[0];
        // Set up the lattice vectors
        Rmg_L.set_ibrav_type(ibrav);
        Rmg_L.latgen(celldm, &omega, a0, a1, a2, false);
        Rmg_L.save_vectors(Rmg_L.a0, Rmg_L.a1, Rmg_L.a2);
    }

    if (Verify ("bravais_lattice_type", "Cubic Primitive", InputMap) )
    {
        if( std::abs(celldm[1] - 1.0 ) > 1.0e-5 || std::abs(celldm[2] - 1.0) > 1.0e-5)
            throw RmgFatalException() << "a, b, c is not consistent with Cubic Primitive\n";
    }

#if 0
    // Lattice vectors are orthogonal except for Hex which is setup inside latgen
    // no longer true but need to verify for all types
    celldm[3] = 0.0;
    celldm[4] = 0.0;
    celldm[5] = 0.0;
#endif


    //printf("CELLDM1 = %f  %f  %f  %f  %f  %f\n",celldm[0],celldm[1],celldm[2],celldm[3],celldm[4],celldm[5]);

    int NX_GRID = WavefunctionGrid.vals.at(0);
    int NY_GRID = WavefunctionGrid.vals.at(1);
    int NZ_GRID = WavefunctionGrid.vals.at(2);

    lc.dipole_corr[0] = DipoleCorrection.vals.at(0);
    lc.dipole_corr[1] = DipoleCorrection.vals.at(1);
    lc.dipole_corr[2] = DipoleCorrection.vals.at(2);

    for(int i = 0; i < 9; i++) lc.cell_movable[i] = Cell_movable.vals.at(i);

    CheckAndTerminate(NX_GRID, 1, INT_MAX, "The value given for the global wavefunction grid X dimension is " + boost::lexical_cast<std::string>(NX_GRID) + " and only postive values are allowed.");
    CheckAndTerminate(NY_GRID, 1, INT_MAX, "The value given for the global wavefunction grid Y dimension is " + boost::lexical_cast<std::string>(NY_GRID) + " and only postive values are allowed.");
    CheckAndTerminate(NZ_GRID, 1, INT_MAX, "The value given for the global wavefunction grid Z dimension is " + boost::lexical_cast<std::string>(NZ_GRID) + " and only postive values are allowed.");

    pelc.pe_x = ProcessorGrid.vals.at(0);
    pelc.pe_y = ProcessorGrid.vals.at(1);
    pelc.pe_z = ProcessorGrid.vals.at(2);

    CheckAndTerminate(pelc.pe_x, 1, INT_MAX, "The value given for the global processor grid X dimension is " + boost::lexical_cast<std::string>(NX_GRID) + " and only postive values are allowed.");
    CheckAndTerminate(pelc.pe_y, 1, INT_MAX, "The value given for the global processor grid Y dimension is " + boost::lexical_cast<std::string>(NY_GRID) + " and only postive values are allowed.");
    CheckAndTerminate(pelc.pe_z, 1, INT_MAX, "The value given for the global processor grid Z dimension is " + boost::lexical_cast<std::string>(NZ_GRID) + " and only postive values are allowed.");

    ct.tddft_qpos[0] = tddft_qpos.vals.at(0);
    ct.tddft_qpos[1] = tddft_qpos.vals.at(1);
    ct.tddft_qpos[2] = tddft_qpos.vals.at(2);
    ct.tddft_ehpair[0] = tddft_ehpair.vals.at(0);
    ct.tddft_ehpair[1] = tddft_ehpair.vals.at(1);
    ct.tddft_ehpair[2] = tddft_ehpair.vals.at(2);
    ct.tddft_ehpair[3] = tddft_ehpair.vals.at(3);
    /* read the electric field vector */
    try {
        ct.efield_xtal[0] = electric_field.vals.at(0);
        ct.efield_xtal[1] = electric_field.vals.at(1);
        ct.efield_xtal[2] = electric_field.vals.at(2);

        if(ct.BerryPhase)
        {
            if(std::abs(ct.efield_xtal[0] * ct.efield_xtal[1]) > 1.e-10 ||
                    std::abs(ct.efield_xtal[0] * ct.efield_xtal[2]) > 1.e-10 ||
                    std::abs(ct.efield_xtal[1] * ct.efield_xtal[2]) > 1.e-10 )
            {
                throw RmgFatalException() << "electric field vector must be along one of the reciprocal lattice vectors.\n";
            }
        }

    }
    catch (const std::out_of_range& oor) {
        throw RmgFatalException() << "You must specify a triplet of (X,Y,Z) values for the electric field vector.\n";
    }

    try {
        ct.efield_tddft_xtal[0] = electric_field_tddft.vals.at(0);
        ct.efield_tddft_xtal[1] = electric_field_tddft.vals.at(1);
        ct.efield_tddft_xtal[2] = electric_field_tddft.vals.at(2);
        if(ct.BerryPhase)
        {
            if(std::abs(ct.efield_tddft_xtal[0] * ct.efield_tddft_xtal[1]) > 1.e-10 ||
                    std::abs(ct.efield_tddft_xtal[0] * ct.efield_tddft_xtal[2]) > 1.e-10 ||
                    std::abs(ct.efield_tddft_xtal[1] * ct.efield_tddft_xtal[2]) > 1.e-10 )
            {
                throw RmgFatalException() << "TDDFT electric field vector must be along one of the reciprocal lattice vectors.\n";
            }
        }
    }
    catch (const std::out_of_range& oor) {
        throw RmgFatalException() << "You must specify a triplet of (X,Y,Z) values for the TDDFT electric field vector.\n";
    }

    ct.efield_crds[0]  = ct.efield_xtal[0];
    ct.efield_crds[1]  = ct.efield_xtal[1];
    ct.efield_crds[2]  = ct.efield_xtal[2];
    ct.efield_tddft_crds[0]  = ct.efield_tddft_xtal[0];
    ct.efield_tddft_crds[1]  = ct.efield_tddft_xtal[1];
    ct.efield_tddft_crds[2]  = ct.efield_tddft_xtal[2];
    if(ct.BerryPhase)
    {
        for(int i = 0; i < 3; i++)
        {
            double b0_length(0.0), b1_length(0.0), b2_length(0.0);
            for(int j = 0; j <3; j++)
            {
                b0_length += Rmg_L.b0[j] * Rmg_L.b0[j]; 
                b1_length += Rmg_L.b1[j] * Rmg_L.b1[j]; 
                b2_length += Rmg_L.b2[j] * Rmg_L.b2[j]; 
            }
            b0_length = sqrt(b0_length);
            b1_length = sqrt(b1_length);
            b2_length = sqrt(b2_length);

            if(ct.forceflag== TDDFT)
            {
                if(std::abs(ct.efield_tddft_xtal[0]) > 1.0e-10) ct.BerryPhase_dir = 0;
                if(std::abs(ct.efield_tddft_xtal[1]) > 1.0e-10) ct.BerryPhase_dir = 1;
                if(std::abs(ct.efield_tddft_xtal[2]) > 1.0e-10) ct.BerryPhase_dir = 2;
            }
            else
            {
                if(std::abs(ct.efield_xtal[0]) > 1.0e-10) ct.BerryPhase_dir = 0;
                if(std::abs(ct.efield_xtal[1]) > 1.0e-10) ct.BerryPhase_dir = 1;
                if(std::abs(ct.efield_xtal[2]) > 1.0e-10) ct.BerryPhase_dir = 2;
            }

            ct.efield_crds[i]  = ct.efield_xtal[0] * Rmg_L.b0[i]/b0_length;
            ct.efield_crds[i] += ct.efield_xtal[1] * Rmg_L.b1[i]/b1_length;
            ct.efield_crds[i] += ct.efield_xtal[2] * Rmg_L.b2[i]/b2_length;
            ct.efield_tddft_crds[i]  = ct.efield_tddft_xtal[0] * Rmg_L.b0[i]/b0_length;
            ct.efield_tddft_crds[i] += ct.efield_tddft_xtal[1] * Rmg_L.b1[i]/b1_length;
            ct.efield_tddft_crds[i] += ct.efield_tddft_xtal[2] * Rmg_L.b2[i]/b2_length;
        }
    }

    ct.tddft_laser_pulse_para[0] = laser_pulse.vals.at(0)/Ha_eV;
    ct.tddft_laser_pulse_para[1] = laser_pulse.vals.at(1);
    ct.tddft_laser_pulse_para[2] = laser_pulse.vals.at(2);

    if (lc.iondt_max < lc.iondt)
        throw RmgFatalException() << "max_ionic_time_step " << lc.iondt_max << " has to be >= than ionic_time_step " << ct.iondt << "\n";

    // Constraints for Neb relax. What does this magic number mean? (set constraint type for switch in Common/constrain.c)
    if(Verify("calculation_mode", "NEB Relax", InputMap)) lc.constrainforces = 5;

    // Background charge is defined to be the opposite of system charge
    lc.background_charge = -lc.system_charge;

    lc.occ_width *= eV_Ha;

    // Potential acceleration is deprecated and always off. It was only applied by the CPU multigrid
    // solver, while the total energy (GetTe) added its correction term whenever the step was nonzero,
    // including in GPU runs where nothing had filled the accelerated potentials, and with the blocked
    // multigrid sweep (more than one block of non_local_block_size states) it deadlocked. Its default
    // of 1.0 was kept whenever charge_mixing_type was set to Linear.
    if(lc.potential_acceleration_constant_step > 0.0 && pct.worldrank == 0)
        std::cout << "potential_acceleration_constant_step is deprecated and ignored: potential acceleration is off." << std::endl;
    lc.potential_acceleration_constant_step = 0.0;

    if(Verify ("ldaU_mode", "Simple", InputMap) ) {
        lc.charge_broyden_order = 5;
        if(pct.worldrank == 0)
            std::cout << "Broyden history automatically set to 5 when ldaU is enabled." << std::endl;
    }


    // Debug code
    //for(auto it = InputMap.begin();it != InputMap.end(); ++it) {
    //    std::pair<std::string, InputKey*> Check = *it;
    //    InputKey *CheckKey = it->second;
    //std::cout << Check.first << " = " << CheckKey->Print() << std::endl;
    //}

    // Set up energy output units
    lc.energy_output_conversion[0] = 1.0;
    lc.energy_output_conversion[1] = 2.0;
    lc.energy_output_string[0] = "Ha";
    lc.energy_output_string[1] = "Ry";

    ct.use_vdwdf_finegrid = Verify ("vdwdf_grid_type", "Fine", InputMap);

    if(states_list.length() != 0 )
    {
        size_t pos = 0;
        while (states_list.size() > 0)
        {
            pos = states_list.find(",");
            pos = std::min(pos, states_list.size());
            std::string stcount = states_list.substr(0, pos);
            states_list.erase(0, pos + 1);

            pos = stcount.find("-");
            if(pos > stcount.length() )
            {

                ct.cube_states_list.push_back(std::stoi(stcount));
            }
            else
            {
                int st_start = std::stoi(stcount.substr(0,pos));
                int st_end = std::stoi(stcount.substr(pos+1));

                for(int st = st_start; st <= st_end; st++)
                    ct.cube_states_list.push_back(st);
            }
        }
    }

    {
        const char *buf = stm_bias_str.c_str();
        char *end;
        for (double bias = strtod(buf, &end); buf != end; bias = strtod(buf, &end) )
        {
            buf = end;
            ct.stm_bias_list.push_back(bias);
        }
    }
    {
        const char *buf = stm_height_str.c_str();
        char *end;
        for (double height = strtod(buf, &end); buf != end; height = strtod(buf, &end) )
        {
            buf = end;
            ct.stm_height_list.push_back(height);
        }
    }
    if(ct.verbose && pct.imgpe == 0)
    {
        for(size_t st = 0; st < ct.cube_states_list.size(); st++)
            printf("\n state list %d", ct.cube_states_list[st]);
    }


    if((ct.kohn_sham_solver == DAVIDSON_SOLVER) && Verify("charge_mixing_type","Linear", InputMap))
    {
        //        rmg::error("\nError. You have selected Linear Mixing with the Davidson kohn-sham solver\nwhich is not valid. Please change to Broyden or Pulay mixing. Terminating.\n\n");
    }

    if((ct.kohn_sham_solver == MULTIGRID_SOLVER) && Verify("charge_mixing_type","Auto", InputMap))
    {
        auto K1 = InputMap["charge_mixing_type"];
        K1->Readstr = "Broyden";
        ct.charge_mixing_type = 2;
        lc.potential_acceleration_constant_step = 0.0;
    }
    else if((ct.kohn_sham_solver == DAVIDSON_SOLVER) && Verify("charge_mixing_type","Auto", InputMap))
    {
        auto K1 = InputMap["charge_mixing_type"];
        K1->Readstr = "Broyden";
        ct.charge_mixing_type = 2;
        lc.potential_acceleration_constant_step = 0.0;
    }

    // Force grad order must match kohn_sham_fd_order unless fft is chose
    if(lc.force_grad_order != lc.kohn_sham_fd_order) lc.force_grad_order = 0;

    ct.mix = lc.init_mix;
}
