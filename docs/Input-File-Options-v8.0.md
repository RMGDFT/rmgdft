[\[Introduction \] ](#introduction)
[\[Control options\] ](#control-options)
[\[Cell parameter options\] ](#cell-parameter-options)
[\[Pseudopotential related options\] ](#pseudopotential-related-options)
[\[Kohn Sham solver options\] ](#kohn-sham-solver-options)
[\[Exchange correlation options\] ](#exchange-correlation-options)
[\[Orbital occupation options\] ](#orbital-occupation-options)
[\[Charge density mixing options\] ](#charge-density-mixing-options)
[\[Relaxation and Molecular dynamics options\] ](#relaxation-and-molecular-dynamics-options)
[\[Diagonalization options\] ](#diagonalization-options)
[\[Performance related options\] ](#performance-related-options)
[\[LDAU options\] ](#ldau-options)
[\[TDDFT related options\] ](#tddft-related-options)
[\[Poisson solver options\] ](#poisson-solver-options)
[\[Output options\] ](#output-options)
[\[Testing options\] ](#testing-options)
[\[Miscellaneous options\] ](#miscellaneous-options)


## Introduction

    The RMG input file consists of a set of key-value pairs of the form.
    
        name = "scalar"

    
    where scalar can be an integer, double or boolean value.

        period_of_diagonalization = "1"
        charge_density_mixing = "0.5"
        initial_diagonalization = "true"
    
    There are also strings and arrays which are delineated by double quotes so an
    integer array with three elements would be.
    
        processor_grid = "2 2 2"
    
    while a string example would be
    
        description = "64 atom diamond cell test run at the gamma point"
    
    strings can span multiple lines so the following would be valid as well.
    
        description = "64 atom diamond cell test run at gamma point
        using a Vanderbilt ultrasoft pseudopotential"
    
    string vectors span multiple lines and are used to enter items like a kpoint list one item per line.
    
        kpoints = "0.00  0.00  0.00   0.50
                   0.25  0.25  0.50   0.25
                   0.50  0.50  0.50   0.25"


## Control options

<pre>
    <b>Key name:</b>     AFM
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If true, antiferromagnetic order will be forced by symmetry 
                  operation if possible. 

    <b>Key name:</b>     BerryPhase
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Turn on the Berry phase calculation. 

    <b>Key name:</b>     BerryPhaseCycle
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    10
    <b>Default:</b>      1
    <b>Description:</b>  Berry Phase loop without updating rho and potentials 

    <b>Key name:</b>     BerryPhaseDirection
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2
    <b>Default:</b>      2
    <b>Description:</b>  Berry phase direction (reciprocal lattice vector 0, 1 or 2). With 
                  a non-zero electric_field the field direction is used instead. 

    <b>Key name:</b>     LOPTICS
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  calculate epsilon_2 in DFT level without local field correction 

    <b>Key name:</b>     STM_bias
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "-1.0 1.0"
    <b>Allowed:</b>      
    <b>Description:</b>  Bias values (V) for the STM calculation; the density is integrated 
                  over the energy window EF to EF+bias. 

    <b>Key name:</b>     STM_height
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "2.0 4.0"
    <b>Allowed:</b>      
    <b>Description:</b>  Height range for the STM calculation, measured above the largest z 
                  coordinate of the atoms. The vacuum must be along z. 

    <b>Key name:</b>     a_length
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  First lattice constant, used with bravais_lattice_type (see 
                  lattice_units for the units). 

    <b>Key name:</b>     adaptive_cmix
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    10.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Manual setting for the adaptive interpolation parameter. 

    <b>Key name:</b>     afd_cfac
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    10.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Manual setting for the adaptive finite differencing parameter. 

    <b>Key name:</b>     b_length
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Second lattice constant, used with bravais_lattice_type (see 
                  lattice_units for the units). 

    <b>Key name:</b>     c_length
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Third lattice constant, used with bravais_lattice_type (see 
                  lattice_units for the units). 

    <b>Key name:</b>     calculation_mode
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Quench Electrons"
    <b>Allowed:</b>      "NSCF" "STM" "Constant Temperature And Energy" "Constant Volume 
                  And Energy" "Dimer Relax" "TDDFT" "Relax Structure" "Constant 
                  Pressure And Energy" "TDDFT CVE" "Quench Electrons" "Plot" "Psi 
                  Plot" "Band Structure Only" "NEB Relax" "Exx Only" 
    <b>Description:</b>  Type of calculation to perform. 

    <b>Key name:</b>     cell_relax
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  flag to control unit cell relaxation 

    <b>Key name:</b>     coalesce_factor
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    24
    <b>Default:</b>      4
    <b>Description:</b>  Number of MPI ranks whose grids are combined with coalesce_type 
                  partial. 

    <b>Key name:</b>     coalesce_states
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag indicating whether or not to coalesce states. 

    <b>Key name:</b>     coalesce_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "auto"
    <b>Allowed:</b>      "auto" "partial" "full" "none" 
    <b>Description:</b>  Grid coalescence for the multigrid solver. full runs the multigrid 
                  solver on the GPU with all grid points of a state on one GPU 
                  (wavefunctions are transposed with MPI_Alltoallv); it needs a CUDA 
                  or HIP build and norm-conserving pseudopotentials and works best 
                  with GPU aware MPI. partial combines the grids of coalesce_factor 
                  MPI ranks and must be set up manually (see coalesce_factor); it 
                  can be used with or without GPUs. none turns coalescence off. auto 
                  (the default) selects full for CUDA and HIP builds and none 
                  otherwise (CPU and SYCL builds). 

    <b>Key name:</b>     compressed_infile
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag indicating whether or not parallel restart wavefunction file 
                  uses compressed format. 

    <b>Key name:</b>     compressed_outfile
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag indicating whether or not parallel output wavefunction file 
                  uses compressed format. 

    <b>Key name:</b>     davidson_1stage_ortho
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag that improves davidson convergence for hard cases. Defaults 
                  to true but can be disabled for well behaved systems enabling 
                  higher performance. 

    <b>Key name:</b>     davidson_2stage_ortho
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag to further improve davidson convergence for hard cases. 
                  Experimental. 

    <b>Key name:</b>     description
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  Description of the run. 

    <b>Key name:</b>     drho_precond_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Resta"
    <b>Allowed:</b>      "Kerker" "Resta" 
    <b>Description:</b>  Density mixing preconditioner method. Resta or Kerker are 
                  supported. 

    <b>Key name:</b>     energy_convergence_count
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    10
    <b>Default:</b>      2
    <b>Description:</b>  Number of consecutive SCF steps for which the estimated energy 
                  change must stay below energy_convergence_criterion (or the EXX 
                  inner loop threshold) before the SCF is considered converged. The 
                  estimate fluctuates from step to step, so a single small value can 
                  end a run early. 1 gives the old behavior. 

    <b>Key name:</b>     energy_convergence_criterion
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000e-20
    <b>Max value:</b>    1.000000e-07
    <b>Default:</b>      1.000000e-10
    <b>Description:</b>  The RMS value of the estimated change in the total energy per step 
                  where we assume self consistency has been achieved. 

    <b>Key name:</b>     energy_output_units
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Hartrees"
    <b>Allowed:</b>      "Rydbergs" "Hartrees" 
    <b>Description:</b>  Units to be used when writing energy values to the output file. 
                  Hartrees or Rydbergs are available. 

    <b>Key name:</b>     epsg_guard
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000e-05
    <b>Default:</b>      1.000000e-07
    <b>Description:</b>  GGA guard value for low density regions. 

    <b>Key name:</b>     epsg_guard_spin
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000e-05
    <b>Default:</b>      4.000000e-07
    <b>Description:</b>  GGA guard value for low density regions used by the spin-polarized 
                  (and noncollinear) gradient exchange, on the same scale as 
                  epsg_guard. The default keeps strongly polarized systems with 
                  vacuum stable. Set it equal to epsg_guard to bring spin-polarized 
                  and unpolarized results at zero polarization close together; 
                  differences of order 1e-5 Ha for a 64-atom cell remain because the 
                  spin-polarized and unpolarized correlation formulas are evaluated 
                  differently. 

    <b>Key name:</b>     exx_integrals_filepath
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "afqmc_rmg"
    <b>Allowed:</b>      
    <b>Description:</b>  File/path for exact exchange integrals. 

    <b>Key name:</b>     exx_mode
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Local fft"
    <b>Allowed:</b>      "Local fft" "Distributed fft" 
    <b>Description:</b>  FFT mode for exact exchange computations. 

    <b>Key name:</b>     flush_output
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If set to true SCF output is immediately flushed to stdout and the 
                  log file is synced to storage (fsync) after every SCF step, which 
                  can be useful for debugging or for following a run that may crash, 
                  but can degrade performance badly on a busy parallel file system. 
                  Without it the log is still flushed after every SCF step and can 
                  be followed while the run goes on. 

    <b>Key name:</b>     freeze_ldaU_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      500
    <b>Description:</b>  Freeze the DFT+U occupations ns_occ after this SCF step. 

    <b>Key name:</b>     input_tddft_file
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "Waves/wave_tddft.out"
    <b>Allowed:</b>      
    <b>Description:</b>  Input file/path to read TDDFT restart data from (restart_tddft). 

    <b>Key name:</b>     input_wave_function_file
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Waves/wave.out"
    <b>Allowed:</b>      
    <b>Description:</b>  Input file/path to read wavefunctions and other binary data from 
                  on a restart. 

    <b>Key name:</b>     interpolation_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "FFT"
    <b>Allowed:</b>      "FFT" "prolong" 
    <b>Description:</b>  Interpolation method for transferring data between the potential 
                  grid and the wavefunction grid. Mostly for diagnostic purposes. 

    <b>Key name:</b>     lambda_multiplier
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000
    <b>Max value:</b>    2.000000
    <b>Default:</b>      1.250000
    <b>Description:</b>  Chebyshev smoothing multiplier. Don't change unless you know what 
                  you're doing. 

    <b>Key name:</b>     max_exx_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      100
    <b>Description:</b>  Maximum number of exact exchange outer steps (exchange operator 
                  updates) with hybrid functionals. Each outer step runs an inner 
                  SCF loop limited by max_scf_steps. 

    <b>Key name:</b>     max_run_seconds
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Wall time in seconds after which an electronic quench stops at the 
                  end of the current scf step, writes its restart files and exits, 
                  so that it can be continued with start_mode="Restart From File" 
                  (QE max_seconds). 0 means no limit. 

    <b>Key name:</b>     max_scf_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      100
    <b>Description:</b>  Maximum number of self consistent steps to perform. Inner loop for 
                  hybrid functionals. 

    <b>Key name:</b>     nccl_num_nodes
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      1
    <b>Description:</b>  Number of nodes in each NCCL communicator. 1 (the default) uses 
                  NCCL only within a node. 

    <b>Key name:</b>     noncollinear
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If set true, noncollinear calculation. 

    <b>Key name:</b>     noncollinear_magnetization
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Automatic"
    <b>Allowed:</b>      "Collinear" "Zero" "Free" "Automatic" 
    <b>Description:</b>  Treatment of the magnetization density in noncollinear and 
                  spin-orbit calculations. Free lets the magnetization vary. Zero 
                  holds it at zero everywhere so that only the charge density enters 
                  exchange-correlation, which is the correct and much faster 
                  converging choice for nonmagnetic systems (QE domag=.false.). 
                  Collinear keeps the magnetization along the axis of the initial 
                  atomic moments (which must all be parallel or antiparallel), 
                  projecting out any transverse part at every step; without 
                  spin-orbit coupling this is the collinear spin polarized problem 
                  solved with spinors, and it stops the free rotation of the moment. 
                  Automatic selects Zero when every atom has a zero initial spin 
                  polarization and Free otherwise. 

    <b>Key name:</b>     omp_threads_per_node
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    64
    <b>Default:</b>      0
    <b>Description:</b>  Number of Open MP threads each MPI process will use. A value of 0 
                  selects automatic setting. 

    <b>Key name:</b>     output_tddft_file
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "Waves/wave_tddft.out"
    <b>Allowed:</b>      
    <b>Description:</b>  Output file/path for TDDFT restart data. 

    <b>Key name:</b>     output_wave_function_file
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Waves/wave.out"
    <b>Allowed:</b>      
    <b>Description:</b>  Output file/path to store wavefunctions and other binary data. 

    <b>Key name:</b>     pseudo_dir
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "."
    <b>Allowed:</b>      
    <b>Description:</b>  Directory where pseudopotentials are stored. 

    <b>Key name:</b>     qmc_nband
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      0
    <b>Description:</b>  Number of bands written for the QMCPACK interface. 0 (the default) 
                  writes all states. 

    <b>Key name:</b>     qmcpack_restart_parallel
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  If true the QMCPACK restart file is written by all MPI ranks 
                  directly from memory, without serial restart files. Runs with 
                  spinors, AFM, coalescing or several images use the legacy writer. 

    <b>Key name:</b>     qmcpack_restart_states
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      0
    <b>Description:</b>  Number of states per k-point and spin written to the QMCPACK 
                  restart file by the parallel writer. 0 writes all states. 

    <b>Key name:</b>     read_serial_restart
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Directs RMG to read from serial restart files. Normally used when 
                  changing the processor topology used during a restart run 

    <b>Key name:</b>     rms_convergence_criterion
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000e-03
    <b>Default:</b>      1.000000e-07
    <b>Description:</b>  The RMS value of the change in the total potential from step to 
                  step where we assume self consistency has been achieved. 

    <b>Key name:</b>     semilocal_projectors
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    6
    <b>Max value:</b>    40
    <b>Default:</b>      10
    <b>Description:</b>  Controls the number of semilocal projectors. 

    <b>Key name:</b>     spinorbit
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If set true, spinorbit coupling calculation. 

    <b>Key name:</b>     start_mode
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "LCAO Start"
    <b>Allowed:</b>      "Modified LCAO Start" "Restart TDDFT" "Start TDDFT" "FIREBALL 
                  Start" "LCAO Start" "Restart From File" "Random Start" 
    <b>Description:</b>  How the wavefunctions are initialized. LCAO Start (the default) 
                  uses the atomic orbitals of the pseudopotentials, Random Start 
                  random wavefunctions, and Restart From File reads the files named 
                  by input_wave_function_file. The TDDFT start modes are 
                  experimental. 

    <b>Key name:</b>     stress
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Compute the stress tensor. 

    <b>Key name:</b>     stress_convergence_criterion
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    50.000000
    <b>Default:</b>      0.500000
    <b>Description:</b>  Cell relaxations are converged when every movable stress tensor 
                  component (see cell_movable) is below this value in kbar. 

    <b>Key name:</b>     system_charge
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -unlimited
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Number of excess holes in the system (useful for doped systems). 
                  Example: 2 means system is missing two electrons 

    <b>Key name:</b>     time_reversal
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  if false, no k -> -k symmetry 

    <b>Key name:</b>     use_energy_correction
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  Experimental energy correction term 

    <b>Key name:</b>     vdw_corr
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "None"
    <b>Allowed:</b>      "DFT-D3" "Grimme-D2" "DFT-D2" "None" 
    <b>Description:</b>  Van der Waals correction: None, DFT-D2 (Grimme-D2 is the same) or 
                  DFT-D3 (variant set by dftd3_version). 

    <b>Key name:</b>     vdwdf_grid_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Fine"
    <b>Allowed:</b>      "Fine" "Coarse" 
    <b>Description:</b>  Type of grid to use when computing vdw-df correlation. 

    <b>Key name:</b>     vdwdf_kernel_filepath
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "vdW_kernel_table"
    <b>Allowed:</b>      
    <b>Description:</b>  File/path for vdW_kernel_table data. 

    <b>Key name:</b>     verbose
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag for writing out extra information 

    <b>Key name:</b>     wannier90
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  set up informations for wannier90 interface 

    <b>Key name:</b>     wannier90_scdm_mu
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -unlimited
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Center of the SCDM energy window for the wannier90 interface, 
                  usually near the Fermi energy. 

    <b>Key name:</b>     write_data_period
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -5
    <b>Max value:</b>    50000
    <b>Default:</b>      -1
    <b>Description:</b>  How often to write checkpoint files during the initial quench in 
                  units of SCF steps. 0 or a negative value (the default -1) means 
                  every 5 steps (500 for TDDFT). During structural relaxations or 
                  molecular dynamics checkpoints are written each ionic step. 

    <b>Key name:</b>     write_qmcpack_restart
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If true then a QMCPACK restart file is written at the end of the 
                  run. The legacy writer (qmcpack_restart_parallel = "false") also 
                  writes serial restart files. This also sets localize_localpp = 
                  "false" for the whole run, which changes the total energy 
                  slightly; set localize_localpp = "false" in runs without the 
                  QMCPACK file whose energies are compared with it. 

    <b>Key name:</b>     write_qmcpack_restart_localized
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If true then a QMCPACK restart file for localized orbitals 

    <b>Key name:</b>     write_serial_restart
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  RMG normally writes parallel restart files. These require that 
                  restarts have the same processor topology. If write_serial_restart 
                  = "true" then RMG will also write a serial restart file that can 
                  be used with a different processor topology 

</pre>
## Cell parameter options

<pre>
    <b>Key name:</b>     atomic_coordinate_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Absolute"
    <b>Allowed:</b>      "Absolute" "Cell Relative" 
    <b>Description:</b>  Flag indicated whether or not atomic coordinates are absolute or 
                  cell relative. 

    <b>Key name:</b>     bravais_lattice_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "None"
    <b>Allowed:</b>      "Orthorhombic Primitive" "Monoclinic Primitive" "Tetragonal 
                  Primitive" "Hexagonal Primitive" "Cubic Body Centered" "Triclinic 
                  Primitive" "Cubic Face Centered" "Cubic Primitive" "None" 
    <b>Description:</b>  Bravais Lattice Type. 

    <b>Key name:</b>     cell_movable
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "0 0 0 0 0 0 0 0 0 "
    <b>Description:</b>  Nine flags (0 or 1), one for each Cartesian component of the three 
                  lattice vectors, selecting which may change in a cell relaxation 
                  (cell_relax). If all are 0 (the default), every non-zero component 
                  may change. 

    <b>Key name:</b>     crds_units
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Bohr"
    <b>Allowed:</b>      "Angstrom" "Bohr" 
    <b>Description:</b>  Units for the atomic coordinates. 

    <b>Key name:</b>     frac_symmetry
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  For supercell calculation, one can disable the fractional 
                  translation symmetry 

    <b>Key name:</b>     grid_spacing
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.350000
    <b>Description:</b>  Approximate grid spacing (bohr). 

    <b>Key name:</b>     kpoint_distribution
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -2147483647
    <b>Max value:</b>    2147483647
    <b>Default:</b>      -1
    <b>Description:</b>  This option affects kpoint parallelization. If there are M MPI 
                  procs then N = M/kpoint_distribution procs are assigned to each 
                  kpoint. M must be evenly divisible by kpoint_distribution. 

    <b>Key name:</b>     kpoint_is_shift
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "0 0 0 "
    <b>Description:</b>  Three-D layout of the kpoint shift. 

    <b>Key name:</b>     kpoint_mesh
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "1 1 1 "
    <b>Description:</b>  Three-D layout of the kpoint mesh. 

    <b>Key name:</b>     kpoint_units
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Reciprocal lattice"
    <b>Allowed:</b>      "2pi/alat" "Reciprocal lattice" 
    <b>Description:</b>  Units of the k-points given with kpoints and 
                  kpoints_bandstructure: Reciprocal lattice (fractions of the 
                  reciprocal lattice vectors) or 2pi/alat. 

    <b>Key name:</b>     lattice_units
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Bohr"
    <b>Allowed:</b>      "Alat" "Angstrom" "Bohr" 
    <b>Description:</b>  Units for the lattice vectors: Bohr, Angstrom or Alat. 

    <b>Key name:</b>     lattice_vector
    <b>Required:</b>     no
    <b>Key type:</b>     double array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "0 0 0 0 0 0 0 0 0 "
    <b>Description:</b>  The simulation cell may be specified using either lattice vectors, 
                  a0, a1, a2 or by lattice constants and a bravais lattice type. If 
                  lattice vectors are used they should be entered as a 3x3 matrix. 

    <b>Key name:</b>     ldos_end_grid
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "-1 -1 -1 "
    <b>Description:</b>  Grid point (ix1, iy1, iz1) where the LDOS line ends. 

    <b>Key name:</b>     ldos_start_grid
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "-1 -1 -1 "
    <b>Description:</b>  Grid point (ix0, iy0, iz0) where the LDOS line starts. 

    <b>Key name:</b>     potential_grid_refinement
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    4
    <b>Default:</b>      2
    <b>Description:</b>  Ratio of the potential grid density to the wavefunction grid 
                  density. For example if the wavefunction grid is (72,72,72) and 
                  potential_grid_refinement = "2" then the potential grid would be 
                  (144,144,144). The default value is 2 but it may sometimes be 
                  beneficial to adjust this. (For USPP the minimum value is also 2 
                  and it cannot be set lower. NCPP can be set to 1). 

    <b>Key name:</b>     processor_grid
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "1 1 1 "
    <b>Description:</b>  Three-D (x,y,z) layout of the MPI processes. 

    <b>Key name:</b>     sts_end_grid
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "-1 -1 -1 "
    <b>Description:</b>  Grid point (ix1, iy1, iz1) where the STS line ends. The start and 
                  end points must form a line on the real space grid. 

    <b>Key name:</b>     sts_start_grid
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "-1 -1 -1 "
    <b>Description:</b>  Grid point (ix0, iy0, iz0) where the STS line starts. 

    <b>Key name:</b>     use_symmetry
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2
    <b>Default:</b>      2
    <b>Description:</b>  0: never use symmetry, 1: always use symmetry, 2 (the default): 
                  use symmetry except for gamma point calculations. 

    <b>Key name:</b>     wavefunction_grid
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "1 1 1 "
    <b>Description:</b>  Three-D (x,y,z) dimensions of the grid the wavefunctions are 
                  defined on. 

</pre>
## Pseudopotential related options

<pre>
    <b>Key name:</b>     all_electron_parm
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> Yes
    <b>Min value:</b>    1
    <b>Max value:</b>    12
    <b>Default:</b>      4
    <b>Description:</b>  Gygi all electron parameter. 

    <b>Key name:</b>     atomic_orbital_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "delocalized"
    <b>Allowed:</b>      "delocalized" "localized" 
    <b>Description:</b>  Atomic Orbital Type. Choices are localized and delocalized. 

    <b>Key name:</b>     energy_cutoff_parameter
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.600000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.800000
    <b>Description:</b>  Not used in this version. 

    <b>Key name:</b>     filter_factor
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.060000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Fraction of the largest |G|^2 of the wavefunction grid (inscribed 
                  sphere) kept when filtering in G space. 1.0 (the default) keeps 
                  them all. 

    <b>Key name:</b>     internal_pseudo_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "sg15"
    <b>Allowed:</b>      "all_electron" "nc_standard" "pd_standard" "nc_accuracy" 
                  "nc_default" "pd_precision" "sg15" "ultrasoft" 
    <b>Description:</b>  Internal pseudopotential type. Choices are sg15, ultrasoft, 
                  pd_precision, pd_standard, nc_accuracy, nc_standard, nc_default or 
                  all_electron. 

    <b>Key name:</b>     localize_localpp
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  The local potential associated with a particular ion also decays 
                  rapidly in real-space with increasing r. As with beta projectors 
                  truncating the real-space representation for large cells can lead 
                  to significant computational savings with a small loss of accuracy 
                  but it should be set to false for small cells. 

    <b>Key name:</b>     localize_projectors
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  The Beta function projectors for a particular ion decay rapidly in 
                  real-space with increasing r. For large cells truncating the 
                  real-space representation of the projector can lead to significant 
                  computational savings with a small loss of accuracy. For smaller 
                  cells the computational cost is the same for localized or 
                  delocalized projectors so it is better to set localize_projectors 
                  to false. 

    <b>Key name:</b>     max_nlradius
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    2.000000
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      10000.000000
    <b>Description:</b>  maximum radius for non-local projectors 

    <b>Key name:</b>     max_qradius
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    2.000000
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      10000.000000
    <b>Description:</b>  maximum radius for qfunc in ultra-pseudopotential 

    <b>Key name:</b>     min_nlradius
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      2.000000
    <b>Description:</b>  minimum radius for non-local projectors 

    <b>Key name:</b>     min_qradius
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      2.000000
    <b>Description:</b>  minimum radius for qfunc in ultra-pseudopotential 

    <b>Key name:</b>     projector_expansion_factor
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.500000
    <b>Max value:</b>    3.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  When using localized projectors the radius can be adjusted with 
                  this parameter. 

    <b>Key name:</b>     pseudopotential
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  External pseudopotentials may be specified with this input key. 
                  The format uses the atomic symbol followed by the pseudopotential 
                  file name. pseudopotential = "Ni Ni.UPF O O.UPF" 

    <b>Key name:</b>     use_bessel_projectors
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  When a semi-local pseudopotential is being used projectors will be 
                  generated using Bloechl's procedure with Bessel functions as the 
                  basis set if this is true. 

</pre>
## Kohn Sham solver options

<pre>
    <b>Key name:</b>     davidson_max_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    5
    <b>Max value:</b>    20
    <b>Default:</b>      8
    <b>Description:</b>  Maximum number of iterations for davidson diagonalization. 

    <b>Key name:</b>     davidson_multiplier
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    6
    <b>Default:</b>      0
    <b>Description:</b>  The davidson solver expands the eigenspace with the maximum 
                  expansion factor being set by the value of davidson_multiplier. 
                  Larger values often lead to faster convergence but because the 
                  computational cost of the davidson diagonalization step scales as 
                  the cube of the number of eigenvectors the optimal value based on 
                  the fastest time to solution depends on the number of orbitals. If 
                  not specified explicitly or set to 0 or 1 RMG uses the following 
                  algorithm to set the value. 
                  
                  Number of orbitals <= 600 davidson_multiplier= "4" 
                  600 < Number of orbitals <= 900 davidson_multiplier = "3" 
                  Number of orbitals > 900 davidson_multiplier = "2" 
                  
                  For very large problems the N^3 scaling makes even a factor of 2 
                  prohibitively costly and the multigrid solver is a better choice. 

    <b>Key name:</b>     davidson_premg
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    8
    <b>Default:</b>      0
    <b>Description:</b>  If the davidson solver is selected this parameter controls the 
                  number of multigrid steps to use before enabling davidson. 

    <b>Key name:</b>     kohn_sham_coarse_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.200000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Time step to use in the kohn-sham multigrid solver on the coarse 
                  levels. 

    <b>Key name:</b>     kohn_sham_fd_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    6
    <b>Max value:</b>    12
    <b>Default:</b>      8
    <b>Description:</b>  RMG uses finite differencing to represent the kinetic energy 
                  operator and the accuracy of the representation is controllable by 
                  the kohn_sham_fd_order parameter. The default is 8 and is fine for 
                  most purposes but higher accuracy is obtainable with 10th or 12th 
                  order at the cost of some additional computational expense. 

    <b>Key name:</b>     kohn_sham_mg_levels
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -1
    <b>Max value:</b>    6
    <b>Default:</b>      -1
    <b>Description:</b>  Number of multigrid levels to use in the kohn-sham multigrid 
                  preconditioner. -1 (the default) selects it automatically. 

    <b>Key name:</b>     kohn_sham_mg_timestep
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    2.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  timestep for multigrid correction. 

    <b>Key name:</b>     kohn_sham_mucycles
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    6
    <b>Default:</b>      3
    <b>Description:</b>  Number of multigrid preconditioned updates of the orbitals in each 
                  SCF step with the multigrid Kohn-Sham solver. Each update applies 
                  the Hamiltonian, the multigrid preconditioner and an 
                  orthogonalization. More updates converge the orbitals further per 
                  SCF step at a higher cost per step. For metals, if Broyden or 
                  Pulay mixing stalls or the residual oscillates late in the SCF, 
                  increasing this value (e.g. to 6) usually restores convergence, 
                  often in fewer SCF steps: the density mixing needs the orbitals 
                  converged well beyond the change in the density from step to step. 
                  Linear mixing is less sensitive to this. 

    <b>Key name:</b>     kohn_sham_post_smoothing
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    5
    <b>Default:</b>      2
    <b>Description:</b>  Number of global grid post-smoothing steps to perform after a 
                  multigrid preconditioner iteration. 

    <b>Key name:</b>     kohn_sham_pre_smoothing
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    5
    <b>Default:</b>      2
    <b>Description:</b>  Number of global grid pre-smoothing steps to perform before a 
                  multigrid preconditioner iteration. 

    <b>Key name:</b>     kohn_sham_solver
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "multigrid"
    <b>Allowed:</b>      "davidson" "multigrid" 
    <b>Description:</b>  RMG supports a pure multigrid Kohn-Sham solver (the default) as 
                  well as a multigrid preconditioned davidson solver. The multigrid 
                  solver works well for both small and large problems. The davidson 
                  solver can be faster for small problems but can be much slower for 
                  large ones. With hybrid functionals the davidson solver uses the 
                  ACE exchange operator (exx_ace defaults to on with davidson); the 
                  multigrid solver can use either ACE or slot-vector exchange. 

    <b>Key name:</b>     kohn_sham_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    2.000000
    <b>Default:</b>      0.660000
    <b>Description:</b>  Smoothing timestep to use on the fine grid in the kohn-sham 
                  multigrid preconditioner. 

    <b>Key name:</b>     prolong_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    12
    <b>Default:</b>      10
    <b>Description:</b>  Debug option that controls interpolation order used to form the 
                  charge density and to compute the kinetic component of stress. If 
                  a value of 0 is selected then an FFT will be used. 

    <b>Key name:</b>     random_unoccupied_start
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Multigrid solver with an LCAO start: after the initial subspace 
                  diagonalization the upper half of the unoccupied states (at least 
                  8) is replaced by smooth random states. The multigrid solver 
                  converges each state to the eigenvector nearest its start, and in 
                  metals and high symmetry cells the atomic orbitals can miss 
                  states, which the SCF then never finds or finds late (a 32 atom Cu 
                  cell converged 0.22 Ha too high). Occupied states and the lower 
                  unoccupied states keep their LCAO start. Not used with davidson, 
                  for restarts or for band structure runs. 

    <b>Key name:</b>     unoccupied_tol_factor
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000
    <b>Max value:</b>    100000.000000
    <b>Default:</b>      1000.000000
    <b>Description:</b>  When using the Davidson Kohn-Sham solver unoccupied states are 
                  converged to a less stringent tolerance than occupied orbitals 
                  with the ratio set by this parameter. 

    <b>Key name:</b>     use_block_diag
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag indicating whether or not to use block diagonalization. 

    <b>Key name:</b>     use_rmm_diis
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag indicating whether or not to use the RMM-DIIS algorithm in 
                  the multigrid solver. 

</pre>
## Exchange correlation options

<pre>
    <b>Key name:</b>     exchange_correlation_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "AUTO_XC"
    <b>Allowed:</b>      "hartree-fock" "VDW-DF" "vdw-df" "gaupbe" "HSE" "PBE0" "mgga tb09" 
                  "TB09" "VDW-DF-CX" "optbk88" "AUTO_XC" "BLYP" "hse" "tb09" "GGA 
                  BLYP" "GGA XB CP" "ev93" "GGA XP CP" "Q2D" "pbe0" "PW91" "pbe" 
                  "bp" "vdw-df-c09" "optb86b" "pbesol" "pw91" "b86bpbe" "BP" "blyp" 
                  "PBE" "pz" "PZ" "LDA" "hcth" "revpbe" "m06l" "REVPBE" "vdw-df-cx" 
                  "pw86pbe" "B3LYP" "PW86PBE" "PBESOL" "sla+pw+pbe+vdw1" "sogga" 
                  "q2d" "MGGA TB09" "GGA PBE" "wc" "tpss" "HCTH" "b3lyp" "olyp" 
    <b>Description:</b>  Most pseudopotentials specify the exchange correlation type they 
                  were generated with and the default value of AUTO_XC means that 
                  the type specified in the pseudopotial is what RMG will use. That 
                  can be overridden by specifying a value here. Some options require 
                  that RMG be linked with an external libxc library and will fail at 
                  runtime if this has not been done. 

    <b>Key name:</b>     exx_ace
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Use the adaptively compressed exchange operator (ACE) in the inner 
                  SCF loop of hybrid functional calculations. After every exact 
                  exchange step the exchange vectors V_x psi_i are compressed into a 
                  Hermitian operator -xi xi^H that acts on any vector. Without it 
                  each orbital gets its own fixed exchange vector (slot vectors), 
                  which only works with the multigrid solver and uses linear charge 
                  mixing and one mu-cycle per step. With ACE the davidson solver can 
                  be used while exact exchange is active, the multigrid solver keeps 
                  all its mu-cycles, Pulay or Broyden charge mixing is used in the 
                  inner loop and all states are diagonalized as one block (as with 
                  slot vectors). Neither is better in general: ACE often needs fewer 
                  outer steps, but slot-vector inner steps with the multigrid solver 
                  are several times cheaper, and which is faster in wall-clock time 
                  depends on the system. Both converge to the same total energy 
                  within the convergence criteria. exx_energy_convergence_criterion 
                  then applies to the change of the total energy, and the outer loop 
                  energies are printed with 9 decimals. Default: on with the 
                  davidson kohn_sham_solver (without it the exact exchange steps 
                  would fall back to the multigrid solver), off with multigrid; 
                  setting it in the input overrides both. 

    <b>Key name:</b>     exx_convergence_criterion
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000e-12
    <b>Max value:</b>    1.000000e-06
    <b>Default:</b>      1.000000e-09
    <b>Description:</b>  EXX outer loop exit criterion on vexx_rms, the RMS change of the 
                  exchange vectors V_x psi_i from one outer step to the next 
                  (printed as vexx_rms). It is used only on outer steps that replace 
                  the exchange (exx_vexx_mixing 1, see there), and not with exx_ace 
                  when exx_energy_convergence_criterion is set. This is a test on 
                  the exchange potential, not on an energy; 
                  exx_energy_convergence_criterion is the corresponding test in Ha. 
                  Whichever criterion is met first ends the outer loop. 

    <b>Key name:</b>     exx_energy_convergence_criterion
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000e-02
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Optional EXX outer loop exit criterion in Ha. With slot-vector 
                  exchange (exx_ace off) it applies to exx_delta = |f1 - (f0+f2)/2|, 
                  where f0, f1 and f2 are the Fock energies of the previous and 
                  current orbitals (the quantity Quantum ESPRESSO calls dexx), which 
                  has to stay below it on two consecutive outer steps; setting it 
                  also turns on the over-relaxation of exx_vexx_mixing. With exx_ace 
                  it applies to the total energy instead: two consecutive changes 
                  between outer steps below it (exx_delta is far smaller than the 
                  energy error with ACE). 0 disables it, and the outer loop then 
                  stops on exx_convergence_criterion or on a single total energy 
                  change below 1e-7 Ha. 

    <b>Key name:</b>     exx_energy_stop
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Slot-vector exchange only (not exx_ace). Let the EXX outer loop 
                  also stop once the total energy has converged: two consecutive 
                  changes of the total energy between outer steps below 10 times 
                  exx_energy_convergence_criterion, with exx_delta within 10 times 
                  that criterion. Near convergence exx_delta can decrease slowly 
                  while the energy no longer changes. Set it to false for the 
                  tightest consistency between the orbitals and their exchange, e.g. 
                  for QMCPACK: the outer loop then runs until exx_delta (twice in a 
                  row) or vexx_rms is below its criterion, and the single-step 
                  energy test used without exx_energy_convergence_criterion is off 
                  too. 

    <b>Key name:</b>     exx_filter_fraction
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    0.100000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  The wavefunctions used for the exact exchange kernel are filtered 
                  in G-space by this fraction with the default value of 1.0 meaning 
                  no filtering. 

    <b>Key name:</b>     exx_fraction
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -1.000000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      -1.000000
    <b>Description:</b>  Fraction of exact exchange in a hybrid functional. A negative 
                  value (the default) uses the fraction defined by the functional. 

    <b>Key name:</b>     exx_qpoint_mesh
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "0 0 0 "
    <b>Description:</b>  q-point mesh for the exact exchange sum (QE nqx1 nqx2 nqx3). Each 
                  entry must divide the corresponding kpoint_mesh entry. 0 0 0 uses 
                  the full kpoint mesh. 

    <b>Key name:</b>     exx_vexx_mixing
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    2.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Mixing of the exchange potential at each EXX outer step: vexx = 
                  a*vexx_new + (1-a)*vexx_old, where vexx_old is the previous 
                  exchange applied to the current orbitals. 0 (the default) 
                  over-relaxes with a = 1.2 from the second outer step on in 
                  collinear runs with exx_energy_convergence_criterion set (1 for 
                  noncollinear and spin-orbit runs, and without that criterion), and 
                  falls back to 1 if the exchange residual (vexx_rms) grows by more 
                  than 2x in one step or on two consecutive steps (growth within 10x 
                  of exx_convergence_criterion is ignored as noise). With a factor 
                  other than 1, vexx_rms measures the error of the extrapolation, 
                  not the change of the exchange, and exx_convergence_criterion does 
                  not end the outer loop. Any other value is used as a fixed factor: 
                  1 replaces the exchange (no mixing), values below 1 damp the outer 
                  loop (e.g. 0.5 for spin-polarized systems with states at the Fermi 
                  level whose outer loop cycles), values above 1 over-relax it (try 
                  1.0 or 1.1 if the default makes the outer loop oscillate). 

    <b>Key name:</b>     exxdiv_treatment
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "gygi-baldereschi"
    <b>Allowed:</b>      "none" "gygi-baldereschi" 
    <b>Description:</b>  Exact exchange method for handling exx divergence at G=0. 

    <b>Key name:</b>     vexx_fft_precision_switch
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      10.000000
    <b>Description:</b>  Adaptive precision of the exact exchange FFTs. Vexx uses single 
                  precision FFTs (unless vexx_fft_threshold says otherwise) until 
                  vexx_rms falls below this factor times exx_convergence_criterion, 
                  or until the outer loop would stop, and double precision for the 
                  rest of the outer loop. Single precision biases the total energy 
                  (NiO64 HSE: 1.3e-5 Ha, NiO512: 2.8e-5 Ha) but is much cheaper on 
                  hardware with weak double precision; the switch keeps that speed 
                  for most of the run and removes the bias from the final energy. 
                  After the switch the stop tests only compare quantities computed 
                  in double precision, which costs one or two extra outer steps. 0 
                  turns the switch off (single precision throughout, the previous 
                  behavior). 

    <b>Key name:</b>     vexx_fft_threshold
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000e-14
    <b>Max value:</b>    0.100000
    <b>Default:</b>      1.000000e-14
    <b>Description:</b>  Exact exchange FFTs use single precision while |exx_delta| is 
                  above this value and double precision below it. The default 
                  (1e-14) keeps single precision until vexx_fft_precision_switch 
                  moves the outer loop to double precision; that switch is the usual 
                  control. Single precision biases the total energy at the 1e-5 Ha 
                  level (see vexx_fft_precision_switch). 

    <b>Key name:</b>     x_gamma_extrapolation
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  if set true, use exx extrapolation to gamma 

</pre>
## Orbital occupation options

<pre>
    <b>Key name:</b>     MP_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    5
    <b>Default:</b>      2
    <b>Description:</b>  Order of the Methfessel-Paxton occupation function 
                  (occupations_type MethfesselPaxton). 0 gives the Gaussian (error 
                  function) distribution. 

    <b>Key name:</b>     dos_broading
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.100000
    <b>Description:</b>  Gaussian broadening in eV for the density of states with 
                  dos_method Gaussian. 

    <b>Key name:</b>     dos_method
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "tetrahedra"
    <b>Allowed:</b>      "Gaussian" "tetrahedra" 
    <b>Description:</b>  Method for the density of states: tetrahedra (see tetra_method) or 
                  Gaussian (see dos_broading). 

    <b>Key name:</b>     occupation_electron_temperature_eV
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    2.000000
    <b>Default:</b>      0.040000
    <b>Description:</b>  Target electron temperature when not using fixed occupations. 

    <b>Key name:</b>     occupation_number_mixing
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Mixing parameter for orbital occupations when not using fixed 
                  occupations. 

    <b>Key name:</b>     occupations_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Fermi Dirac"
    <b>Allowed:</b>      "Tetrahedron" "MethfesselPaxton" "Cold Smearing" "Error Function" 
                  "Gaussian" "Fermi Dirac" "Fixed" 
    <b>Description:</b>  RMG supports several different ways of specifying orbital 
                  occupations. For a spin polarized system one may specify the 
                  occupations for up and down separately. In the case of a non-zero 
                  electronic temperature these will be adjusted as the calculation 
                  proceeds based on this setting. 

    <b>Key name:</b>     states_count_and_occupation
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  Occupation string for states. Format for a system with 240 
                  electrons and 20 unoccupied states would be. "120 2.0 20 0.0" 

    <b>Key name:</b>     states_count_and_occupation_spin_down
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  Occupation string for spin down states. Format is the same as for 
                  states_count_and_occupation. Total number of states must match 
                  spin up occupation string. 

    <b>Key name:</b>     states_count_and_occupation_spin_up
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  Occupation string for spin up states. Format is the same as for 
                  states_count_and_occupation. Total number of states must match 
                  spin down occupation string. 

    <b>Key name:</b>     tetra_method
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Bloechl"
    <b>Allowed:</b>      "Optimized" "Linear" "Bloechl" 
    <b>Description:</b>  Tetrahedron method for occupations_type Tetrahedron and dos_method 
                  tetrahedra. 

    <b>Key name:</b>     tot_magnetization
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -10000.000000
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      -10000.000000
    <b>Description:</b>  Fixed total magnetization (number of up minus down electrons) for 
                  a spin polarized calculation with smeared occupations; each spin 
                  gets its own Fermi level. The default -10000 leaves the 
                  magnetization free. 

    <b>Key name:</b>     unoccupied_states_per_kpoint
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -2147483647
    <b>Max value:</b>    2147483647
    <b>Default:</b>      -1
    <b>Description:</b>  Number of unoccupied states per k-point. The default (-1, or any 
                  negative value) uses 20% of the number of occupied states or 10, 
                  whichever is larger, and at least an estimate from the atomic 
                  configurations that allows for empty d and f shells. RMG prints a 
                  warning when fewer are given. For metals with the multigrid solver 
                  the default can be too small: the highest states in the subspace 
                  converge least well, and with no gap above the Fermi level the 
                  subspace diagonalization mixes their errors into the partly 
                  occupied states, which can make convergence slow or fail. Use 
                  enough unoccupied states that the total number of states exceeds 
                  the number of LCAO starting orbitals by a margin (16 atom bcc Fe 
                  with 128 occupied states converged well with 64 unoccupied, 32 
                  above the 160 LCAO orbitals, and slowly or not at all with fewer). 
                  The Davidson solver is much less sensitive to this. 

</pre>
## Charge density mixing options

<pre>
    <b>Key name:</b>     charge_broyden_mag_weight
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    100.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Weight of the magnetization density in the Broyden mixing metric 
                  for spin-polarized and noncollinear calculations. The charge 
                  enters the metric through its Hartree energy; the magnetization 
                  enters as (weight/pi) times the integral of |dm|^2, so the default 
                  of 1.0 matches the convention used by Quantum ESPRESSO. With 0 
                  only the charge is in the metric (the behavior before version 8.0) 
                  and the magnetization is in effect mixed linearly, which can stall 
                  or diverge for magnetic systems. Values well below 1 can stall 
                  close to convergence and large values slow convergence. Ignored 
                  for non-spin-polarized runs and for Linear and Pulay mixing. The 
                  environment variable RMG_BROYDEN_MAG_WEIGHT overrides it. 

    <b>Key name:</b>     charge_broyden_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    12
    <b>Default:</b>      10
    <b>Description:</b>  Number of previous steps to use when Broyden mixing is used to 
                  update the charge density. 

    <b>Key name:</b>     charge_density_mixing
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.500000
    <b>Description:</b>  Proportion of the current charge density to replace with the new 
                  density after each scf step when linear mixing is used. 

    <b>Key name:</b>     charge_mixing_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Auto"
    <b>Allowed:</b>      "Broyden" "Auto" "Pulay" "Linear" 
    <b>Description:</b>  RMG supports Broyden, Pulay and Linear mixing. When the davidson 
                  Kohn-Sham solver is selected Broyden or Pulay are preferred. For 
                  the multigrid solver Broyden is usually the best choice. Auto (the 
                  default) selects Broyden. Broyden and Pulay build a model of the 
                  response from the previous SCF steps and need the orbitals to be 
                  well converged in each step. With the multigrid solver for metals, 
                  if Broyden stalls or the residual oscillates late in the SCF, 
                  increase kohn_sham_mucycles (e.g. to 6) or use Linear mixing, 
                  which tolerates less converged orbitals. With hybrid functionals 
                  and slot-vector exchange (exx_ace off) the inner EXX loops always 
                  use linear mixing. 

    <b>Key name:</b>     charge_pulay_Gspace
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  if set true, charge density mixing the residual in G space 

    <b>Key name:</b>     charge_pulay_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    10
    <b>Default:</b>      5
    <b>Description:</b>  Number of previous steps to use when Pulay mixing is used to 
                  update the charge density. 

    <b>Key name:</b>     charge_pulay_refresh
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      100
    <b>Description:</b>  charge Pulay mixing reset steps. 

    <b>Key name:</b>     drho_precond
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  if set true, charge density residual is preconded with 
                  q^2/(q^2+q0^2) 

    <b>Key name:</b>     drho_precond_q0
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    10.000000
    <b>Default:</b>      0.250000
    <b>Description:</b>  Kerker type preconditioning the charge density residual by 
                  q^2/(q^2+q0^2) See Kresse and Furthmueller, Computational 
                  Materials Science 6 (1996) 15-50 

    <b>Key name:</b>     ldau_mixing
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Proportion of the current ldau occupation to replace with the new 
                  ones after each scf step when linear mixing is used. 

    <b>Key name:</b>     ldau_mixing_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Linear"
    <b>Allowed:</b>      "Broyden" "Auto" "Pulay" "Linear" 
    <b>Description:</b>  Mixing of the DFT+U occupations: Linear (the default) or Pulay. 
                  Broyden and Auto, accepted because the choices are shared with 
                  charge_mixing_type, also use Pulay. 

    <b>Key name:</b>     ldau_pulay_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    10
    <b>Default:</b>      5
    <b>Description:</b>  Number of previous steps to use when Pulay mixing is used to 
                  update the ldau occupation . 

    <b>Key name:</b>     ldau_pulay_refresh
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      100
    <b>Description:</b>  ldau pulay mixing reset steps 

    <b>Key name:</b>     ldau_pulay_scale
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Mixing factor applied to the residual in Pulay mixing of the DFT+U 
                  occupations. 

    <b>Key name:</b>     potential_acceleration_constant_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    4.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Deprecated and ignored: potential acceleration is always off and 
                  the option will be removed. It applied a band by band update of 
                  the self-consistent potential in the CPU multigrid solver only 
                  (not in the GPU solver or with davidson). 

    <b>Key name:</b>     resta_beta
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1000.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Beta parameter for resta charge density preconditioning. The 
                  default value of 0.0 means the value is determined automatically. 

</pre>
## Relaxation and Molecular dynamics options

<pre>
    <b>Key name:</b>     dynamic_time_counter
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    0
    <b>Default:</b>      0
    <b>Description:</b>  Internal: dynamic time step counter written to restart files. Not 
                  for user input. 

    <b>Key name:</b>     dynamic_time_delay
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    5
    <b>Max value:</b>    5
    <b>Default:</b>      5
    <b>Description:</b>  Internal: steps before the dynamic ionic time step may increase. 
                  Fixed at 5. 

    <b>Key name:</b>     force_grad_order
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    12
    <b>Default:</b>      8
    <b>Description:</b>  Atomic forces may be computed to varying degrees of accuracy 
                  depending on the requirements of a specific problem. A value of 0 
                  implies highest accuracy which is obtained by using FFTs in place 
                  of finite differencing. A value other than 0 must equal 
                  kohn_sham_fd_order, otherwise FFTs (0) are used. 

    <b>Key name:</b>     ionic_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      50.000000
    <b>Description:</b>  Ionic time step for use in molecular dynamics and structure 
                  optimizations. 

    <b>Key name:</b>     ionic_time_step_decrease
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.500000
    <b>Description:</b>  Factor by which ionic timestep is decreased when dynamic timesteps 
                  are enabled. 

    <b>Key name:</b>     ionic_time_step_increase
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000
    <b>Max value:</b>    3.000000
    <b>Default:</b>      1.100000
    <b>Description:</b>  Factor by which ionic timestep is increased when dynamic timesteps 
                  are enabled. 

    <b>Key name:</b>     max_ionic_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    150.000000
    <b>Default:</b>      150.000000
    <b>Description:</b>  Maximum ionic time step to use for molecular dynamics or 
                  structural optimizations. 

    <b>Key name:</b>     max_md_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      100
    <b>Description:</b>  Maximum number of molecular dynamics steps to perform. 

    <b>Key name:</b>     md_integration_order
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "5th Beeman-Velocity Verlet"
    <b>Allowed:</b>      "5th Beeman-Velocity Verlet" "3rd Beeman-Velocity Verlet" "2nd 
                  Velocity Verlet" 
    <b>Description:</b>  Integration order for molecular dynamics. 

    <b>Key name:</b>     md_nose_oscillation_frequency_THz
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      15.590000
    <b>Description:</b>  Oscillation frequency (THz) of the Nose-Hoover thermostats. 

    <b>Key name:</b>     md_number_of_nose_thermostats
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    5
    <b>Max value:</b>    5
    <b>Default:</b>      5
    <b>Description:</b>  Number of Nose thermostats to use during Constant Volume and 
                  Temperature MD. 

    <b>Key name:</b>     md_randomize_velocity
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  The initial ionic velocities for a molecular dynamics run are 
                  randomly initialized to the target temperature. 

    <b>Key name:</b>     md_temperature
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      300.000000
    <b>Description:</b>  Target MD Temperature. 

    <b>Key name:</b>     md_temperature_control
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Nose Hoover Chains"
    <b>Allowed:</b>      "Anderson Rescaling" "Nose Hoover Chains" 
    <b>Description:</b>  Type of temperature control method to use in molecular dynamics. 

    <b>Key name:</b>     relax_dynamic_timestep
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag indicating whether or not to use dynamic timesteps in 
                  relaxation mode. 

    <b>Key name:</b>     relax_mass
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Atomic"
    <b>Allowed:</b>      "Equal" "Atomic" 
    <b>Description:</b>  Mass to use for structural relaxation, either atomic masses, or 
                  the mass of carbon for all atoms. 

    <b>Key name:</b>     relax_max_force
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      2.500000e-03
    <b>Description:</b>  Force value at which an ionic relaxation is considered to be 
                  converged. 

    <b>Key name:</b>     relax_method
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "LBFGS"
    <b>Allowed:</b>      "LBFGS" "MD Min" "Quick Min" "FIRE" "Fast Relax" 
    <b>Description:</b>  Type of relaxation method to use for structural optimizations. 

    <b>Key name:</b>     renormalize_forces
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag indicating whether or not to renormalize forces. 

    <b>Key name:</b>     tddft_cn_tolerance
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    1.000000e-14
    <b>Max value:</b>    1.000000e-04
    <b>Default:</b>      1.000000e-10
    <b>Description:</b>  Relative residual at which the linear solver of the 
                  crank-nicolson TDDFT propagator stops. 

    <b>Key name:</b>     tddft_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      0.200000
    <b>Description:</b>  Time step of the TDDFT propagation in atomic units. 

</pre>
## Diagonalization options

<pre>
    <b>Key name:</b>     extra_random_lcao_states
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      0
    <b>Description:</b>  LCAO (Linear Combination of Atomic Orbitals) is the default 
                  startup method for RMG. The atomic orbitals are obtained from the 
                  pseudopotentials but in some cases better convergence may be 
                  obtained by adding extra random wavefunctions in addition to the 
                  atomic orbitals. See also random_unoccupied_start. 

    <b>Key name:</b>     folded_spectrum
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  When the number of eigenvectors is large using folded_spectrum is 
                  substantially faster than standard diagonalization. It also tends 
                  to converge better for metallic systems. It works with the 
                  multigrid kohn_sham_solver but not the davidson solver. 

    <b>Key name:</b>     folded_spectrum_iterations
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    20
    <b>Default:</b>      2
    <b>Description:</b>  Number of folded spectrum iterations to perform. 

    <b>Key name:</b>     folded_spectrum_width
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.100000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.300000
    <b>Description:</b>  Submatrix width to use as a fraction of the full spectrum. The 
                  folded spectrum width ranges from 0.10 to 1.0. For insulators and 
                  semiconductors a value of 0.3 is appropriate. For metals values 
                  between 0.15 to 0.2 tend to be better. The default value is 0.3 

    <b>Key name:</b>     initial_diagonalization
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Perform initial subspace diagonalization. 

    <b>Key name:</b>     period_of_diagonalization
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      1
    <b>Description:</b>  Diagonalization period (per scf step). Mainly for debugging and 
                  should not be changed for production. 

    <b>Key name:</b>     scalapack_block_factor
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    256
    <b>Default:</b>      0
    <b>Description:</b>  Block size to use with scalapack. Optimal value is dependent on 
                  matrix size and system hardware. 

    <b>Key name:</b>     subdiag_driver
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "auto"
    <b>Allowed:</b>      "auto" "rocsolver" "elpa" "cusolver" "magma" "scalapack" "lapack" 
    <b>Description:</b>  Driver for the subspace diagonalization. auto (the default) 
                  selects cusolver in CUDA builds, and otherwise lapack for fewer 
                  than 128 states and elpa (when RMG is built with ELPA) or 
                  scalapack for more. rocsolver uses the GPU in HIP builds. magma 
                  and elpa fall back to auto when RMG was not built with them. 

    <b>Key name:</b>     subdiag_groups
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    16
    <b>Default:</b>      1
    <b>Description:</b>  Number of scalapack or elpa groups. 

</pre>
## Performance related options

<pre>
    <b>Key name:</b>     batch_density
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Interpolate the orbitals to the density grid and accumulate the 
                  density for all occupied states at once (complex orbitals, 
                  collinear, density grid ratio 2, orthogonal cells). On the GPU in 
                  SYCL builds, on the host threads otherwise. In SYCL builds the 
                  halo exchange passes device buffers to MPI, which needs a 
                  GPU-aware MPI (the default on Aurora). Default true for SYCL 
                  builds and false otherwise. 

    <b>Key name:</b>     batch_preconditioner
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Apply the Davidson multigrid preconditioner to all unconverged 
                  states at once (complex orbitals, collinear). On the GPU in SYCL 
                  builds (single precision, as the per-state preconditioner), on the 
                  host threads otherwise. In SYCL builds the halo exchange passes 
                  device buffers to MPI, which needs a GPU-aware MPI (the default on 
                  Aurora). Default true for SYCL builds and false otherwise. 

    <b>Key name:</b>     fd_allocation_limit
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1024
    <b>Max value:</b>    262144
    <b>Default:</b>      65536
    <b>Description:</b>  Not used in this version. 

    <b>Key name:</b>     gpu_density
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "auto"
    <b>Allowed:</b>      "host" "gpu" "auto" 
    <b>Description:</b>  Where the new charge density is built in CUDA and HIP builds. auto 
                  uses the GPU and builds it on the host only when the estimated 
                  device memory of the GPU multigrid path (coalesce_type full, see 
                  the memory report in the log) would not fit otherwise. gpu always 
                  uses the GPU when the prolongation settings allow it. host always 
                  builds it on the host, which is slower but frees the density 
                  scratch and the fine-grid density on each GPU (two to three fine 
                  grids, which does not fall with more GPUs). 

    <b>Key name:</b>     mpi_queue_mode
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Use mpi queue mode. 

    <b>Key name:</b>     non_local_block_size
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -1
    <b>Max value:</b>    40000
    <b>Default:</b>      -1
    <b>Description:</b>  Number of states per block when applying the non-local and S 
                  operators, and per call of the multigrid solver (including the GPU 
                  solver, whose device memory grows with it; see the memory report 
                  in the log). By default (-1) it is set automatically to about a 
                  third of the states, and to all states for hybrid functionals and 
                  the davidson solver, which always use all states. A value set here 
                  is rounded up to a multiple of the number of threads times the 
                  coalesce factor. Larger values can be faster but need more memory. 
                  Expert option. 

    <b>Key name:</b>     preconditioner_threshold
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000e-14
    <b>Max value:</b>    0.100000
    <b>Default:</b>      1.000000e-10
    <b>Description:</b>  Threshold for switching the multigrid solver and preconditioner 
                  from single to double precision: the switch happens when the RMS 
                  change of the total potential (RMS[dV]) or the estimated SCF 
                  accuracy (including its magnetization part) falls below it. The 
                  GPU density accumulation and the subspace reduction follow the 
                  same switch, so a step never mixes precisions. Within an SCF loop 
                  the switch is one-way; every new SCF loop (each EXX inner loop, 
                  each ionic or MD step) starts again in single precision. Larger 
                  values switch earlier (more double precision work, more robust 
                  near convergence); very small values keep the whole run in single 
                  precision. Noncollinear and spin-orbit runs raise values below 
                  1.0e-7 to 1.0e-7, and ultrasoft pseudopotentials with RMM-DIIS set 
                  it to 1.0e-1. Because the estimated SCF accuracy is energy-like, 
                  the switch usually comes well before RMS[dV] reaches the 
                  threshold. 

    <b>Key name:</b>     rmg_threads_per_node
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    64
    <b>Default:</b>      0
    <b>Description:</b>  Number of Multigrid/Davidson threads each MPI process will use. A 
                  value of 0 means set automatically. 

    <b>Key name:</b>     spin_manager_thread
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  When mpi_queue_mode is enabled the manager thread spins instead of 
                  sleeping. 

    <b>Key name:</b>     spin_worker_threads
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  When mpi_queue_mode is enabled the worker threads spin instead of 
                  sleeping. 

    <b>Key name:</b>     state_block_size
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      64
    <b>Description:</b>  State block size used in nlforce. Larger values require more 
                  memory but can be faster. For best results the value should be 
                  2^n. 

    <b>Key name:</b>     use_alt_zgemm
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag indicating whether or not to use alternate zgemm 
                  implementation. 

    <b>Key name:</b>     use_async_allreduce
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  RMG uses MPI_Allreduce function calls in several places and for 
                  large problems these can account for a significant fraction of the 
                  total run time. In most cases using the asynchronous MPI versions 
                  of the functions is faster but this is not true for all platforms 
                  and in that case setting this flag to false can improve 
                  performance. 

    <b>Key name:</b>     use_hwloc
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Use internal hwloc setup if available. If both this and use_numa 
                  are true hwloc takes precedence. 

    <b>Key name:</b>     use_numa
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Numa stands for Non Uniform Memory Access and means that the main 
                  memory of a computer is organized into seperate distinct banks. 
                  Each bank is then attached to a CPU core or group of cores and 
                  while all cores can normally access all banks the access speed is 
                  faster for directly attached banks. Ensuring that individual CPU 
                  cores mostly access memory in banks they are directly attached to 
                  can have a large impact on performance. Process mapping that does 
                  this can normally be done when jobs are submitted and run via 
                  arguments to mpirun/mpiexec but if this is not done setting 
                  use_numa to true will cause RMG to attempt it. 

</pre>
## LDAU options

<pre>
    <b>Key name:</b>     Hubbard_U
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  Hubbard U parameter for each atomic species using the format 
                  Hubbard_U="Ni 6.5 3d 0.0 0.0 0.0" 

    <b>Key name:</b>     ldaU_mode
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "None"
    <b>Allowed:</b>      "Simple" "None" 
    <b>Description:</b>  Type of lda+u implementation. 

    <b>Key name:</b>     ldaU_radius
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000
    <b>Max value:</b>    12.000000
    <b>Default:</b>      9.000000
    <b>Description:</b>  Not used in this version. 

</pre>
## TDDFT related options

<pre>
    <b>Key name:</b>     electric_field_tddft
    <b>Required:</b>     no
    <b>Key type:</b>     double array
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "0 0 0 "
    <b>Description:</b>  Electric field for TDDFT along the reciprocal lattice directions 
                  in Ha/bohr. Only one component can be non-zero. 

    <b>Key name:</b>     restart_tddft
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  restart TDDFT 

    <b>Key name:</b>     tddft_ehpair
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "0 0 0 1 "
    <b>Description:</b>  Electron-hole pair excited for tddft_mode EH pair: the k-point, 
                  the state counted down from the valence band maximum and the state 
                  counted up from the conduction band minimum. 0 0 0 excites from 
                  the valence band maximum to the conduction band minimum at the 
                  first k-point. 

    <b>Key name:</b>     tddft_energy
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  flag to calculate total energy at each tddft step 

    <b>Key name:</b>     tddft_floatprecision
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  use floatprecision for TDDFT matrix update 

    <b>Key name:</b>     tddft_gpu
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "true"
    <b>Description:</b>  Use the GPU for the TDDFT electron dynamics. 

    <b>Key name:</b>     tddft_laser_pulse
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  use laser pulse in TDDFT 

    <b>Key name:</b>     tddft_laser_pulse_para
    <b>Required:</b>     no
    <b>Key type:</b>     double array
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "1 10 10 "
    <b>Description:</b>  Laser pulse parameters omega (eV), t0 and tau (atomic units) for 
                  tddft_laser_pulse: E(t) = E_0 cos(omega t) exp[-(t-t0)^2/tau^2], 
                  with E_0 from electric_field_tddft. 

    <b>Key name:</b>     tddft_mode
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "electric field"
    <b>Allowed:</b>      "EH pair" "vector potential" "point charge" "electric field" 
    <b>Description:</b>  Perturbation that drives the TDDFT run: electric field (see 
                  electric_field_tddft), point charge (see tddft_qpos and 
                  tddft_qgau), vector potential (see tddft_laser_pulse_para) or EH 
                  pair (an electron-hole pair excitation, see tddft_ehpair). 

    <b>Key name:</b>     tddft_noscf
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  TDDFT run read data directly from the last scf job 

    <b>Key name:</b>     tddft_predictor
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  tddft predictor 

    <b>Key name:</b>     tddft_propagator
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "magnus"
    <b>Allowed:</b>      "crank-nicolson" "magnus" 
    <b>Description:</b>  Time propagation method for TDDFT. magnus propagates the density 
                  matrix in the basis of the ground state orbitals. crank-nicolson 
                  propagates the occupied orbitals directly on the wavefunction 
                  grid, so the result does not depend on the number of unoccupied 
                  states. It always uses complex orbitals, also at the gamma 
                  point. 

    <b>Key name:</b>     tddft_qgau
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      1.000000
    <b>Description:</b>  Width parameter of the Gaussian charge that replaces the point 
                  charge of tddft_mode point charge. 

    <b>Key name:</b>     tddft_qpos
    <b>Required:</b>     no
    <b>Key type:</b>     double array
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "0 0 0 "
    <b>Description:</b>  Cartesian coordinates of the point charge for tddft_mode point 
                  charge. 

    <b>Key name:</b>     tddft_start_state
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      0
    <b>Description:</b>  First state propagated in the TDDFT dynamics. Lower states keep 
                  fixed occupations and their contribution to the charge density 
                  does not change during the TDDFT run. 

    <b>Key name:</b>     tddft_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      2000
    <b>Description:</b>  Maximum number of tddft steps to perform. 

    <b>Key name:</b>     tddft_tiledMM
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  use TiledM distribution for TDDFT matrix 

</pre>
## Poisson solver options

<pre>
    <b>Key name:</b>     hartree_max_sweeps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    5
    <b>Max value:</b>    100
    <b>Default:</b>      10
    <b>Description:</b>  Maximum number of hartree iterations to perform per scf step. 

    <b>Key name:</b>     hartree_min_sweeps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    5
    <b>Default:</b>      5
    <b>Description:</b>  Minimum number of hartree iterations to perform per scf step. 

    <b>Key name:</b>     hartree_rms_ratio
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1000.000000
    <b>Max value:</b>    unlimited
    <b>Default:</b>      100000.000000
    <b>Description:</b>  Ratio between target RMS for get_vh and RMS total potential. 

    <b>Key name:</b>     poisson_coarse_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.400000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.800000
    <b>Description:</b>  Time step to use in the poisson multigrid solver on the coarse 
                  levels. 

    <b>Key name:</b>     poisson_coarsest_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    10
    <b>Max value:</b>    100
    <b>Default:</b>      25
    <b>Description:</b>  Number of smoothing steps to use on the coarsest level in the 
                  hartree multigrid solver. 

    <b>Key name:</b>     poisson_finest_time_step
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    0.400000
    <b>Max value:</b>    1.000000
    <b>Default:</b>      1.000000
    <b>Description:</b>  Time step to use in the poisson multigrid solver on the finest 
                  level. 

    <b>Key name:</b>     poisson_mg_levels
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -1
    <b>Max value:</b>    6
    <b>Default:</b>      -1
    <b>Description:</b>  Number of multigrid levels to use in the hartree multigrid solver. 
                  -1 (the default) selects it automatically. 

    <b>Key name:</b>     poisson_mucycles
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    4
    <b>Default:</b>      3
    <b>Description:</b>  Number of mu (also known as W) cycles to use in the hartree 
                  multigrid solver. 

    <b>Key name:</b>     poisson_post_smoothing
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    6
    <b>Default:</b>      1
    <b>Description:</b>  Number of global hartree grid post-smoothing steps to perform 
                  after a multigrid iteration. 

    <b>Key name:</b>     poisson_pre_smoothing
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    6
    <b>Default:</b>      2
    <b>Description:</b>  Number of global hartree grid pre-smoothing steps to perform 
                  before a multigrid iteration. 

    <b>Key name:</b>     poisson_solver
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "pfft"
    <b>Allowed:</b>      "pfft" "multigrid" 
    <b>Description:</b>  Solver for the Hartree potential: pfft (FFT based, the default) or 
                  multigrid. 

</pre>
## Output options

<pre>
    <b>Key name:</b>     charge_analysis_period
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    500
    <b>Default:</b>      10
    <b>Description:</b>  How often (in SCF steps) to perform and write out the charge 
                  analysis. 0 turns it off. 

    <b>Key name:</b>     write_eigvals_period
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    100
    <b>Default:</b>      5
    <b>Description:</b>  How often to output eigenvalues in units of scf steps. 

    <b>Key name:</b>     write_orbital_overlaps
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If true the orbital overlap matrix from successive MD steps is 
                  written. 

    <b>Key name:</b>     write_pdos
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag to write partial density of states. 

    <b>Key name:</b>     write_pseudopotential_plots
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag to indicate whether or not to write pseudopotential plots. 

</pre>
## Testing options

<pre>
    <b>Key name:</b>     test_bond_length
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    20.000000
    <b>Default:</b>      nan
    <b>Description:</b>  Expected dimer bond length for testing. 

    <b>Key name:</b>     test_bond_length_tolerance
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000e-04
    <b>Max value:</b>    0.100000
    <b>Default:</b>      1.000000e-03
    <b>Description:</b>  Test bond length tolerance. 

    <b>Key name:</b>     test_energy
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -1000000000.000000
    <b>Max value:</b>    1000000000.000000
    <b>Default:</b>      nan
    <b>Description:</b>  Expected final energy for testing. 

    <b>Key name:</b>     test_energy_tolerance
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1.000000e-08
    <b>Max value:</b>    1.000000e-04
    <b>Default:</b>      1.000000e-07
    <b>Description:</b>  Test final energy tolerance. 

    <b>Key name:</b>     test_steps
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    1000
    <b>Default:</b>      0
    <b>Description:</b>  Expected number of scf steps for testing. 

    <b>Key name:</b>     test_steps_tolerance
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    10
    <b>Default:</b>      1
    <b>Description:</b>  Test scf steps tolerance. 

</pre>
## Miscellaneous options

<pre>
    <b>Key name:</b>     E_POINTS
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    2147483647
    <b>Default:</b>      201
    <b>Description:</b>  number of E points for ldos and sts calculation 

    <b>Key name:</b>     Emax
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -100.000000
    <b>Max value:</b>    100.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  Upper end (eV, relative to the Fermi level) of the energy window 
                  for the projected density of states and the LDOS and STS output 
                  (see Emin). 

    <b>Key name:</b>     Emin
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -100.000000
    <b>Max value:</b>    100.000000
    <b>Default:</b>      -6.000000
    <b>Description:</b>  Lower end (eV, relative to the Fermi level) of the energy window 
                  for the projected density of states and the LDOS and STS output. 
                  E_POINTS sets the number of points. 

    <b>Key name:</b>     ExxCholMax
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    64
    <b>Default:</b>      8
    <b>Description:</b>  Maximum number of Cholesky vectors for the exact exchange 
                  integrals, in units of the number of states. 

    <b>Key name:</b>     ExxIntCholosky
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  if set true, Exx integrals are Cholesky factorized to 3-index 

    <b>Key name:</b>     adaptive_convergence
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Parameters that control initial SCF convergence are adaptively 
                  modified. Affected parameters include density mixing and 
                  preconditioning and electron temperature. 

    <b>Key name:</b>     alt_laplacian
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  Flag indicating whether or not to use alternate laplacian weights 
                  for some operators. 

    <b>Key name:</b>     boundary_condition_type
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Periodic"
    <b>Allowed:</b>      "Periodic" 
    <b>Description:</b>  Boundary condition type Only periodic is currently implemented. 

    <b>Key name:</b>     charge_analysis
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "Voronoi"
    <b>Allowed:</b>      "Voronoi" "None" 
    <b>Description:</b>  Type of charge analysis to use. Only Voronoi deformation density 
                  is currently available. 

    <b>Key name:</b>     cube_pot
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  if set true, total potential is printed out in cube format 

    <b>Key name:</b>     cube_rho
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  if set true, charge density is printed out in cube format 

    <b>Key name:</b>     cube_states_list
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  List of states to write in cube format. 

    <b>Key name:</b>     cube_vh
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  if set true, hartree potential is printed out in cube format 

    <b>Key name:</b>     dftd3_version
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    2
    <b>Max value:</b>    6
    <b>Default:</b>      3
    <b>Description:</b>  Variant of Grimme's correction used with vdw_corr DFT-D3: 2 
                  DFT-D2, 3 DFT-D3 with zero damping, 4 DFT-D3 with Becke-Johnson 
                  damping, 5 and 6 the modified zero and Becke-Johnson damping of 
                  Sherrill and coworkers (zerom, bjm). 

    <b>Key name:</b>     dipole_correction
    <b>Required:</b>     no
    <b>Key type:</b>     integer array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "0 0 0 "
    <b>Description:</b>  Dipole correction: 1 1 1 applies it in all directions (isolated 
                  molecules); the default 0 0 0 applies none. Other combinations are 
                  not implemented. 

    <b>Key name:</b>     dipole_moment
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Turns on calculation of dipole moment for the entire cell. 

    <b>Key name:</b>     ecutrho
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  ecut for rho in unit of Ry. 

    <b>Key name:</b>     ecutwfc
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    10000.000000
    <b>Default:</b>      0.000000e+00
    <b>Description:</b>  ecut for wavefunctions in unit of Ry. 

    <b>Key name:</b>     electric_field
    <b>Required:</b>     no
    <b>Key type:</b>     double array
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "0 0 0 "
    <b>Description:</b>  Components of the electric field in reciprocal lattice direction 
                  and unit of Ha/bohr. 

    <b>Key name:</b>     equal_initial_density
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Specifies whether to set initial up and down density to be equal. 

    <b>Key name:</b>     exx_int_flag
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  If set true, calculate the exact exchange integrals. 

    <b>Key name:</b>     fast_density
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Use a faster but less accurate method to generate the charge 
                  density from the electronic wavefunctions. As the cutoff 
                  (grid-density) increases this method improves in accuracy. This 
                  option should be set to false if you receive warnings about 
                  negative charge densities after interpolation. 

    <b>Key name:</b>     freeze_occupied
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag indicating whether or not to freeze the density and occupied 
                  orbitals after a restart. 

    <b>Key name:</b>     gw_residual_convergence_criterion
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    1.000000e-14
    <b>Max value:</b>    4.000000e-04
    <b>Default:</b>      1.000000e-06
    <b>Description:</b>  The max value of the residual for unoccupied orbitals when 
                  performing a GW calculation. 

    <b>Key name:</b>     gw_residual_fraction
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    1.000000
    <b>Default:</b>      0.900000
    <b>Description:</b>  Not used in this version. 

    <b>Key name:</b>     kohn_sham_ke_fft
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Special purpose flag which will force use of an FFT for the 
                  kinetic energy operator. 

    <b>Key name:</b>     kpoints
    <b>Required:</b>     yes
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  Normally kpoints are specified using the kpoint_mesh and 
                  kpoint_is_shift options but one can also enter a list of kpoints 
                  and their weights with this option. If kpoint_mesh is not 
                  specified or this is a bandstructure calculation this is required 
                  otherwise it is optional. 

    <b>Key name:</b>     kpoints_bandstructure
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      ""
    <b>Allowed:</b>      
    <b>Description:</b>  List of kpoints to use in a bandstructure calculation. For more 
                  detailed information look at the github wiki page on kpoint 
                  calculations. 

    <b>Key name:</b>     lcao_use_empty_orbitals
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Some pseudopotentials contain unbound atomic orbitals and this 
                  flag indicates whether or not they should be used for LCAO starts. 

    <b>Key name:</b>     md_steps_offset
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    0
    <b>Default:</b>      0
    <b>Description:</b>  Internal step counter. Not for user input. 

    <b>Key name:</b>     num_wanniers
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    2147483647
    <b>Default:</b>      0
    <b>Description:</b>  Number of Wannier functions for the wannier90 interface. 

    <b>Key name:</b>     rmg2bgw
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  Write wavefunction in G-space to BerkeleyGW WFN file. 

    <b>Key name:</b>     scf_steps_offset
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    0
    <b>Default:</b>      0
    <b>Description:</b>  Internal step counter. Not for user input. 

    <b>Key name:</b>     sqrt_interpolation
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       Yes
    <b>Experimental:</b> No
    <b>Default:</b>      "false"
    <b>Description:</b>  Flag indicating whether or not to use square root technique for 
                  density interpolation. 

    <b>Key name:</b>     total_scf_steps_offset
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0
    <b>Max value:</b>    0
    <b>Default:</b>      0
    <b>Description:</b>  Internal step counter. Not for user input. 

    <b>Key name:</b>     use_cmix
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "true"
    <b>Description:</b>  Use adaptive interpolation can improve energies/forces for some 
                  but not all systems. 

    <b>Key name:</b>     use_cpdgemr2d
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "true"
    <b>Description:</b>  if set to true, we use Cpdgemr2d to change matrix distribution 

    <b>Key name:</b>     use_gpu_fd
    <b>Required:</b>     no
    <b>Key type:</b>     boolean
    <b>Expert:</b>       No
    <b>Experimental:</b> Yes
    <b>Default:</b>      "false"
    <b>Description:</b>  Use gpus for kohn-sham orbital finite differencing. Depending on 
                  the balance of hardware characteristics this can provide a 
                  significant speedup but individual testing is required. 
                  Experimental. 

    <b>Key name:</b>     vxc_diag_nmax
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    10000
    <b>Default:</b>      1
    <b>Description:</b>  Maximum band index for diagonal Vxc matrix elements. 

    <b>Key name:</b>     vxc_diag_nmin
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    1
    <b>Max value:</b>    10000
    <b>Default:</b>      1
    <b>Description:</b>  Minimum band index for diagonal Vxc matrix elements. 

    <b>Key name:</b>     wannier90_scdm
    <b>Required:</b>     no
    <b>Key type:</b>     integer
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    -2147483647
    <b>Max value:</b>    2
    <b>Default:</b>      0
    <b>Description:</b>  SCDM method for the trial Wannier functions: 0 isolated, 1 
                  Gaussian, 2 erfc. 

    <b>Key name:</b>     wannier90_scdm_sigma
    <b>Required:</b>     no
    <b>Key type:</b>     double
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Min value:</b>    0.000000e+00
    <b>Max value:</b>    unlimited
    <b>Default:</b>      1.000000
    <b>Description:</b>  Width of the SCDM energy window (Gaussian or erfc filter of the 
                  bands) for the wannier90 interface. 

    <b>Key name:</b>     z_average_output_mode
    <b>Required:</b>     no
    <b>Key type:</b>     string
    <b>Expert:</b>       No
    <b>Experimental:</b> No
    <b>Default:</b>      "None"
    <b>Allowed:</b>      "wave functions" "potential and charge density" "None" 
    <b>Description:</b>  Write averages over the xy planes along z: None, the potential and 
                  charge density, or the wave functions. 

</pre>
