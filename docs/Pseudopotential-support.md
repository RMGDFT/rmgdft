# Internal pseudo potentials
RMG is normally built with internal pseudo potential support enabled which provides three sets of pseudo potentials compiled into the executable file. These are the [GBRV 1.5](https://www.physics.rutgers.edu/gbrv/) ultrasoft pseudo potentials, the [PseudoDojo](http://www.pseudo-dojo.org/) ONCV stringent pseudo potentials and the [SG15](http://www.quantum-simulation.org/potentials/sg15_oncv/) pseudo potentials generated using the [ONCVPP](http://www.mat-simresearch.com/) code. The SG15 variants are the default and are suitable for a wide range of problems. No additional action is required in order to use the SG15 potentials. Most of the SG15 potentials do not use core corrections and are compatible with hybrid XC functionals. The PseudDojo potentials do use core corrections and are incompatible with hybrid functionals. They may selected by adding the following line to your input file.<BR><BR>
`internal_pseudo_type="sg15"`<BR><BR>
`internal_pseudo_type="nc_standard"`<BR><BR>
`internal_pseudo_type="nc_accuracy"`<BR><BR>

 The GBRV potentials are softer than the SG15 or PseudoDojo potentials but are not suitable for use with hybrid functionals and not all features work with them They may be selected by adding the following line to your input file.<BR><BR>
`internal_pseudo_type="ultrasoft"`<BR><BR>

RMG also has support for using internally generated all-electron pseudopotentials using the method described here [All-Electron Plane-Wave Electronic Structure Calculations](https://pubs.acs.org/doi/full/10.1021/acs.jctc.2c01191) by F. Gygi. This option is experimental and is intended to be used by experts/developers for pseudopotential verification. Unless you fall into that category you should not select this option which can be specified with.<BR><BR>
`internal_pseudo_type="all_electron"`<BR><BR>  

# External pseudo potentials
Some types of calculations may require pseudo potentials with specific features not provided by any of the internal potentials. These include most spin-orbit calculations and some [pseudopotentials](https://pseudopotentiallibrary.org/) with many-body corrections. These may be specified in the input file and RMG currently supports both the [UPF v2.0.1](http://www.quantum-espresso.org/pseudopotentials/unified-pseudopotential-format) and the [XML format](http://www.quantum-simulation.org/schemas/species.xsd).

# Semi-local pseudo potentials
As of version 4.1.0 RMG supports a semi-local pseudo potential implementation. Semi-local is useful for certain specific types of calculations but is normally slower than a fully non-local implementation. If an input pseudopotential contains the necessary information to generate the a semi-local representation it can be enabled in RMG using by setting the input flag use_bessel_projectors="true".

# Gaussian effective core potentials (ccECP)
RMG can directly read the correlation consistent effective core potentials (ccECPs) from the [pseudopotential library](https://pseudopotentiallibrary.org/) in NWChem format. Files with a `.nwchem` or `.ecp` extension are treated as gaussian ECPs. For example<BR><BR>
`pseudopotential = "C C.ccECP.nwchem O O.ccECP.nwchem"`<BR><BR>
ccECPs for 74 elements are also built into RMG, in which case no files are needed. They may be selected by adding one of the following lines to your input file.<BR><BR>
`internal_pseudo_type="ccecp"`<BR><BR>
`internal_pseudo_type="ccecp_soft"`<BR><BR>
The second uses the lower cutoff ccECP-soft versions for Cr, Mn, Fe, Co, Ni, Cu and Zn and is otherwise identical to the first. It is the better choice for most calculations that include those elements. The smallest core is used for Hg (60 electrons), In (28), Sr (28) and Tl (60) since there is more than one version for them. Other versions may be used by specifying a file for that element. The reference for each ccECP is printed in the log file and should be cited.

These potentials are parametrized with gaussians so the local potential, the non-local projectors and the quantities needed for the stress are evaluated in closed form instead of being read from a radial table. The semi-local operator is converted to separable form by diagonalizing the exact kernel for the wavefunction cutoff being used, so `use_bessel_projectors` is not required and has no effect on these species. The accuracy is controlled by `ecp_projector_tolerance`. Smaller values produce more projectors.

The files do not contain atomic orbitals. RMG generates them, and the initial density, from a self consistent pseudo atom calculation using the PBE or LDA functional. They are not associated with a specific functional either, so set `exchange_correlation_type` if you want something other than the default of PBE.

If the file includes spin-orbit terms they are used when `spinorbit="true"` and ignored otherwise. Species without these terms are treated as scalar relativistic. A notice is printed in the log file in both cases. The number of projectors can be large for heavy elements, particularly with spin-orbit, so check the memory requirements. Many of the 3d transition metal ccECPs require very high cutoffs. The ccECP-soft variants are usually a better choice for those.
