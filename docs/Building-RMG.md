RMG uses [Cmake](http://www.cmake.org) to manage the build process.[Cmake](http://www.cmake.org) is open source software and is available for a wide range of platforms. Building RMG is nearly automatic on most recent Linux distributions as long as the required packages are installed. Building on various cluster and supercomputer platforms often requires some additional work to get the environment properly configured. We will attempt to provide up to date instructions for various platforms at the the [issue tracker](https://github.com/RMGDFT/rmgdft/issues?q=is%3Aopen+is%3Aissue+label%3A%22Build+instructions%22).

### Supported platforms
* Most modern linux distributions on X86_64 hardware platforms.
* Power PC platforms.
* Cray Systems.
* Microsoft windows using the Windows Subsystem for Linux layer.

### Minimum prerequisites
* Cmake v3.17 or newer.
* Hardware platform with a 64 bit architecture.
* C++ compiler that supports the C++20 standard.
* Boost libraries. Versions 1.61 and higher.
* Blas libraries.
* Message passing (MPI) library that supports MPI_THREAD_SERIALIZED.

### Optional packages
* Cuda GPU computing libraries version 9.0 or higher.
* ROCM/HIP computing libraries version 5.4 or higher.
* Openbabel chemistry toolbox.
* PLplot scientific plotting package.

### Build instructions
Obtain the code from the RMG git [repository](https://github.com/RMGDFT/rmgdft)
If you have git installed on your local machine use <BR><BR>
`git clone https://github.com/RMGDFT/rmgdft.git`<BR><BR>
this will download the most recent code (not necessarily the most stable code).<BR><BR>
Alternatively you can download a tar or zip archive of a tagged release from [releases](https://github.com/RMGDFT/rmgdft/releases)
After downloading/unpacking the code or cloning it cd into the top level directory and execute the following instructions from the command line.<BR><BR>
`mkdir build`<BR>
`cd build`<BR>
`cmake ..`<BR><BR>
If you are trying to build a CUDA enabled version of RMG change the last line to<BR><BR>
`cmake -DRMG_CUDA_ENABLED=1 ..`<BR><BR>
If you are trying to build a ROCM/HIP enabled version of RMG change the last line to<BR><BR>
`cmake -DRMG_HIP_ENABLED=1 ..`<BR><BR>
If cmake completes without errors you can now try building RMG using <BR>                             
`make -jN rmg-cpu`<BR><BR>
or if you have used -DRMG_CUDA_ENABLED=1 or -DRMG_HIP_ENABLED=1<BR><BR>
`make -jN rmg-gpu`<BR><BR>
where N is the number of CPU cores to use in a parallel build.

### Debug builds
To generate a debug build edit the main CMakeList.txt file in the root directory of the distribution and change<BR><BR>
` set(CMAKE_BUILD_TYPE Release)`<BR>
`#set(CMAKE_BUILD_TYPE Debug)`<BR>
to<BR>
`#set(CMAKE_BUILD_TYPE Release)`<BR>
`set(CMAKE_BUILD_TYPE Debug)`<BR>

### Testing
After you have built the rmg-cpu executable you can run system level tests by executing.<BR>
`make test`<BR>
The test groups can be selected when cmake is run: `-DRMG_TESTS_RMG`, `-DRMG_TESTS_ON` and `-DRMG_TESTS_NEGF` are on by default, and the TDDFT tests (`-DRMG_TESTS_TDDFT=ON`) are off by default because the TDDFT code is still experimental.<BR>
In order to successfully complete all of the tests your machine should have at least 16 GBytes of RAM. The test script will try to use as many CPU cores as your test machine has up to a maximum of 24. On a 24 core Ryzen threadripper it takes around 8 minutes to complete all of the tests.
 
### Troubleshooting
If your platform supports modules you may not have the correct set of modules loaded. Try the command `module avail` to see if your system supports modules and what is available.
If you run into problems you can ask for help at the [issue tracker.](https://github.com/RMGDFT/rmgdft/issues?q=is%3Aopen+is%3Aissue+label%3A%22Build+instructions%22)<BR>

### System specific: Frontier at ORNL
The script `frontier_rocm7.2.sh` in the top level directory builds the GPU versions of RMG with ROCm 7.2, Cray MPICH 9.1 and ELPA on Frontier. It loads the following modules<BR><BR>
`module load PrgEnv-gnu/8.7.0`<BR>
`module load cpe/26.03`<BR>
`module load cray-mpich/9.1.0`<BR>
`module load rocm/7.2.0`<BR>
`module load craype-accel-amd-gfx90a`<BR>
`module load craype-x86-trento`<BR>
`module load boost/1.88.0`<BR>
`module load cray-fftw`<BR>
`module load cray-hdf5-parallel`<BR>
`export MPICH_GPU_SUPPORT_ENABLED=1`<BR><BR>
and runs cmake with<BR><BR>
`cmake -DRMG_HIP_ENABLED=1 -DHIP_PATH=/opt/rocm-7.2.0 -DCRAY_HOST=1 -DUSE_ELPA_LIBS=1 -DRMG_GPU_AWARE_MPI=1 ..`<BR><BR>
With `-DUSE_ELPA_LIBS=1` the location of an ELPA build has to be added to `CMAKE_PREFIX_PATH` (see the script). `frontier_rocm7.2.job` is an example job script.<BR>

### System specific: Aurora at ALCF
The script `install_rmgdft_aurora.sh` in the top level directory builds RMG with oneAPI and SYCL GPU support on Aurora (`bash install_rmgdft_aurora.sh --gpu`, `--cpu` or `--both`).<BR>

### System specific: NERSC machine Perlmutter
As of 07/09/23 the following module and cmake command works on Perlmutter<BR><BR>
`module load cmake`<BR>
`module load cray-fftw`<BR>
`module load cray-hdf5-parallel`<BR>
`cmake -DRMG_CUDA_ENABLED=1 -DCMAKE_Cuda_COMPILER=/opt/nvidia/hpc_sdk/Linux_x86_64/22.5/cuda/11.7/bin/nvcc ..`<BR>
`make -j32 rmg-gpu`