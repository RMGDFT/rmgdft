#pragma once

#ifndef RMG_TYPEDEFS_H
#define RMG_TYPEDEFS_H 1

#include "params.h"

#ifdef __cplusplus
    #include <complex>
    #include <boost/multi_array.hpp>
    typedef std::complex<double> DoubleC;
    typedef boost::multi_array<int, 1> int_1d_array;
    typedef boost::multi_array<int, 2> int_2d_array;
    typedef boost::multi_array<int, 3> int_3d_array;
    typedef boost::multi_array<int, 4> int_4d_array;
    typedef boost::multi_array<float, 1> float_1d_array;
    typedef boost::multi_array<float, 2> float_2d_array;
    typedef boost::multi_array<float, 3> float_3d_array;
    typedef boost::multi_array<float, 4> float_4d_array;
    typedef boost::multi_array<double, 1> double_1d_array;
    typedef boost::multi_array<double, 2> double_2d_array;
    typedef boost::multi_array<double, 3> double_3d_array;
    typedef boost::multi_array<double, 4> double_4d_array;
    typedef boost::multi_array<std::complex<double>, 1> doubleC_1d_array;
    typedef boost::multi_array<std::complex<double>, 2> doubleC_2d_array;
    typedef boost::multi_array<std::complex<double>, 3> doubleC_3d_array;
    typedef boost::multi_array<std::complex<double>, 4> doubleC_4d_array;
#else
    #include <complex.h>
    typedef complex double   DoubleC;
#endif
#include <type_traits>

// 1. Primary template: handles scalar types (float, double, etc.)
template <typename T>
struct get_scalar {
    using type = T;
};

// 2. Partial specialization: handles std::complex types
template <typename T>
struct get_scalar<std::complex<T>> {
    using type = T;
};

// 3. Helper alias (Optional but recommended for modern C++)
template <typename T>
using get_scalar_t = typename get_scalar<T>::type;

// --- Usage ---
//using TypeA = get_scalar_t<float>;                // Result: float
//using TypeB = get_scalar_t<std::complex<float>>;  // Result: float


/*Structure for storing PDB information
 * Each ion should have it*/
typedef struct
{

/* 1 -  6  Record name*/
char record_name[7];

/* 7 - 11 Atom serial number*/
int serial_num;

/*13 - 16  Atom name*/
char name[5];

/* 17 Alternate location indicator.*/
char altLoc[2];

/* 18 - 20 Residue name*/
char resName[4];

/* 22 Chain identifier*/
char chainID[2];

/* 23 - 26 Residue sequence number*/
int resSeq;

/* 27 Code for insertion of residues*/
char iCode[2];

/* 55 - 60 Occupancy*/
double occupancy;

/* 61 - 66 Temperature factor*/
double tempFactor;

/* 77 - 78  Element symbol, right-justified. */
char element[3];

/*79 - 80  Charge on the atom.*/
char charge[3];

} PDB_INFO;



/* Ion structure */
#include "ION.h"

/* structure for TF ions (simple solvent model) */
typedef struct
{

    /* Actual Physical coordinates at current time step */
    double crds[3];


    /* Actual crystal coordinates at current time step */
    double xtal[3];

    /* q and alpha parameters for gaussian representing charge density and ions of TF molecules
     * Both are gaussians: q * pow( (alpha/PI), 1.5) * exp (-1.0*alpha*r*r) 
     * Gaussians representing ions should be sharper than for charge density
     * For water good starting point is: 
     * O q=7.05  alpha=0.75 for electrons and q0=6.0 alpha0= 1.5 for ions
     * H q=0.475 alpha=0.80 for electrons and q0=1.0 alpha0= 1.6 for ions */
    double q;
    
    /* alpha parameter for gaussian representing charge density*/
    /* q * pow( (alpha/PI), 1.5) * exp (-1.0*alpha*r*r) */
    double alpha;
    
    /* q parameter for gaussian representing ions*/
    /* q * pow( (alpha/PI), 1.5) * exp (-1.0*alpha*r*r) */
    double q0;
    
    /* alpha parameter for gaussian representing charge density*/
    /* q * pow( (alpha/PI), 1.5) * exp (-1.0*alpha*r*r) */
    double alpha0;
} TF_ION;

typedef struct {int species; int ip; int l; int m; int proj_index;} PROJ_INFO;

#if HIP_ENABLED
#ifndef hipDeviceScheduleAuto
    #define hipDeviceScheduleAuto 0x0
#endif
    #include <hip/hip_runtime.h>
    #define gpuError_t hipError_t
    #define gpuStream_t hipStream_t
    #define gpublasStatus_t hipblasStatus_t
    #define gpuMemcpyKind hipMemcpyKind
    #define gpuMemcpyHostToHost hipMemcpyHostToHost
    #define gpuMemcpyHostToDevice hipMemcpyHostToDevice
    #define gpuMemcpyDeviceToHost hipMemcpyDeviceToHost
    #define gpuMemcpyDeviceToDevice hipMemcpyDeviceToDevice
    #define gpuMemcpyDefault hipMemcpyDefault
    #define gpuStreamDefault hipStreamDefault
    #define gpuStreamNonBlocking hipStreamNonBlocking
    #define gpuDeviceScheduleSpin hipDeviceScheduleSpin
    #define gpuDeviceScheduleAuto hipDeviceScheduleAuto
    #define gpuHostRegisterDefault hipHostRegisterDefault
    #define gpuHostRegisterPortable hipHostRegisterPortable 
    #define gpuHostRegisterMapped hipHostRegisterMapped
    #define gpuMemcpy2DAsync hipMemcpy2DAsync
    #define gpuMemset hipMemset
    #define gpuMemsetAsync hipMemsetAsync
    #define gpuDeviceSynchronize hipDeviceSynchronize
    #define gpuStreamCreate hipStreamCreate
    #define gpuStreamDestroy hipStreamDestroy
    #define gpuMalloc hipMalloc
    #define gpuSuccess hipSuccess
    #define gpuErrorNotReady hipErrorNotReady
    #define gpuGetLastError hipGetLastError
    #define gpuGetErrorString hipGetErrorString
    #define gpuStreamQuery hipStreamQuery
    #define gpuMemGetInfo hipMemGetInfo

#elif CUDA_ENABLED
    #define gpuError_t cudaError_t
    #define gpuStream_t cudaStream_t
    #define gpublasStatus_t cublasStatus_t
    #define gpuMemcpyKind cudaMemcpyKind
    #define gpuMemcpyHostToHost cudaMemcpyHostToHost
    #define gpuMemcpyHostToDevice cudaMemcpyHostToDevice
    #define gpuMemcpyDeviceToHost cudaMemcpyDeviceToHost
    #define gpuMemcpyDeviceToDevice cudaMemcpyDeviceToDevice
    #define gpuMemcpyDefault cudaMemcpyDefault
    #define gpuStreamDefault cudaStreamDefault
    #define gpuStreamNonBlocking cudaStreamNonBlocking
    #define gpuDeviceScheduleSpin cudaDeviceScheduleSpin
    #define gpuDeviceScheduleAuto cudaDeviceScheduleAuto
    #define gpuHostRegisterDefault cudaHostRegisterDefault
    #define gpuHostRegisterPortable cudaHostRegisterPortable 
    #define gpuHostRegisterMapped cudaHostRegisterMapped
    #define gpuMemcpy2DAsync cudaMemcpy2DAsync
    #define gpuMemset cudaMemset
    #define gpuMemsetAsync cudaMemsetAsync
    #define gpuDeviceSynchronize cudaDeviceSynchronize
    #define gpuStreamCreate cudaStreamCreate
    #define gpuStreamDestroy cudaStreamDestroy
    #define gpuMalloc cudaMalloc
    #define gpuSuccess cudaSuccess
    #define gpuErrorNotReady cudaErrorNotReady
    #define gpuGetLastError cudaGetLastError
    #define gpuGetErrorString cudaGetErrorString
    #define gpuStreamQuery cudaStreamQuery
    #define gpuMemGetInfo cudaMemGetInfo

#elif SYCL_ENABLED
    #define gpuError_t int
    #define gpuMemcpyHostToDevice 0
    #define gpuMemcpyDeviceToHost 1
    #define gpuMemcpyDefault 2
    #define gpuMemcpyDeviceToDevice 3
    #define gpuMemcpyHostToHost 4
    #define gpuSuccess 0
#endif

#endif

