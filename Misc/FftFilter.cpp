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

#include "const.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "RmgException.h"
#include "rmg_sum_all.h"
#include "transition.h"
#include "RmgParallelFft.h"


// On input performs a dft of x which is an array distributed in real space across all node
// using the plane wave structure defined in pwaves. This is then filtered in g-space with
// the coefficients of all plane waves with a cutoff greater than or less than or equal to
// depending on the type of filtering set to zero.
void FftFilter(double *x,   // IN:OUT  Input array in real space. Distributed across all nodes.
               Pw &pwaves,  // IN:     Plane wave structure that corresponds to the reciprocal space grid for x
               Pw &c_pwaves, // IN: Plane wave structure for the coarse grid.
               int filter_type)  // IN: LOW_PASS or HIGH_PASS, defined in const.h
{

  double g2cut = c_pwaves.gcut;
  size_t global_basis = pwaves.global_basis;
  size_t pbasis = pwaves.pbasis;
  size_t size = pbasis;
  std::complex<double> *crho = new std::complex<double>[size];

  for(size_t i = 0;i < pbasis;i++) crho[i] = std::complex<double>(x[i], 0.0);
  pwaves.FftForward(crho, crho);

  if(filter_type == LOW_PASS) {
      for(size_t ig=0;ig < pbasis;ig++) {
          if(pwaves.gmags[ig] >= g2cut) {
              crho[ig] = std::complex<double>(0.0, 0.0);
          }
      }
  }
  else {
      for(size_t ig=0;ig < pbasis;ig++) {
          if((pwaves.gmags[ig] <= g2cut) || (pwaves.gmags[ig] > pwaves.gmax)) {
              crho[ig] = std::complex<double>(0.0, 0.0);
          }
      }
  }

  pwaves.FftInverse(crho, crho);
  for(size_t i = 0;i < pbasis;i++) x[i] = std::real(crho[i])/(double)global_basis;

  delete [] crho;

}

void FftFilter(fgobj<double> &x,
               Pw &pwaves,
               Pw &c_pwaves,
               int filter_type)
{
    FftFilter(x.data(), pwaves, c_pwaves, filter_type);
}

void FftFilter(double *x,       // IN:OUT  Input array in real space. Distributed across all nodes.
               Pw &pwaves,      // IN:     Plane wave structure that corresponds to the reciprocal space grid for x
               Pw &c_pwaves,    // IN: Plane wave structure for the coarse grid.
               double factor)   // IN: frequencies above factor*c_pwaves_gcut are filtered out
{

  double g2cut = factor*c_pwaves.gcut;
  size_t global_basis = pwaves.global_basis;
  size_t pbasis = pwaves.pbasis;
  size_t size = pbasis;
  std::complex<double> *crho = new std::complex<double>[size];

  for(size_t i = 0;i < pbasis;i++) crho[i] = std::complex<double>(x[i], 0.0);
  pwaves.FftForward(crho, crho);

  for(size_t ig=0;ig < pbasis;ig++) {
      if(pwaves.gmags[ig] >= g2cut) {
          crho[ig] = std::complex<double>(0.0, 0.0);
      }
  }

  pwaves.FftInverse(crho, crho);
  for(size_t i = 0;i < pbasis;i++) x[i] = std::real(crho[i])/(double)global_basis;

  delete [] crho;

}


void FftFilter(double *x,      // IN:OUT  Input array in real space. Distributed across all nodes.
               Pw &pwaves,     // IN:     Plane wave structure that corresponds to the reciprocal space grid for x
               double factor)  // IN: frequencies above factor*pwave.gcut are filtered out
{

  double g2cut = factor*pwaves.gcut;
  size_t global_basis = pwaves.global_basis;
  size_t pbasis = pwaves.pbasis;
  size_t size = pbasis;
  std::complex<double> *crho = new std::complex<double>[size];

  for(size_t i = 0;i < pbasis;i++) crho[i] = std::complex<double>(x[i], 0.0);
  pwaves.FftForward(crho, crho);

  for(size_t ig=0;ig < pbasis;ig++) {
      if(pwaves.gmags[ig] >= g2cut) {
          crho[ig] = std::complex<double>(0.0, 0.0);
      }
  }

  pwaves.FftInverse(crho, crho);
  for(size_t i = 0;i < pbasis;i++) x[i] = std::real(crho[i])/(double)global_basis;

  delete [] crho;

}

void FftFilter(std::complex<double> *x, // IN:OUT Input array in real space. Distributed across all nodes.
               Pw &pwaves,              // IN: Plane wave structure for reciprocal space grid
               double factor)           // IN: frequencies above factor*pwave.gcut are filtered out
{
    double g2cut = factor * pwaves.gcut;
    size_t global_basis = pwaves.global_basis;
    size_t pbasis = pwaves.pbasis;

    // Transform in-place directly on x
    pwaves.FftForward(x, x);

    // Zero out frequencies above the cutoff
    for (size_t ig = 0; ig < pbasis; ig++) {
        if (pwaves.gmags[ig] >= g2cut) {
            x[ig] = std::complex<double>(0.0, 0.0);
        }
    }

    // Inverse transform in-place
    pwaves.FftInverse(x, x);

    // Normalize both real and imaginary parts
    double norm = 1.0 / (double)global_basis;
    for (size_t i = 0; i < pbasis; i++) {
        x[i] *= norm;
    }
}

void FftFilter(fgobj<double> &x,
               Pw &pwaves,
               Pw &c_pwaves,
               double factor)
{
    FftFilter(x.data(), pwaves, c_pwaves, factor);
}


// LOW_PASS filter of two real arrays with one complex transform pair: the mask depends only on
// |G|^2, so filtering x + i y gives filter(x) + i filter(y).
void FftFilterPair(double *x,   // IN:OUT  First array in real space. Distributed across all nodes.
                   double *y,   // IN:OUT  Second array in real space.
                   Pw &pwaves,  // IN:     Plane wave structure that corresponds to the reciprocal space grid for x and y
                   Pw &c_pwaves) // IN: Plane wave structure for the coarse grid.
{

  double g2cut = c_pwaves.gcut;
  size_t global_basis = pwaves.global_basis;
  size_t pbasis = pwaves.pbasis;
  std::complex<double> *crho = new std::complex<double>[pbasis];

  for(size_t i = 0;i < pbasis;i++) crho[i] = std::complex<double>(x[i], y[i]);
  pwaves.FftForward(crho, crho);

  for(size_t ig=0;ig < pbasis;ig++) {
      if(pwaves.gmags[ig] >= g2cut) {
          crho[ig] = std::complex<double>(0.0, 0.0);
      }
  }

  pwaves.FftInverse(crho, crho);
  for(size_t i = 0;i < pbasis;i++)
  {
      x[i] = std::real(crho[i])/(double)global_basis;
      y[i] = std::imag(crho[i])/(double)global_basis;
  }

  delete [] crho;

}
