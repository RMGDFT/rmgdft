#pragma once
/*
 *
 * Copyright 2025 The RMG Project Developers. See the COPYRIGHT file 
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

#ifndef RMG_ortho_H
#define RMG_ortho_H 1

#include <complex>
#include <omp.h>
#include "const.h"
#include "rmgtypedefs.h"
#include "typedefs.h"
#include "rmg_error.h"
#include "RmgTimer.h"
#include "rmg_gemm.h"
#include "GpuAlloc.h"

#include "Gpufuncs.h"
#include "blas.h"
#include "rmg_reduce.h"
#include "RmgException.h"
#include "blas_driver.h"
 
namespace rmg 
{
    template <typename T> class ortho {
    public:
        ortho(int max_states_in, int pbasis_in);
        ~ortho(void);
        void orthogonalize(int nbase, int notcon, T *psi, bool dostage2);
        void orthogonalize_lowdin(T *psi, int nstates);
        void orthogonalize_scalapack(int nbase, T *psi);

    protected:
        int max_states;
        int pbasis;
        T *psi_d;
    };
}

#endif
