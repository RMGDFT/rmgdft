/*************************** SVN Revision Information **************************
 **    $Id$    **
******************************************************************************/
 
/****f* QMD-MGDFT/mgrid_solv.c *****
 * NAME
 *   Ab initio real space code with multigrid acceleration
 *   Quantum molecular dynamics package.
 *   Version: 2.1.5
 * COPYRIGHT
 *   Copyright (C) 1995  Emil Briggs
 *   Copyright (C) 1998  Emil Briggs, Charles Brabec, Mark Wensell, 
 *                       Dan Sullivan, Chris Rapcewicz, Jerzy Bernholc
 *   Copyright (C) 2001  Emil Briggs, Wenchang Lu,
 *                       Marco Buongiorno Nardelli,Charles Brabec, 
 *                       Mark Wensell,Dan Sullivan, Chris Rapcewicz,
 *                       Jerzy Bernholc
 * FUNCTION
 *   void mgrid_solv(double *v_mat, double *f_mat, double *Work, 
 *                   int dimx, int dimy, int dimz,
 *                   double gridhx, double gridhy, double gridhz,
 *                   int level, int *nb_ids, int max_levels, int *pre_cyc,
 *                   int *post_cyc, int mu_cyc, double step)
 *	solves the Poisson equation: del^2 v = f for v. 
 *      This routine is called recursively for each level of multi-grid.
 * INPUTS
 *   f_mat[(xdim+2)*(dimy+2)*(dimz+2)]: the charge density (or residual) data
 *   work: workspace, dimensioned at least as large as the above matricies
 *   dimx,dimy,dimz:  size of the data arrays
 *   gridhx:  grid spacing for the x plane
 *   gridhy:  grid spacing for the y plane
 *   gridhz:  grid spacing for the z plane
 *   level:   indicates current level of multigrid
 *   nb_ids:  PE neighbor list
 *   max_levels:  maximum multigrid level
 *   pre_cyc: 
 *   post_cyc: number of post-smoothing
 *   mu_cyc:   number of iteration on the same level
 *   step:  time step
 * OUTPUT
 *   v_mat[(xdim+2)*(dimy+2)*(dimz+2)]: array to contain the solution
 * PARENTS
 *   get_vh.c mg_eig_state.c
 * CHILDREN
 *   trade_images.c solv_pois.c eval_residual.c mg_restrict.c mg_prolong.c solv_pois.c
 * SOURCE
 */


#include <stdio.h>

#include "negf_prototypes.h"
#include "common_prototypes.h"
#include "main.h"
#include "init_var.h"
#include "LCR.h"
#include "twoParts.h"
#include "rmg_mgrid.h"
#include "packfuncs.h"


void mgrid_solv_negf(double * v_mat, double * f_mat, double * work,
                int dimx, int dimy, int dimz,
                double gridhx, double gridhy, double gridhz,
                int level, int *nb_ids, int max_levels, int *pre_cyc,
                 int *post_cyc, int mu_cyc, double step, double k,
                 int gxsize, int gysize, int gzsize,
                 int gxoffset, int gyoffset, int gzoffset,
                 int pxdim, int pydim, int pzdim)
{
    int i;
    int cycl;
    int size, idx;
    double scale;
    int ione = 1;
    int dx2, dy2, dz2, siz2;
    int ixoff, iyoff, izoff;
    double *resid, *newf, *newv, *newwork;
    // Note for Wenchang. Is this done on the wavefunction grid or the charge density grid?
    // If charge density replace the 1 with appropriate grid density
    //Mgrid MG(&Rmg_L, Rmg_T);
    rmg::mgrid MG(&Rmg_L, Rmg_T, Rmg_G, 1, ct.max_zvalence);

    int ncycl;


/* precalc some boundaries */
    size = (dimx + 2) * (dimy + 2) * (dimz + 2);
    resid = work + 2 * size;

    /*   my_malloc_init( resid, size, double ); */

    scale = 2.0 / (gridhx * gridhx * get_xside() * get_xside());
    scale = scale + (2.0 / (gridhy * gridhy * get_yside() * get_yside()));
    scale = scale + (2.0 / (gridhz * gridhz * get_zside() * get_zside()));
    scale = 1.0 / scale;



    Rmg_T->trade_images(f_mat, dimx, dimy, dimz, FULL_TRADE);

    for (idx = 0; idx < size; idx++)
    {

        /*   Lu Wenchang 
           v_mat[idx] = - scale * f_mat[idx];
         */

        v_mat[idx] = 0.0;
    }                           /* end for */


/*
 * solve on this grid level 
 */

/*  Lu Wenchang */
    if (level == max_levels)
    {
        ncycl = pre_cyc[level] + post_cyc[level];
    }
    else
    {
        ncycl = pre_cyc[level];
    }                           /* end if */

    for (cycl = 0; cycl < ncycl; cycl++)
    {
  		
	/* solve once */
        MG.solv_pois (v_mat, f_mat, work, dimx, dimy, dimz, gridhx, gridhy, gridhz, step, k, NULL);

        rmg::pack_stop(v_mat, work, dimx, dimy, dimz);
         
        confine (work, dimx, dimy, dimz, potentialCompass, level);

        rmg::pack_ptos(v_mat, work, dimx, dimy, dimz);

        /* trade boundary info */
        Rmg_T->trade_images(v_mat, dimx, dimy, dimz, FULL_TRADE);
    }



/*
 * on coarsest grid, we are finished
 */

    if (level == max_levels)
    {

        return;

    }                           /* end if */


/* evaluate residual */
    MG.eval_residual(v_mat, f_mat, work, dimx, dimy, dimz, gridhx, gridhy, gridhz, resid, 0.0, NULL);

    rmg::pack_stop(resid, work, dimx, dimy, dimz);

    confine (work, dimx, dimy, dimz, potentialCompass, level);

    rmg::pack_ptos(resid, work, dimx, dimy, dimz);
    
	Rmg_T->trade_images(resid, dimx, dimy, dimz, FULL_TRADE);
	








/* size for next smaller grid */
    dx2 = MG.MG_SIZE (dimx, level, gxsize, gxoffset, pxdim, &ixoff, ct.boundaryflag);
    dy2 = MG.MG_SIZE (dimy, level, gysize, gyoffset, pydim, &iyoff, ct.boundaryflag);
    dz2 = MG.MG_SIZE (dimz, level, gzsize, gzoffset, pzdim, &izoff, ct.boundaryflag);

 
    siz2 = (dx2 + 2) * (dy2 + 2) * (dz2 + 2);

    /* set storage pointers in the current workspace */
    newv = &work[0];
    newf = &work[siz2];
    newwork = &work[2 * siz2];


    for (i = 0; i < mu_cyc; i++)
    {

        MG.mg_restrict2 (resid, newf, dimx, dimy, dimz, dx2, dy2, dz2, ixoff, iyoff, izoff);


        /* call mgrid solver on new level */
        mgrid_solv_negf(newv, newf, newwork, dx2, dy2, dz2, gridhx * 2.0,
                gridhy * 2.0, gridhz * 2.0, level + 1, nb_ids,
                    max_levels, pre_cyc, post_cyc, mu_cyc, step, k,
                    gxsize, gysize, gzsize,
                    gxoffset, gyoffset, gzoffset,
                    pxdim, pydim, pzdim);

        Rmg_T->trade_images(newv, dx2, dy2, dz2, FULL_TRADE);

        MG.mg_prolong2 (resid, newv, dimx, dimy, dimz, dx2, dy2, dz2, ixoff, iyoff, izoff);

        scale = ONE;

        QMD_daxpy(size, scale, resid, ione, v_mat, ione);

        /* re-solve on this grid level */

        Rmg_T->trade_images(v_mat, dimx, dimy, dimz, FULL_TRADE);

        for (cycl = 0; cycl < post_cyc[level]; cycl++)
        {

            /* solve once */
            MG.solv_pois (v_mat, f_mat, work, dimx, dimy, dimz, gridhx, gridhy, gridhz, step, k, NULL);

            rmg::pack_stop(v_mat, work, dimx, dimy, dimz);

            confine (work, dimx, dimy, dimz, potentialCompass, level);

            rmg::pack_ptos(v_mat, work, dimx, dimy, dimz);


            /* trade boundary info */
            Rmg_T->trade_images(v_mat, dimx, dimy, dimz, FULL_TRADE);
        }                       /* end for */

        /* evaluate max residual */
        if (i < (mu_cyc - 1))
        {

            MG.eval_residual(v_mat, f_mat, work, dimx, dimy, dimz, gridhx, gridhy, gridhz, resid, 0.0, NULL);


            Rmg_T->trade_images(resid, dimx, dimy, dimz, FULL_TRADE);

        }                       /* end if */


    }                           /* for mu_cyc */


    /* my_free(resid); */
}

/******/
