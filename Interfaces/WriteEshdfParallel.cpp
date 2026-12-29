/*
 *
 * Copyright 2026 The RMG Project Developers. See the COPYRIGHT file
 * at the top-level directory of this distribution or in the current
 * directory.
 *
 * This file is part of RMG.
 * RMG is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * any later version.
 *
 * RMG is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA  02111-1307, USA
*/

// Writes the QMCPACK (ES-HDF) file from the orbitals in memory, with every MPI
// rank taking part. The legacy path in WriteEshdf.cpp has rank 0 read back one
// serial file per orbital, which needs a full uncompressed copy of all orbitals
// on disk and runs on a single process.
//
// Rank 0 writes the metadata and creates every psi_g and density_g dataset with
// contiguous, early-allocated storage. The file offsets of those datasets are
// broadcast and each rank then writes the coefficients of the orbitals it owns
// directly at those offsets. The data are the same as in the legacy file: the
// same FFT, normalization and G-vector order.

#include "WriteEshdf.h"
#include "FftContainer.h"
#include "HdfHelpers.h"
#include <sstream>
#include <fcntl.h>
#include <unistd.h>
#include <sys/stat.h>
#include <typeinfo>

#include "const.h"
#include "RmgTimer.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "rmg_error.h"
#include "transition.h"
#include "Kpoint.h"

using namespace hdfHelper;

template bool WriteQmcpackRestartParallel(std::string&, Kpoint<double> **);
template bool WriteQmcpackRestartParallel(std::string&, Kpoint<std::complex<double>> **);

namespace {

int wrapped(int i, int size)
{
    if (i < size/2) return i;
    return i - size;
}

// Creates a contiguous dataset with storage allocated now, so its file offset is known
// before any data are written.
haddr_t CreateRawDataset(const std::string& name, hid_t loc, hsize_t rows, hsize_t cols)
{
    hsize_t dims[2] = {rows, cols};
    hid_t dspace = H5Screate_simple(2, dims, NULL);
    hid_t dcpl = H5Pcreate(H5P_DATASET_CREATE);
    H5Pset_layout(dcpl, H5D_CONTIGUOUS);
    H5Pset_alloc_time(dcpl, H5D_ALLOC_TIME_EARLY);
    H5Pset_fill_time(dcpl, H5D_FILL_TIME_NEVER);
    hid_t dset = H5Dcreate2(loc, name.c_str(), H5T_NATIVE_DOUBLE, dspace, H5P_DEFAULT, dcpl, H5P_DEFAULT);
    haddr_t offset = H5Dget_offset(dset);
    H5Dclose(dset);
    H5Pclose(dcpl);
    H5Sclose(dspace);
    if(offset == HADDR_UNDEF) rmg::error("WriteQmcpackRestartParallel: no file offset for dataset.");
    return offset;
}

void WriteAt(int fd, const double *buf, size_t count, off_t offset)
{
    const char *p = (const char *)buf;
    size_t left = count * sizeof(double);
    while(left > 0)
    {
        ssize_t n = pwrite(fd, p, left, offset);
        if(n <= 0) rmg::error("WriteQmcpackRestartParallel: error writing the QMCPACK file.");
        p += n;
        left -= n;
        offset += n;
    }
}

// Gathers a grid distributed over pct.grid_comm onto rank root of that communicator
// as a full C-ordered array. factor is 2 for complex data and 1 for real data.
void GatherFullGrid(const double *local, double *full, int factor, int root,
                    const std::vector<int>& dist, int nx, int ny, int nz)
{
    int npes = pct.grid_npes;
    std::vector<int> counts(npes), displs(npes);
    int total = 0;
    for(int pe=0;pe < npes;pe++)
    {
        const int *d = &dist[6*pe];
        counts[pe] = d[3]*d[4]*d[5]*factor;
        displs[pe] = total;
        total += counts[pe];
    }
    int me;
    MPI_Comm_rank(pct.grid_comm, &me);
    std::vector<double> packed;
    if(me == root) packed.resize(total);
    MPI_Gatherv(local, counts[me], MPI_DOUBLE, packed.data(), counts.data(), displs.data(),
                MPI_DOUBLE, root, pct.grid_comm);
    if(me != root) return;

    for(int pe=0;pe < npes;pe++)
    {
        const int *d = &dist[6*pe];
        const double *src = &packed[displs[pe]];
        for(int ix=0;ix < d[3];ix++)
            for(int iy=0;iy < d[4];iy++)
                for(int iz=0;iz < d[5];iz++)
                {
                    size_t g = (size_t)(iz + d[2]) + (size_t)(iy + d[1])*nz + (size_t)(ix + d[0])*ny*nz;
                    size_t l = (size_t)iz + (size_t)iy*d[5] + (size_t)ix*d[4]*d[5];
                    for(int c=0;c < factor;c++) full[g*factor + c] = src[l*factor + c];
                }
    }
}

// Offsets and sizes of every rank's piece of the grid with refinement ratio.
std::vector<int> GridDistribution(rmg::grid *G, int ratio)
{
    int mine[6] = {G->get_PX_OFFSET(ratio), G->get_PY_OFFSET(ratio), G->get_PZ_OFFSET(ratio),
                   G->get_PX0_GRID(ratio), G->get_PY0_GRID(ratio), G->get_PZ0_GRID(ratio)};
    std::vector<int> dist(6*pct.grid_npes);
    MPI_Allgather(mine, 6, MPI_INT, dist.data(), 6, MPI_INT, pct.grid_comm);
    return dist;
}

}  // namespace


// The parallel writer covers collinear runs of a single image without coalescing or the
// AFM symmetry shortcut. Everything else uses the legacy writer.
bool QmcpackParallelWriterUsable(void)
{
    if(!ct.qmcpack_restart_parallel) return false;
    if(ct.noncoll || ct.AFM) return false;
    if(ct.coalesce_states && (pct.coalesce_factor > 1)) return false;
    if(pct.images > 1) return false;
    return true;
}


// Returns false when the parallel writer does not apply; the caller then uses the legacy path.
template <typename KpointType>
bool WriteQmcpackRestartParallel(std::string& name, Kpoint<KpointType> **Kptr)
{
    if(!QmcpackParallelWriterUsable()) return false;

    RmgTimer RT0("5-QMCPACK: parallel write");
    double time0 = my_crtc();

    rmg::grid *G = Kptr[0]->G;
    const int factor = (typeid(KpointType) == typeid(std::complex<double>)) ? 2 : 1;
    const int nspin = ct.nspin;
    const int nk = ct.num_kpts;
    const int ns_all = ct.num_states;
    const int ns = (ct.qmcpack_restart_states > 0) ? std::min(ct.qmcpack_restart_states, ns_all) : ns_all;
    const int nx = G->get_NX_GRID(1), ny = G->get_NY_GRID(1), nz = G->get_NZ_GRID(1);
    const int ratio = G->default_FG_RATIO;
    const int fnx = G->get_NX_GRID(ratio), fny = G->get_NY_GRID(ratio), fnz = G->get_NZ_GRID(ratio);

    int img_rank, kpsub_rank;
    MPI_Comm_rank(pct.img_comm, &img_rank);
    MPI_Comm_rank(pct.kpsub_comm, &kpsub_rank);

    for(int ik=0;ik < ct.num_kpts_pe;ik++)
        if(Kptr[ik]->nstates != ns_all)
            rmg::error("WriteQmcpackRestartParallel: number of states differs between k-points.");

    // Eigenvalues and occupations of every (spin, k-point, state), filled in by rank 0 of each grid group.
    size_t neig = (size_t)nspin*nk*ns_all;
    std::vector<double> eigs(neig, 0.0), occs(neig, 0.0);
    if(pct.gridpe == 0)
    {
        for(int ik=0;ik < ct.num_kpts_pe;ik++)
            for(int is=0;is < ns_all;is++)
            {
                size_t i = ((size_t)pct.spinpe*nk + pct.kstart + ik)*ns_all + is;
                eigs[i] = Kptr[ik]->Kstates[is].eig[0];
                occs[i] = Kptr[ik]->Kstates[is].occupation[0];
            }
    }
    MPI_Allreduce(MPI_IN_PLACE, eigs.data(), (int)neig, MPI_DOUBLE, MPI_SUM, pct.img_comm);
    MPI_Allreduce(MPI_IN_PLACE, occs.data(), (int)neig, MPI_DOUBLE, MPI_SUM, pct.img_comm);

    const size_t ng = (size_t)nx*ny*nz;
    const size_t nfine = (size_t)fnx*fny*fnz;

    // Rank 0 writes the metadata and lays out the datasets.
    // psi_offsets[(spin*nk + k)*ns + state], then one density_g offset per spin.
    std::vector<long long> offsets((size_t)nspin*nk*ns + nspin, 0);
    std::string ofname = name + ".h5";
    if(img_rank == 0)
    {
        eshdfFile outFile(ofname);
        outFile.writeBoilerPlate("rmg");
        outFile.writeSupercell();
        outFile.writeAtoms();
        hid_t electrons_group = makeHDFGroup("electrons", outFile.handle());

        hid_t density_group = makeHDFGroup("density", electrons_group);
        std::vector<int> fgvec;
        fgvec.reserve(3*nfine);
        for (int ix = 0; ix < fnx; ix++)
            for (int iy = 0; iy < fny; iy++)
                for (int iz = 0; iz < fnz; iz++) {
                    fgvec.push_back(wrapped(ix,fnx));
                    fgvec.push_back(wrapped(iy,fny));
                    fgvec.push_back(wrapped(iz,fnz));
                }
        hsize_t fdims[]={static_cast<hsize_t>(nfine),3};
        writeNumsToHDF("gvectors", fgvec, density_group, 2, fdims);
        writeNumsToHDF("number_of_gvectors", (int)nfine, density_group);
        std::vector<int> mesh{fnx, fny, fnz};
        writeNumsToHDF("mesh", mesh, density_group);
        for(int ispin=0;ispin < nspin;ispin++)
        {
            hid_t sg = makeHDFGroup("spin_" + std::to_string(ispin), density_group);
            offsets[(size_t)nspin*nk*ns + ispin] = (long long)CreateRawDataset("density_g", sg, nfine, 2);
            H5Gclose(sg);
        }
        H5Gclose(density_group);

        writeNumsToHDF("number_of_kpoints", nk, electrons_group);
        writeNumsToHDF("number_of_spins", nspin, electrons_group);

        double avgNup = 0.0, avgNdn = 0.0;
        for(int ik=0;ik < nk;ik++)
        {
            hid_t kpt_group = makeHDFGroup("kpoint_" + std::to_string(ik), electrons_group);
            std::vector<double> kvector{ct.kp[ik].kpt[0], ct.kp[ik].kpt[1], ct.kp[ik].kpt[2]};
            writeNumsToHDF("reduced_k", kvector, kpt_group);
            double weight = ct.kp[ik].kweight;
            if(nspin == 1) weight *= 2;
            writeNumsToHDF("weight", weight, kpt_group);
            if(ik == 0)
            {
                std::vector<int> gvectors;
                gvectors.reserve(3*ng);
                for (int ix = 0; ix < nx; ix++)
                    for (int iy = 0; iy < ny; iy++)
                        for (int iz = 0; iz < nz; iz++) {
                            gvectors.push_back(wrapped(ix,nx));
                            gvectors.push_back(wrapped(iy,ny));
                            gvectors.push_back(wrapped(iz,nz));
                        }
                hsize_t dims[]={static_cast<hsize_t>(ng),3};
                writeNumsToHDF("gvectors", gvectors, kpt_group, 2, dims);
                writeNumsToHDF("number_of_gvectors", (int)ng, kpt_group);
            }

            double nel[2] = {0.0, 0.0};
            for(int ispin=0;ispin < nspin;ispin++)
            {
                hid_t spin_group = makeHDFGroup("spin_" + std::to_string(ispin), kpt_group);
                std::vector<double> ev(ns), oc(ns);
                for(int is=0;is < ns_all;is++)
                {
                    size_t i = ((size_t)ispin*nk + ik)*ns_all + is;
                    if(is < ns) { ev[is] = eigs[i]; oc[is] = occs[i]; }
                    nel[ispin] += occs[i];
                }
                for(int is=0;is < ns;is++)
                {
                    hid_t state_group = makeHDFGroup("state_" + std::to_string(is), spin_group);
                    offsets[((size_t)ispin*nk + ik)*ns + is] = (long long)CreateRawDataset("psi_g", state_group, ng, 2);
                    H5Gclose(state_group);
                }
                writeNumsToHDF("number_of_states", ns, spin_group);
                writeNumsToHDF("eigenvalues", ev, spin_group);
                writeNumsToHDF("occupations", oc, spin_group);
                H5Gclose(spin_group);
            }
            if(nspin == 1)
            {
                nel[0] *= 0.5;
                nel[1] = nel[0];
            }
            avgNup += nel[0] / static_cast<double>(nk);
            avgNdn += nel[1] / static_cast<double>(nk);
            H5Gclose(kpt_group);
        }
        std::vector<int> nels = QmcpackElectronCounts(avgNup, avgNdn);
        writeNumsToHDF("number_of_electrons", nels, electrons_group);
        std::vector<double> avg{avgNup, avgNdn};
        writeNumsToHDF("average_number_of_electrons", avg, electrons_group);
        writeNumsToHDF("has_spinors", 0, electrons_group);
        H5Gclose(electrons_group);
        // outFile closes the file here, before any rank writes data into it.
    }
    MPI_Bcast(offsets.data(), (int)offsets.size(), MPI_LONG_LONG, 0, pct.img_comm);
    MPI_Barrier(pct.img_comm);

    int fd = open(ofname.c_str(), O_WRONLY);
    if(fd < 0) rmg::error("WriteQmcpackRestartParallel: cannot open the QMCPACK file for writing.");

    std::vector<double> out(2*ng);

    // Orbitals: the states of each k-point are dealt out in turn to the ranks of the grid group.
    {
        std::vector<int> dist = GridDistribution(G, 1);
        fftContainer cont(nx, ny, nz);
        std::vector<double> full;
        const double fixnorm = sqrt(Rmg_L.get_omega()) / static_cast<double>(cont.fullSize);
        int npes = pct.grid_npes;
        for(int ik=0;ik < ct.num_kpts_pe;ik++)
        {
            int kglob = pct.kstart + ik;
            for(int first=0;first < ns;first += npes)
            {
                int mine = -1;
                for(int is=first;is < std::min(first+npes, ns);is++)
                {
                    int root = is - first;
                    if(root == pct.gridpe)
                    {
                        mine = is;
                        full.resize((size_t)cont.fullSize*factor);
                    }
                    GatherFullGrid((double *)Kptr[ik]->Kstates[is].psi, full.data(), factor, root, dist, nx, ny, nz);
                }
                if(mine < 0) continue;

                for(int i=0;i < cont.fullSize;i++)
                {
                    cont.rspace[i][0] = full[(size_t)i*factor];
                    cont.rspace[i][1] = (factor == 2) ? full[(size_t)i*factor + 1] : 0.0;
                }
                cont.executeFFT();
                cont.fixKsNorm(fixnorm);

                for(size_t ig=0;ig < ng;ig++)
                {
                    out[2*ig]   = cont.kspace[ig][0];
                    out[2*ig+1] = cont.kspace[ig][1];
                }

                off_t off = (off_t)offsets[((size_t)pct.spinpe*nk + kglob)*ns + mine];
                WriteAt(fd, out.data(), 2*ng, off);
            }
        }
    }

    // Charge density of each spin, from the grid group that holds the first k-points.
    if(kpsub_rank == 0)
    {
        std::vector<int> dist = GridDistribution(G, ratio);
        std::vector<double> full;
        if(pct.gridpe == 0) full.resize(nfine);
        GatherFullGrid(Kptr[0]->rho->up.data(), full.data(), 1, 0, dist, fnx, fny, fnz);
        if(pct.gridpe == 0)
        {
            fftContainer rcont(fnx, fny, fnz);
            for(int i=0;i < rcont.fullSize;i++)
            {
                rcont.rspace[i][0] = full[i];
                rcont.rspace[i][1] = 0.0;
            }
            rcont.executeFFT();
            rcont.fixKsNorm(1.0 / static_cast<double>(rcont.fullSize));
            std::vector<double> rho_g(2*nfine);
            for(size_t i=0;i < nfine;i++)
            {
                rho_g[2*i]   = rcont.kspace[i][0];
                rho_g[2*i+1] = rcont.kspace[i][1];
            }
            WriteAt(fd, rho_g.data(), 2*nfine, (off_t)offsets[(size_t)nspin*nk*ns + pct.spinpe]);
        }
    }

    if(fsync(fd) != 0 || close(fd) != 0)
        rmg::error("WriteQmcpackRestartParallel: error closing the QMCPACK file.");

    MPI_Barrier(pct.img_comm);

    double size_gb = ((double)nspin*nk*ns*ng*2 + (double)nspin*nfine*2) * sizeof(double) / 1.0e9;
    rmg::printlog("\nWrote QMCPACK file %s in parallel: %d states per k-point and spin, %zu G-vectors, %.2f GB, %.1f s\n",
                  ofname.c_str(), ns, ng, size_gb, my_crtc() - time0);
    return true;
}
