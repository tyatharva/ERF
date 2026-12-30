/**
 * \file ERF_InitFromCustomBinary.cpp
 *
 * Initialization from a custom binary file (erf.init_type = CustomBinary), the format
 * ReadCustomBinaryIC reads: an atmosphere on a regular grid of projected x, y and one height
 * per level, with density, velocities, theta, qv, qc and qr.  erftools writes these from ERA5
 * and GFS data; the lateral-forcing data are files of the same format.
 */

#include <ERF.H>
#include <ERF_Constants.H>
#include <ERF_Utils.H>
#include <ERF_CustomBinaryFiles.H>
#include <ERF_HydrometeorNumbers.H>
#include <ERF_ColumnBands.H>
#include <ERF_EOS.H>
#include <AMReX_MultiFabUtil.H>

#include <tuple>

using namespace amrex;

/**
 * Give every column the same base state, a function of height alone: theta and qv averaged over
 * the level at fixed heights (a column holds its lowest values below its own ground), and the
 * pressure of that air, integrated down from the mean pressure at the top.  The base state of
 * each column's own data would leave the horizontal gradient of p - p0 without the large-scale
 * pressure gradient the data have.
 *
 * @param[in]     rho,theta,qv the balanced state
 * @param[in]     z_cc         heights of the cell centers
 * @param[in]     geom         geometry of the level
 * @param[in,out] r0,th0,qv0   base state; still to be balanced on the mesh from its lowest cell
 */
static void
base_state_of_height (const MultiFab& rho, const MultiFab& theta, const MultiFab& qv,
                      const MultiFab& z_cc, const Geometry& geom,
                      MultiFab& r0, MultiFab& th0, MultiFab& qv0)
{
    const BoxArray& ba = rho.boxArray();
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(column_bands(ba).size() == 1,
        "erf.custom_binary.height_base needs grids that span the height of the domain");

    constexpr int nr = 1000;
    const Real z_bot = geom.ProbLo(2);
    const Real dzr   = (z_cc.max(0) - z_bot) / Real(nr-1);

    // Each column at the heights z_bot + m dzr: theta, qv and ln(p)
    BoxList bl_r;
    for (int n = 0; n < ba.size(); ++n) {
        Box b = ba[n];
        b.setRange(2, 0, nr);
        bl_r.push_back(b);
    }
    MultiFab prof(BoxArray(std::move(bl_r)), rho.DistributionMap(), 3, 0);
    for (MFIter mfi(prof); mfi.isValid(); ++mfi) {
        const int klo = ba[mfi.index()].smallEnd(2);
        const int khi = ba[mfi.index()].bigEnd(2);
        const Array4<Real      >& pr = prof.array(mfi);
        const Array4<Real const>& r  = rho.const_array(mfi);
        const Array4<Real const>& th = theta.const_array(mfi);
        const Array4<Real const>& q  = qv.const_array(mfi);
        const Array4<Real const>& z  = z_cc.const_array(mfi);
        ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE (int i, int j, int m) noexcept
        {
            const Real zr = z_bot + Real(m)*dzr;
            int k = klo;
            while (k < khi-1 && z(i,j,k+1) < zr) { ++k; }
            const Real w = amrex::Clamp((zr - z(i,j,k)) / (z(i,j,k+1) - z(i,j,k)), Real(0), Real(1));
            pr(i,j,m,0) = (one-w)*th(i,j,k) + w*th(i,j,k+1);
            pr(i,j,m,1) = (one-w)*q (i,j,k) + w*q (i,j,k+1);
            pr(i,j,m,2) = (one-w)*std::log(getPgivenRTh(r(i,j,k  )*th(i,j,k  ), q(i,j,k  )))
                        +      w *std::log(getPgivenRTh(r(i,j,k+1)*th(i,j,k+1), q(i,j,k+1)));
        });
    }
    Box dom_r = geom.Domain();
    dom_r.setRange(2, 0, nr);
    const auto sum = sumToLine(prof, 0, 3, dom_r, 2);
    const double ncol = static_cast<double>(dom_r.length(0)) * dom_r.length(1);

    // d(Exner)/dz = -g / (Cp theta (1 + Rv/Rd qv) / (1 + qv)), downward from the top
    Vector<Real> tab_h(3*nr);
    auto thr = [&] (int m) {
        const double t = tab_h[m], q = tab_h[nr+m];
        return t * (1. + double(RvoRd)*q) / (1. + q);
    };
    for (int m = 0; m < nr; ++m) {
        tab_h[m]    = static_cast<Real>(sum[3*m  ] / ncol);
        tab_h[nr+m] = static_cast<Real>(sum[3*m+1] / ncol);
    }
    double pi = std::pow(std::exp(sum[3*(nr-1)+2]/ncol) / double(p_0), double(RdoCp));
    tab_h[3*nr-1] = static_cast<Real>(pi);
    for (int m = nr-2; m >= 0; --m) {
        pi += double(CONST_GRAV) * dzr / (double(Cp_d) * 0.5 * (thr(m) + thr(m+1)));
        tab_h[2*nr+m] = static_cast<Real>(pi);
    }
    Print() << "Base state of height alone: pressure at z = " << z_bot << " m "
            << double(p_0)*std::pow(pi, double(Cp_d/R_d)) << " Pa" << std::endl;

    Gpu::DeviceVector<Real> tab_d(3*nr);
    Gpu::copy(Gpu::hostToDevice, tab_h.begin(), tab_h.end(), tab_d.begin());
    const Real* tab = tab_d.data();
    for (MFIter mfi(r0, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
        const Array4<Real      >& r = r0.array(mfi);
        const Array4<Real      >& t = th0.array(mfi);
        const Array4<Real      >& q = qv0.array(mfi);
        const Array4<Real const>& z = z_cc.const_array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real s = (z(i,j,k) - z_bot) / dzr;
            const int  m = amrex::Clamp(static_cast<int>(s), 0, nr-2);
            const Real w = s - Real(m);
            t(i,j,k) = (one-w)*tab[m]      + w*tab[m+1];
            q(i,j,k) = (one-w)*tab[nr+m]   + w*tab[nr+m+1];
            const Real p = p_0 * std::pow((one-w)*tab[2*nr+m] + w*tab[2*nr+m+1], Cp_d/R_d);
            r(i,j,k) = getRhogivenThetaPress(t(i,j,k), p, RdoCp, q(i,j,k));
        });
    }
    Gpu::streamSynchronize();
}

/**
 * Initialize the state and the base state of level lev from the file named by
 * erf.custom_binary.init_file.
 *
 * Level 0 is read from the file.  The fields are interpolated to the cell centers and faces of
 * the mesh, at their physical heights, by FillFromCustomBinaryFile, the routine that also
 * interpolates the lateral-forcing data.  Each column is then put in discrete hydrostatic
 * balance from its lowest cell, holding theta and the moisture, as for a wrfinput file.  The
 * base state is that column with qv as its only water, balanced the same way, so that it
 * varies in the horizontal as the data do; or, with erf.custom_binary.height_base, one profile
 * for all columns, which keeps the data's pressure gradient in that of p - p0.
 *
 * The latitude and longitude of each column are kept in lat_m and lon_m, with the Coriolis
 * factors in sinPhi_m and cosPhi_m, as the wrfinput and met_em readers keep them, so that
 * variable Coriolis, the hurricane tracker and the outputs located by latitude and longitude
 * use them.
 *
 * A finer level made at the start of the run takes its base state from the coarser level and
 * its state by interpolation from it, as a level made by a regrid does; Interp2DArrays gives it
 * the latitude and longitude.
 *
 * @param[in] lev          level to initialize
 * @param[in] elapsed_time time of the level, for the interpolation from the coarser level
 */
void
ERF::init_from_custom_binary (int lev, double elapsed_time)
{
    auto& lev_new = vars_new[lev];

    if (lev > 0) {
        rebuild_base_state_from_coarse(lev);
        (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
        FillCoarsePatch(lev, elapsed_time);
        return;
    }

    // The file, under erf.custom_binary.init_file or one of its former names
    std::string fname;
    ParmParse pp_cb("erf.custom_binary");
    ParmParse pp("erf");
    int n_names = pp_cb.query("init_file", fname);
    for (const char* old_name : {"custom_binary_file", "hindcast_IC_filename"}) {
        if (pp.contains(old_name)) {
            n_names++;
            pp.query(old_name, fname);
            Print() << "WARNING: erf." << old_name << " is deprecated; please replace it by "
                    << "erf.custom_binary.init_file" << std::endl;
        }
    }
    if (n_names > 1) {
        Abort("erf.custom_binary.init_file is given more than once, under its former names too");
    }
    if (fname.empty()) {
        Abort("erf.init_type = CustomBinary needs erf.custom_binary.init_file, the file to read the initial state from");
    }
    Print() << "Initializing level " << lev << " from the custom binary file " << fname << std::endl;

    // The forcing takes the first file of each folder as the data at the start of the run, so,
    //    where the names give times (ERF_CustomBinaryFiles.H), it must be at the initial state's
    double t_init = 0.0;
    if (custom_binary_files::time_from_name(fname, t_init)) {
        const double interval = solverChoice.custom_binary_data_interval_in_hrs;
        for (const auto& [on, folder, key] : {
                 std::tuple<bool, std::string, std::string>{solverChoice.custom_binary_lateral_forcing,
                     solverChoice.custom_binary_boundary_data_dir, "erf.custom_binary.boundary_data_dir"},
                 std::tuple<bool, std::string, std::string>{solverChoice.custom_binary_surface_forcing,
                     solverChoice.custom_binary_surface_data_dir, "erf.custom_binary.surface_data_dir"}})
        {
            if (!on) { continue; }
            const std::string first = custom_binary_files::list_files(folder, interval, key).front();
            double t_first = 0.0;
            if (custom_binary_files::time_from_name(first, t_first) && std::abs(t_first - t_init) > 1.e-6) {
                Abort(key + ": its first file, " + first + ", is " + std::to_string(t_first - t_init) +
                      " hours from the initial state, " + fname + "; the forcing takes it as the data at the "
                      "start of the run");
            }
        }
    }

    const BoxArray&            ba = lev_new[Vars::cons].boxArray();
    const DistributionMapping& dm = lev_new[Vars::cons].DistributionMap();

    MultiFab latlon(ba, dm, 2, lev_new[Vars::cons].nGrowVect());
    FillFromCustomBinaryFile(lev, fname, z_phys_nd[lev],
                             lev_new[Vars::cons], lev_new[Vars::xvel], lev_new[Vars::yvel],
                             lev_new[Vars::zvel], latlon);

    if (solverChoice.custom_binary_hydrometeor_numbers) {
        const auto mi = solverChoice.moisture_indices;
        for (MFIter mfi(lev_new[Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            const Array4<Real>& cons_arr = lev_new[Vars::cons].array(mfi);
            ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                hydrometeor_numbers_from_mass(i, j, k, cons_arr, mi);
            });
        }
    }

    // **************************************************************************
    // The latitude and longitude of each column, and the Coriolis factors.  ba2d holds the
    // footprint of each grid of ba, in the same order, so each 2-D box takes its values from
    // the lowest cell of its own grid (they are the same at every height).
    // **************************************************************************
    IntVect ngv = lev_new[Vars::cons].nGrowVect(); ngv[2] = 0;
    lat_m[lev]    = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    lon_m[lev]    = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    sinPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    cosPhi_m[lev] = std::make_unique<MultiFab>(ba2d[lev], dm, 1, ngv);
    for (MFIter mfi(*lat_m[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& gbx = mfi.growntilebox();
        const int  k0  = ba[mfi.index()].smallEnd(2);
        const Array4<Real const>& ll_arr  = latlon.const_array(mfi);
        const Array4<Real      >& lat_arr = lat_m[lev]->array(mfi);
        const Array4<Real      >& lon_arr = lon_m[lev]->array(mfi);
        const Array4<Real      >& sin_arr = sinPhi_m[lev]->array(mfi);
        const Array4<Real      >& cos_arr = cosPhi_m[lev]->array(mfi);
        ParallelFor(gbx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            lat_arr(i,j,0) = ll_arr(i,j,k0,0);
            lon_arr(i,j,0) = ll_arr(i,j,k0,1);
            const Real lat_rad = ll_arr(i,j,k0,0) * (PI/Real(180.));
            sin_arr(i,j,0) = std::sin(lat_rad);
            cos_arr(i,j,0) = std::cos(lat_rad);
        });
    }

    // **************************************************************************
    // Put the state in hydrostatic balance, holding theta and the moisture
    // **************************************************************************
    const int qv_comp = solverChoice.moisture_indices.qv;

    MultiFab rho(lev_new[Vars::cons], make_alias, Rho_comp, 1);

    MultiFab rho_read(ba, dm, 1, 0);
    MultiFab::Copy(rho_read, rho, 0, 0, 1, 0);

    MultiFab theta(ba, dm, 1, 0);
    MultiFab::Copy(theta, lev_new[Vars::cons], RhoTheta_comp, 0, 1, 0);
    MultiFab::Divide(theta, rho, 0, 0, 1, 0);

    MultiFab qv(ba, dm, 1, 0);
    MultiFab qt(ba, dm, 1, 0);
    qv.setVal(zero);
    qt.setVal(zero);
    if (qv_comp >= 0) {
        MultiFab::Copy(qv, lev_new[Vars::cons], qv_comp, 0, 1, 0);
        MultiFab::Divide(qv, rho, 0, 0, 1, 0);
        int n_qstate_into_total = micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size();
        make_qt(lev_new[Vars::cons], qt, n_qstate_into_total);
    }

    const bool maintain_Th = true;
    rebalance_columns(rho, theta, qv, qt, z_phys_nd[lev].get(), geom[lev], maintain_Th);

    // The other conserved quantities keep their mixing ratios
    const int ncomp = lev_new[Vars::cons].nComp();
    for (MFIter mfi(lev_new[Vars::cons], TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.tilebox();
        const Array4<Real      >& cons_arr = lev_new[Vars::cons].array(mfi);
        const Array4<Real const>& rold_arr = rho_read.const_array(mfi);
        ParallelFor(bx, ncomp, [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
        {
            if (n != Rho_comp) {
                cons_arr(i,j,k,n) *= cons_arr(i,j,k,Rho_comp) / rold_arr(i,j,k);
            }
        });
    }

    // **************************************************************************
    // The base state: the same columns with qv as the only water, or one profile for all of them
    // (erf.custom_binary.height_base), balanced the same way
    // **************************************************************************
    MultiFab r_hse (base_state[lev], make_alias, BaseState::r0_comp , 1);
    MultiFab th_hse(base_state[lev], make_alias, BaseState::th0_comp, 1);
    MultiFab qv_hse(base_state[lev], make_alias, BaseState::qv0_comp, 1);

    MultiFab::Copy(r_hse , rho  , 0, 0, 1, 0);
    MultiFab::Copy(th_hse, theta, 0, 0, 1, 0);
    MultiFab::Copy(qv_hse, qv   , 0, 0, 1, 0);
    if (solverChoice.custom_binary_height_base) {
        base_state_of_height(rho, theta, qv, *z_phys_cc[lev], geom[lev], r_hse, th_hse, qv_hse);
    }

    rebalance_columns(r_hse, th_hse, qv_hse, qv_hse, z_phys_nd[lev].get(), geom[lev], maintain_Th);

    recompute_p_pi_hse(base_state[lev], solverChoice.rdOcp);

    base_state[lev].FillBoundary(geom[lev].periodicity());
    (*physbcs_base[lev])(base_state[lev],0,base_state[lev].nComp(),base_state[lev].nGrowVect());
}

#ifdef ERF_USE_NETCDF
namespace {
/**
 * Copy one component of src, over the box of dest, into dest on every rank.  dest has the
 * index type of src.
 */
void
copy_to_plane (const MultiFab& src, int scomp, FArrayBox& dest)
{
    MultiFab plane(BoxArray(dest.box()), DistributionMapping(Vector<int>({0})), 1, 0);
    plane.ParallelCopy(src, scomp, 0, 1);

    const Long npts = dest.box().numPts();
    Gpu::PinnedVector<Real> buf(npts, zero);
    for (MFIter mfi(plane); mfi.isValid(); ++mfi) {   // rank 0 only
        Gpu::copy(Gpu::deviceToHost, plane[mfi].dataPtr(), plane[mfi].dataPtr() + npts, buf.begin());
    }
    ParallelDescriptor::Bcast(buf.data(), npts, 0);
    Gpu::copy(Gpu::hostToDevice, buf.begin(), buf.end(), dest.dataPtr());
}
}

/**
 * Fill the lateral boundary planes of the real-data boundary conditions from the custom binary
 * files in erf.custom_binary.boundary_data_dir (erf.init_type = CustomBinary with
 * erf.use_real_bcs = true).  The planes hold u, v, theta and qv, as those of a met_em file do
 * (see init_from_metgrid), and with erf.use_wrf_bdy_density the density, in hydrostatic
 * balance as the initial state is (see init_from_custom_binary); fill_from_realbdy imposes them at the boundary, and the relaxation
 * zone, where erf.real_width > 0, relaxes toward them.
 *
 * The first file holds the data at the start of the run.
 */
void
ERF::fill_bdy_data_from_custom_binary ()
{
    const int lev = 0;

    if (geom[lev].isPeriodic(0) || geom[lev].isPeriodic(1)) {
        Error("Cannot set periodic lateral boundary conditions when reading in real boundary values");
    }

    const std::vector<std::string> files =
        custom_binary_files::list_files(solverChoice.custom_binary_boundary_data_dir,
                                        solverChoice.custom_binary_data_interval_in_hrs,
                                        "erf.custom_binary.boundary_data_dir");
    const int ntimes = static_cast<int>(files.size());
    if (ntimes < 2) {
        Abort("erf.use_real_bcs with erf.init_type = CustomBinary needs at least two files in "
              "erf.custom_binary.boundary_data_dir");
    }

    bdy_time_interval = solverChoice.custom_binary_data_interval_in_hrs * 3600.0;
    start_bdy_time    = start_time;
    final_bdy_time    = start_time + (ntimes-1) * bdy_time_interval;

    // The planes span the specified cell even where there is no relaxation zone
    const int width = std::max(real_width, 1);
    const Box domain = geom[lev].Domain();
    Box xlo = domain; xlo.setBig  (0, domain.smallEnd(0) + width - 1);
    Box xhi = domain; xhi.setSmall(0, domain.bigEnd(0)   - width + 1);
    Box ylo = domain; ylo.setBig  (1, domain.smallEnd(1) + width - 1);
    Box yhi = domain; yhi.setSmall(1, domain.bigEnd(1)   - width + 1);

    const BoxArray&            ba = vars_new[lev][Vars::cons].boxArray();
    const DistributionMapping& dm = vars_new[lev][Vars::cons].DistributionMap();
    const IntVect              ng = vars_new[lev][Vars::cons].nGrowVect();

    MultiFab cons(ba, dm, vars_new[lev][Vars::cons].nComp(), ng);
    MultiFab xvel(convert(ba, IntVect(1,0,0)), dm, 1, ng);
    MultiFab yvel(convert(ba, IntVect(0,1,0)), dm, 1, ng);
    MultiFab zvel(convert(ba, IntVect(0,0,1)), dm, 1, ng);
    MultiFab latlon(ba, dm, 2, ng);
    MultiFab prim(ba, dm, 2, 0);   // theta and qv
    MultiFab dens(ba, dm, 1, 0);
    MultiFab qt  (ba, dm, 1, 0);
    const bool with_density = solverChoice.use_wrf_bdy_density;

    const int qv_comp = solverChoice.moisture_indices.qv;

    Vector<Vector<FArrayBox>>* planes[4] = {&bdy_data_xlo, &bdy_data_xhi, &bdy_data_ylo, &bdy_data_yhi};
    const Box                  boxes [4] = {xlo, xhi, ylo, yhi};
    for (auto* p : planes) { p->clear(); p->resize(ntimes); }

    for (int itime = 0; itime < ntimes; ++itime)
    {
        FillFromCustomBinaryFile(lev, files[itime], z_phys_nd[lev], cons, xvel, yvel, zvel, latlon);

        prim.setVal(zero);
        MultiFab::Copy(prim, cons, RhoTheta_comp, 0, 1, 0);
        MultiFab::Divide(prim, cons, Rho_comp, 0, 1, 0);
        if (qv_comp >= 0) {
            MultiFab::Copy(prim, cons, qv_comp, 1, 1, 0);
            MultiFab::Divide(prim, cons, Rho_comp, 1, 1, 0);
        }

        if (with_density) {
            MultiFab theta(prim, make_alias, 0, 1);
            MultiFab qv   (prim, make_alias, 1, 1);
            MultiFab::Copy(dens, cons, Rho_comp, 0, 1, 0);
            qt.setVal(zero);
            if (qv_comp >= 0) {
                make_qt(cons, qt, micro->Get_Qstate_Moist_Size() - micro->Get_Qstate_Moist_NumConc_Size());
            }
            rebalance_columns(dens, theta, qv, qt, z_phys_nd[lev].get(), geom[lev], true);
        }

        for (int n = 0; n < 4; ++n) {
            Vector<FArrayBox>& p = (*planes[n])[itime];
            p.resize(with_density ? static_cast<int>(RealBdyVars::NumTypes)
                                  : static_cast<int>(MetGridBdyVars::NumTypes));
            // A staggered plane holds the faces of its cells, the domain boundary's included
            p[MetGridBdyVars::U ].resize(convert(boxes[n], IntVect(1,0,0)), 1, The_Pinned_Arena());
            p[MetGridBdyVars::V ].resize(convert(boxes[n], IntVect(0,1,0)), 1, The_Pinned_Arena());
            p[MetGridBdyVars::T ].resize(boxes[n], 1, The_Pinned_Arena());
            p[MetGridBdyVars::QV].resize(boxes[n], 1, The_Pinned_Arena());
            copy_to_plane(xvel, 0, p[MetGridBdyVars::U ]);
            copy_to_plane(yvel, 0, p[MetGridBdyVars::V ]);
            copy_to_plane(prim, 0, p[MetGridBdyVars::T ]);
            copy_to_plane(prim, 1, p[MetGridBdyVars::QV]);
            if (with_density) {
                p[RealBdyVars::R].resize(boxes[n], 1, The_Pinned_Arena());
                copy_to_plane(dens, 0, p[RealBdyVars::R]);
            }
        }
    }

    Print() << "Real boundary conditions from " << ntimes << " custom binary files, one every "
            << bdy_time_interval << " s; relaxation zone " << real_width << " cells" << std::endl;
}
#endif
