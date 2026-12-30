#include "ERF.H"
#include "ERF_Utils.H"
#include "ERF_HydrometeorNumbers.H"
#include <AMReX_ParReduce.H>

using namespace amrex;

#ifdef ERF_USE_NETCDF
/**
 * Controls on the wall values that fill_from_realbdy leaves behind.  Each is off by default,
 * and none of them depends on which lateral boundary scheme set those values, so that schemes
 * can be compared under the same ones.  The mass controls take their target from the
 * lateral-forcing files of a CustomBinary run (forecast_state_interp).
 */

/**
 * Wall-normal velocity increment, positive into the domain, that would bring the mass of each
 * column next to a lateral wall to that of the target in a time tau.  It does not vary with
 * height.  A corner column has two walls, which share it.
 *
 * @param[in]  geom      geometry of the level
 * @param[in]  cons      conserved state of the model
 * @param[in]  cons_tgt  conserved state of the target, on the same grids
 * @param[in]  detJ      cell volume over the volume of a cell of the uniform mesh
 * @param[in]  tau       time scale [s]
 * @param[out] dvel      the increment, in the cells next to the walls; zero elsewhere
 */
void
compute_wall_flux_correction (const Geometry& geom,
                              const MultiFab& cons,
                              const MultiFab& cons_tgt,
                              const MultiFab& detJ,
                              const Real tau,
                              MultiFab& dvel)
{
    BL_PROFILE("compute_wall_flux_correction()");

    dvel.setVal(zero);

    const auto lo = lbound(geom.Domain());
    const auto hi = ubound(geom.Domain());
    const Real dx = geom.CellSize(0);
    const Real dy = geom.CellSize(1);

    for (MFIter mfi(dvel); mfi.isValid(); ++mfi)
    {
        const Box& bx = mfi.validbox();
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bx.smallEnd(2) == lo.z && bx.bigEnd(2) == hi.z,
            "erf.real_bdy_wall_flux_tau needs grids that span the height of the domain");

        const Array4<const Real>& r  = cons.const_array(mfi);
        const Array4<const Real>& rt = cons_tgt.const_array(mfi);
        const Array4<const Real>& J  = detJ.const_array(mfi);
        const Array4<Real>&       dv = dvel.array(mfi);

        ParallelFor(makeSlab(bx,2,lo.z), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            const bool wx = (i == lo.x) || (i == hi.x);
            const bool wy = (j == lo.y) || (j == hi.y);
            if (!wx && !wy) { return; }

            Real mass = zero, dmass = zero;
            for (int k = lo.z; k <= hi.z; ++k) {
                mass  += J(i,j,k) *  r(i,j,k,Rho_comp);
                dmass += J(i,j,k) * (rt(i,j,k,Rho_comp) - r(i,j,k,Rho_comp));
            }
            const Real share = (wx && wy) ? myhalf : one;
            const Real inc   = share * (wx ? dx : dy) * (dmass / mass) / tau;
            for (int k = lo.z; k <= hi.z; ++k) { dv(i,j,k) = inc; }
        });
    }
    dvel.FillBoundary(geom.periodicity());
}

/**
 * Share of the relaxation to apply in each cell of the zone, with
 * erf.real_bdy_relax_inflow_only: all of it where the wind blows in through the nearest wall at
 * 1 m/s or more, none where it blows out.  What leaves is then not held back, which costs
 * pressure in proportion to the width of the zone over its time.
 *
 * @return nullptr if the option is off: all of the relaxation everywhere
 */
const MultiFab*
ERF::realbdy_inflow_weight (const Vector<MultiFab>& S_data)
{
    if (!solverChoice.real_bdy_relax_inflow_only) { return nullptr; }

    const MultiFab& cons = S_data[IntVars::cons];
    if (real_bdy_inflow_weight.boxArray() != cons.boxArray() || real_bdy_inflow_weight.DistributionMap() != cons.DistributionMap()) {
        real_bdy_inflow_weight.define(cons.boxArray(), cons.DistributionMap(), 1, IntVect(1,1,0));
    }
    const auto lo = lbound(geom[0].Domain());
    const auto hi = ubound(geom[0].Domain());
    const Real w  = static_cast<Real>(real_width);

    for (MFIter mfi(real_bdy_inflow_weight,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Array4<Real>&       a = real_bdy_inflow_weight.array(mfi);
        const Array4<const Real>& r = cons.const_array(mfi);
        const Array4<const Real>& u = S_data[IntVars::xmom].const_array(mfi);
        const Array4<const Real>& v = S_data[IntVars::ymom].const_array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real uc = myhalf*(u(i,j,k)+u(i+1,j,k))/r(i,j,k,Rho_comp);
            const Real vc = myhalf*(v(i,j,k)+v(i,j+1,k))/r(i,j,k,Rho_comp);
            const Real d[4]  = {Real(i-lo.x), Real(hi.x-i), Real(j-lo.y), Real(hi.y-j)};   // cells from the wall
            const Real in[4] = {uc, -uc, vc, -vc};
            Real most = zero, part = zero;
            for (int n = 0; n < 4; ++n) {
                Real ramp = amrex::max(w-myhalf-d[n], Real(0));
                ramp *= ramp;
                most  = amrex::max(most, ramp);
                part  = amrex::max(part, ramp*amrex::Clamp(in[n],Real(0),Real(1)));
            }
            a(i,j,k) = (most > zero) ? part/most : zero;
        });
    }
    real_bdy_inflow_weight.FillBoundary(geom[0].periodicity());
    return &real_bdy_inflow_weight;
}

/**
 * Limit |w| in the four corner columns of the domain to the largest |w| of the eight cells
 * inward of each.  Where two lateral boundary zones meet, w can grow without bound; the cells
 * are ones the boundary conditions specify, so nothing there is a forecast.
 */
void
ERF::realbdy_clamp_corner_w (MultiFab& zvel)
{
    const auto lo = lbound(geom[0].Domain());
    const auto hi = ubound(geom[0].Domain());

    for (MFIter mfi(zvel); mfi.isValid(); ++mfi)
    {
        const Box& vbx = mfi.validbox();
        const Array4<Real>& w = zvel.array(mfi);
        for (int c = 0; c < 4; ++c) {
            const int ic = (c < 2)      ? lo.x : hi.x;
            const int jc = (c % 2 == 0) ? lo.y : hi.y;
            const int si = (c < 2)      ? 1 : -1;
            const int sj = (c % 2 == 0) ? 1 : -1;
            const Box col = vbx & Box(IntVect(ic,jc,vbx.smallEnd(2)), IntVect(ic,jc,vbx.bigEnd(2)), vbx.ixType());
            if (!col.ok()) { continue; }
            ParallelFor(col, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                Real wmax = zero;
                for (int dj = 0; dj <= 2; ++dj) {
                    for (int di = 0; di <= 2; ++di) {
                        if (di != 0 || dj != 0) { wmax = amrex::max(wmax, std::abs(w(i+si*di,j+sj*dj,k))); }
                    }
                }
                w(i,j,k) = amrex::min(amrex::max(w(i,j,k), -wmax), wmax);
            });
        }
    }
}

/**
 * Add the increment of compute_wall_flux_correction to the wall-normal velocities.
 */
void
ERF::realbdy_correct_wall_flux (const MultiFab& cons, MultiFab& xvel, MultiFab& yvel, const IntVect& ng)
{
    MultiFab dvel(cons.boxArray(), cons.DistributionMap(), 1, 1);
    compute_wall_flux_correction(geom[0], cons, forecast_state_interp[0][Vars::cons], *detJ_cc[0],
                                 solverChoice.real_bdy_wall_flux_tau, dvel);

    const auto lo = lbound(geom[0].Domain());
    const auto hi = ubound(geom[0].Domain());

    for (int dir = 0; dir < 2; ++dir)
    {
        MultiFab& vel = (dir == 0) ? xvel : yvel;
        const Box domain = convert(geom[0].Domain(), vel.ixType());
        for (MFIter mfi(vel,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box xlo, xhi, ylo, yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ng), domain, 1, xlo, xhi, ylo, yhi, ng);
            const Array4<Real>&       v  = vel.array(mfi);
            const Array4<const Real>& dv = dvel.const_array(mfi);
            ParallelFor((dir == 0) ? xlo : ylo, (dir == 0) ? xhi : yhi,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                v(i,j,k) += (dir == 0) ? dv(lo.x, amrex::Clamp(j,lo.y,hi.y), k)
                                       : dv(amrex::Clamp(i,lo.x,hi.x), lo.y, k);
            },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                v(i,j,k) -= (dir == 0) ? dv(hi.x, amrex::Clamp(j,lo.y,hi.y), k)
                                       : dv(amrex::Clamp(i,lo.x,hi.x), hi.y, k);
            });
        }
    }
}

/**
 * Hold the change in the mass of the domain to that of the target: add one velocity increment
 * to every lateral outflow face, such that the net flux through the walls removes the excess
 * over the target in a time erf.real_bdy_mass_tau.  Its magnitude is limited to
 * erf.real_bdy_mass_du_max.
 *
 * The excess is counted from that of the first call.  init_from_custom_binary puts the columns
 * in hydrostatic balance, which changes their mass, so the model starts with an excess that is
 * not a drift; removing it would drain the domain through the walls.  A restarted run counts
 * from the restart.
 *
 * Map factors are taken to be one.
 */
void
ERF::realbdy_control_mass (const MultiFab& cons, MultiFab& xvel, MultiFab& yvel,
                           const IntVect& ng, const double time)
{
    const auto lo = lbound(geom[0].Domain());
    const auto hi = ubound(geom[0].Domain());
    const auto dx = geom[0].CellSizeArray();
    const double vol    = double(dx[0]) * double(dx[1]) * double(dx[2]);
    const double area_x = double(dx[1]) * double(dx[2]);
    const double area_y = double(dx[0]) * double(dx[2]);

    auto const& r   = cons.const_arrays();
    auto const& rt  = forecast_state_interp[0][Vars::cons].const_arrays();
    auto const& J   = detJ_cc[0]->const_arrays();
    auto const& axa = ax[0]->const_arrays();
    auto const& aya = ay[0]->const_arrays();
    auto const& u   = xvel.const_arrays();
    auto const& v   = yvel.const_arrays();

    // Mass, mass over that of the target, net outward flux, and density times area of the
    // outflow faces.  The face density is the one the momenta are built with.
    GpuTuple<double,double,double,double> sums =
        ParReduce(TypeList<ReduceOpSum,ReduceOpSum,ReduceOpSum,ReduceOpSum>{},
                  TypeList<double,double,double,double>{}, cons, IntVect(0),
        [=] AMREX_GPU_DEVICE (int b, int i, int j, int k) noexcept -> GpuTuple<double,double,double,double>
        {
            double flux = 0.0, cap = 0.0;
            auto add_face = [&] (Real rho_a, Real rho_b, double area, Real vn) {
                const double ra = 0.5 * (double(rho_a) + double(rho_b)) * area;
                flux += ra * vn;
                if (vn > zero) { cap += ra; }
            };
            const Real rc = r[b](i,j,k,Rho_comp);
            if (i == lo.x) { add_face(rc, r[b](i-1,j,k,Rho_comp), axa[b](i  ,j,k)*area_x, -u[b](i  ,j,k)); }
            if (i == hi.x) { add_face(rc, r[b](i+1,j,k,Rho_comp), axa[b](i+1,j,k)*area_x,  u[b](i+1,j,k)); }
            if (j == lo.y) { add_face(rc, r[b](i,j-1,k,Rho_comp), aya[b](i,j  ,k)*area_y, -v[b](i,j  ,k)); }
            if (j == hi.y) { add_face(rc, r[b](i,j+1,k,Rho_comp), aya[b](i,j+1,k)*area_y,  v[b](i,j+1,k)); }
            const double dvol = vol * J[b](i,j,k);
            return { rc*dvol, (double(rc) - double(rt[b](i,j,k,Rho_comp)))*dvol, flux, cap };
        });

    double s[4] = {amrex::get<0>(sums), amrex::get<1>(sums), amrex::get<2>(sums), amrex::get<3>(sums)};
    ParallelDescriptor::ReduceRealSum(s, 4);

    if (!real_bdy_mass_excess0_set) {
        real_bdy_mass_excess0     = s[1];
        real_bdy_mass_excess0_set = true;
        Print() << "Real bdy mass control: the domain starts " << 100.0*s[1]/s[0]
                << " % heavier than the target; holding it there" << std::endl;
    }
    const double excess = s[1] - real_bdy_mass_excess0;

    if (s[3] <= 0.0) { return; }
    const double du_wanted = (excess/solverChoice.real_bdy_mass_tau - s[2]) / s[3];
    const Real   du_max    = solverChoice.real_bdy_mass_du_max;
    const Real   du        = amrex::Clamp(static_cast<Real>(du_wanted), -du_max, du_max);

    if (verbose > 0) {
        Print() << "Real bdy mass control: TIME= " << time << " excess[%]= " << 100.0*excess/s[0]
                << " net outflow[%/h]= " << 100.0*3600.0*s[2]/s[0]
                << " du wanted= " << du_wanted << " applied= " << du << std::endl;
    }

    for (int dir = 0; dir < 2; ++dir)
    {
        MultiFab& vel = (dir == 0) ? xvel : yvel;
        const Box domain = convert(geom[0].Domain(), vel.ixType());
        for (MFIter mfi(vel,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box xlo, xhi, ylo, yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ng), domain, 1, xlo, xhi, ylo, yhi, ng);
            const Array4<Real>& vn = vel.array(mfi);
            ParallelFor((dir == 0) ? xlo : ylo, (dir == 0) ? xhi : yhi,
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { if (vn(i,j,k) < zero) { vn(i,j,k) -= du; } },
            [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept { if (vn(i,j,k) > zero) { vn(i,j,k) += du; } });
        }
    }
}

/**
 * Hydrometeors at the lateral boundaries (erf.real_bdy_hydrometeors): the ghost cells take the
 * mixing ratios of cloud water, rain, ice, snow and graupel of the lateral-forcing files, which
 * fill_from_realbdy leaves at zero.  Like the water vapor, they enter only where the wind blows in.
 *
 * @param[in,out] cons        conserved variables, with the density in the ghost cells already set
 * @param[in]     icomp_cons  first conserved component to fill
 * @param[in]     ncomp_cons  number of conserved components to fill
 * @param[in]     ngvect_cons ghost cells to fill
 */
void
ERF::realbdy_fill_hydrometeors (MultiFab& cons, int icomp_cons, int ncomp_cons, const IntVect& ngvect_cons)
{
    const Box domain = geom[0].Domain();
    const auto& mi = solverChoice.moisture_indices;
    for (int n : {mi.qc, mi.qr, mi.qi, mi.qs, mi.qg})
    {
        if (n < icomp_cons || n >= icomp_cons + ncomp_cons) { continue; }
        for (MFIter mfi(cons,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box xlo, xhi, ylo, yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_cons), domain, 1, xlo, xhi, ylo, yhi, ngvect_cons);
            const Array4<Real>&       cs = cons.array(mfi);
            const Array4<const Real>& ct = forecast_state_interp[0][Vars::cons].const_array(mfi);
            for (const Box& bx : {xlo, xhi, ylo, yhi}) {
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    cs(i,j,k,n) = cs(i,j,k,Rho_comp) * ct(i,j,k,n) / ct(i,j,k,Rho_comp);
                });
            }
        }
    }

    if (!solverChoice.custom_binary_hydrometeor_numbers || icomp_cons > RhoTheta_comp || icomp_cons + ncomp_cons < cons.nComp()) { return; }
    const auto mic = solverChoice.moisture_indices;
    for (MFIter mfi(cons,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        Box xlo, xhi, ylo, yhi;
        realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_cons), domain, 1, xlo, xhi, ylo, yhi, ngvect_cons);
        const Array4<Real>& cs = cons.array(mfi);
        for (const Box& bx : {xlo, xhi, ylo, yhi}) {
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                hydrometeor_numbers_from_mass(i, j, k, cs, mic);
            });
        }
    }
}
#endif
