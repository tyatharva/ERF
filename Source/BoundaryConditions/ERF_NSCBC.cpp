#include "ERF.H"
#include "ERF_EOS.H"
#include "ERF_Utils.H"

using namespace amrex;

#ifdef ERF_USE_NETCDF
/**
 * Characteristic lateral boundary conditions (erf.nscbc).
 *
 * fill_from_realbdy specifies every variable on every lateral face from the boundary data.
 * This replaces the values it left on the wall faces and in the lateral ghost cells (the first
 * cell inside the domain is the model's own) by as many conditions as the flow admits.  With u_n the outward normal velocity
 * and c the speed of sound, a subsonic
 *
 *   inflow  face takes u_n, the tangential velocity, theta and every scalar from outside; the
 *           density leaves with the outgoing wave u_n + c and comes from the interior.
 *   outflow face takes one condition from outside, on the incoming wave u_n - c.
 *
 * Inflow: u, v, theta and qv are the boundary data, w = 0, the turbulent kinetic energy is
 * that of the first cell inside, or erf.nscbc_inflow_tke if that is not negative, passive scalars and the remaining water species are zero.  The density
 * follows from the outgoing invariant J+ = u_n + 2c/(gamma-1) of the interior and the specified
 * u_n and theta, or is that of the first cell if erf.nscbc_inflow_density = false.
 *
 * Outflow: every cell-centered or tangential variable is that of the first cell inside, u_n
 * that of the first face inside.  With
 * erf.nscbc_characteristic_outflow = true, u_n, the density and rho theta instead solve for the
 * outgoing J+, the interior entropy, and an incoming J- = u_n - 2c/(gamma-1) that is
 * erf.nscbc_sigma times that of the far field (the boundary data's u_n, and c of the custom binary
 * files at that time or else of the base state)
 * plus 1 - erf.nscbc_sigma times that of the interior.  erf.nscbc_sigma = 0 is extrapolation.
 *
 * Which of the two a face is follows from the model's own normal velocity one face inward.
 * The choice changes only once that velocity passes erf.nscbc_eps on the other side of zero.
 *
 * With erf.nscbc_modal = true, u_n at both kinds of face comes instead from the vertical modes of
 * its departure from the boundary data (see ERF_ModalNSCBC.cpp).  With erf.nscbc_modal_wind = true
 * so do the density and theta.
 *
 * J+ and J- are the invariants of one-dimensional isentropic flow.
 *
 * The time integrator fills the density first, by itself and without coming here, and then the
 * other variables.  The density is therefore set here in every call, over the ghost cells of that
 * first fill, whether or not it is among the components to fill.
 *
 * The runs of August 2026 differ in two ways.  They set the density only where it was among the
 * components to fill, which left the inflow theta and moisture off by the density correction in
 * most calls; and they took the second cell from the wall for the interior, and the theta of the
 * first for that of the boundary data.
 *
 * @param[in,out] mfs         state to fill, already filled from the boundary data
 * @param[in]     icomp_cons  first conserved component to fill
 * @param[in]     ncomp_cons  number of conserved components to fill
 * @param[in]     ngvect_cons ghost cells to fill of the conserved variables
 * @param[in]     ngvect_vels ghost cells to fill of the velocities
 */
void
ERF::apply_nscbc (const Vector<MultiFab*>& mfs, int icomp_cons, int ncomp_cons,
                  const IntVect& ngvect_cons, const IntVect& ngvect_vels)
{
    BL_PROFILE("ERF::apply_nscbc()");

    const int lev = 0;
    MultiFab& cons = *mfs[Vars::cons];

    const Box  domain = geom[lev].Domain();
    const auto dlo = lbound(domain);
    const auto dhi = ubound(domain);

    // Solution at the wall, held in the cell next to it
    enum { inflow = 0, rho_out, rhotheta_out, un_out, rho_ratio_in, nwall };
    // (one more ghost cell than the velocities: a face along the wall reaches the cell beyond it)
    MultiFab wall(cons.boxArray(), cons.DistributionMap(), nwall, max(ngvect_cons, ngvect_vels + IntVect(1,1,0)));
    wall.setVal(zero);

    // Whether each face was last an inflow face, by wall; -1 before the first call
    if (nscbc_regime.boxArray() != cons.boxArray() || nscbc_regime.DistributionMap() != cons.DistributionMap()) {
        nscbc_regime.define(cons.boxArray(), cons.DistributionMap(), 4, 0);
        nscbc_regime.setVal(-one);
    }

    // Velocities are turned into momenta with the density one cell further out
    const IntVect ngvect_rho = min(max(ngvect_cons, ngvect_vels + IntVect(1,1,0)),
                                   IntVect(cons.nGrow(0),cons.nGrow(1),0));

    const Real gm1    = Gamma - one;
    const Real eps    = solverChoice.nscbc_eps;
    const Real sigma  = solverChoice.nscbc_sigma;
    const Real tke_in = solverChoice.nscbc_inflow_tke;
    const bool char_outflow = solverChoice.nscbc_characteristic_outflow;
    const bool char_density = solverChoice.nscbc_inflow_density;
    const bool modal = solverChoice.nscbc_modal && real_bdy_target_ready;
    const bool modal_wind = modal && solverChoice.nscbc_modal_wind;

    const int  qv_comp = solverChoice.moisture_indices.qv;
    const bool c_far_of_files = solverChoice.custom_binary_lateral_forcing && real_bdy_target_ready;

    MultiFab r_hse(base_state[lev], make_alias, BaseState::r0_comp, 1);
    MultiFab p_hse(base_state[lev], make_alias, BaseState::p0_comp, 1);

    // Walls in the order xlo, xhi, ylo, yhi.  A corner belongs to its x wall.
    for (int iwall = 0; iwall < 4; ++iwall)
    {
        const int  dir   = iwall / 2;
        const int  out   = (iwall % 2 == 0) ? -1 : 1;                 // outward direction
        const int  wcell = (dir == 0) ? ((out < 0) ? dlo.x : dhi.x)   // cell next to the wall
                                      : ((out < 0) ? dlo.y : dhi.y);
        const int  gcell = wcell + out;                               // first ghost cell
        const int  wface = (out < 0) ? wcell : wcell + 1;             // the wall
        const int  iface = wface - out;                               // first interior face
        const Real rout  = static_cast<Real>(out);

        // Solve at the wall, from the interior the previous loops have not changed
        Box wall_slab = makeSlab(domain, dir, wcell);
        for (MFIter mfi(wall,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box bx = mfi.tilebox() & wall_slab;
            if (bx.isEmpty()) { continue; }

            const Array4<Real>&       wl = wall.array(mfi);
            const Array4<Real>&       rg = nscbc_regime.array(mfi);
            const Array4<const Real>& cs = cons.const_array(mfi);
            const Array4<const Real>& vn = mfs[(dir == 0) ? Vars::xvel : Vars::yvel]->const_array(mfi);
            const Array4<const Real>& r0 = r_hse.const_array(mfi);
            const Array4<const Real>& p0 = p_hse.const_array(mfi);
            const Array4<const Real> ct = c_far_of_files ? forecast_state_interp[lev][Vars::cons].const_array(mfi) : Array4<const Real>{};

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                // Outward normal velocities: the boundary data's, and the model's one face inward
                const Real un_bdy = rout * ((dir == 0) ? vn(wface,j,k) : vn(i,wface,k));
                const Real un_i   = rout * ((dir == 0) ? vn(iface,j,k) : vn(i,iface,k));

                const int  ig    = (dir == 0) ? gcell : i;
                const int  jg    = (dir == 1) ? gcell : j;
                const Real rho_i = cs(i,j,k,Rho_comp);
                const Real rt_i  = cs(i,j,k,RhoTheta_comp);
                const Real qv_i  = (qv_comp >= 0) ? cs(i,j,k,qv_comp)/rho_i : zero;
                const Real p_i   = getPgivenRTh(rt_i, qv_i);
                const Real c_i   = std::sqrt(Gamma * p_i / rho_i);
                const Real J_out = un_i + two*c_i/gm1;

                Real is_in = rg(i,j,k,iwall);
                if (std::abs(un_i) >= eps || is_in < zero) { is_in = (un_i <= zero) ? one : zero; }
                rg(i,j,k,iwall)  = is_in;
                wl(i,j,k,inflow) = is_in;

                Real rho_b = rho_i, rt_b = rt_i, un_b = un_i;
                if (char_outflow && std::abs(un_i) < c_i) {
                    const Real p_far = c_far_of_files ? getPgivenRTh(ct(i,j,k,RhoTheta_comp), (qv_comp >= 0) ? ct(i,j,k,qv_comp)/ct(i,j,k,Rho_comp) : zero)
                                                      : p0(i,j,k);
                    const Real c_far = std::sqrt(Gamma * p_far / (c_far_of_files ? ct(i,j,k,Rho_comp) : r0(i,j,k)));
                    const Real J_in  = sigma       * (un_bdy - two*c_far/gm1)
                                     + (one-sigma) * (un_i   - two*c_i  /gm1);
                    const Real c_b   = Real(0.25) * gm1 * (J_out - J_in);
                    if (c_b > zero) {
                        // The entropy is that of the interior
                        rho_b = rho_i * std::pow(c_b/c_i, two/gm1);
                        rt_b  = getRhoThetagivenP(p_i * std::pow(rho_b/rho_i, Gamma), qv_i);
                        un_b  = myhalf * (J_out + J_in);
                    }
                }
                wl(i,j,k,rho_out)      = rho_b;
                wl(i,j,k,rhotheta_out) = rt_b;
                wl(i,j,k,un_out)       = un_b;

                // c^2 is proportional to theta (rho theta)^(gamma-1), so with c from J_out and
                // theta given, the density over that of the interior is
                Real ratio = one;
                if (char_density) {
                    const Real c_b  = myhalf * gm1 * (J_out - un_bdy);
                    const Real th_r = (rt_i/rho_i) * cs(ig,jg,k,Rho_comp) / cs(ig,jg,k,RhoTheta_comp);
                    if (c_b > zero) {
                        ratio = th_r * std::pow((c_b/c_i)*(c_b/c_i)*th_r, one/gm1);
                        ratio = amrex::Clamp(ratio, Real(0.5), Real(2.0));
                    }
                }
                wl(i,j,k,rho_ratio_in) = ratio;
            });
        }
        // Then un_out is the departure of u_n from the boundary data
        if (modal_wind) {
            nscbc_wind_modal_state(mfs, iwall, wall, inflow, rho_out, rhotheta_out, un_out, rho_ratio_in);
        } else if (modal) {
            nscbc_modal_velocity(mfs, iwall, wall, inflow, un_out);
        }
        wall.FillBoundary(geom[lev].periodicity());

        // Conserved variables, density first
        for (MFIter mfi(cons,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box xlo, xhi, ylo, yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_cons), domain, 1, xlo, xhi, ylo, yhi, ngvect_cons);
            const Box bx = (iwall == 0) ? xlo : (iwall == 1) ? xhi : (iwall == 2) ? ylo : yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_rho), domain, 1, xlo, xhi, ylo, yhi, ngvect_rho);
            const Box bx_rho = (iwall == 0) ? xlo : (iwall == 1) ? xhi : (iwall == 2) ? ylo : yhi;
            if (bx_rho.isEmpty()) { continue; }

            const Array4<Real>&       cs = cons.array(mfi);
            const Array4<const Real>& wl = wall.const_array(mfi);

            ParallelFor(bx_rho, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const int iw = (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x);
                const int jw = (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y);
                cs(i,j,k,Rho_comp) = (wl(iw,jw,k,inflow) > zero && !modal_wind)
                                   ? cs(i,j,k,Rho_comp) * wl(iw,jw,k,rho_ratio_in)
                                   : wl(iw,jw,k,rho_out);
            });

            ParallelFor(bx, ncomp_cons, [=] AMREX_GPU_DEVICE (int i, int j, int k, int m) noexcept
            {
                const int n = icomp_cons + m;
                if (n == Rho_comp) { return; }
                const int iw = (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x);
                const int jw = (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y);
                if (modal_wind && n == RhoTheta_comp) {
                    cs(i,j,k,n) = wl(iw,jw,k,rhotheta_out);
                } else if (wl(iw,jw,k,inflow) > zero) {
                    if (n == RhoKE_comp) {
                        cs(i,j,k,n) = cs(i,j,k,Rho_comp) * ((tke_in >= zero) ? tke_in : cs(iw,jw,k,n)/cs(iw,jw,k,Rho_comp));
                    } else if (n >= RhoScalar_comp && n < RhoScalar_comp + NSCALARS) {
                        cs(i,j,k,n) = zero;
                    } else {
                        cs(i,j,k,n) *= wl(iw,jw,k,rho_ratio_in);   // keeps theta and q
                    }
                } else if (n == RhoTheta_comp) {
                    cs(i,j,k,n) = wl(iw,jw,k,rhotheta_out);
                } else {
                    cs(i,j,k,n) = cs(iw,jw,k,n) * (cs(i,j,k,Rho_comp) / cs(iw,jw,k,Rho_comp));
                }
            });
        }

        // Velocities
        for (int ivel = 0; ivel < 3; ++ivel)
        {
            MultiFab& vel = *mfs[(ivel == 0) ? Vars::xvel : (ivel == 1) ? Vars::yvel : Vars::zvel];
            const Box vdomain = convert(domain, vel.ixType());
            for (MFIter mfi(vel,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box xlo, xhi, ylo, yhi;
                realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_vels), vdomain, 1, xlo, xhi, ylo, yhi, ngvect_vels);
                const Box bx = (iwall == 0) ? xlo : (iwall == 1) ? xhi : (iwall == 2) ? ylo : yhi;
                if (bx.isEmpty()) { continue; }

                const Array4<Real>&       v  = vel.array(mfi);
                const Array4<const Real>& wl = wall.const_array(mfi);

                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const int iw = (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x);
                    const int jw = (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y);
                    const int kw = amrex::min(k, dhi.z);
                    if (modal && ivel == dir) {
                        v(i,j,k) += rout * wl(iw,jw,kw,un_out);
                    } else if (wl(iw,jw,kw,inflow) > zero) {
                        if (ivel == 2) { v(i,j,k) = zero; }
                    } else if (ivel == dir) {
                        v(i,j,k) = rout * wl(iw,jw,kw,un_out);
                    } else {
                        v(i,j,k) = v((dir == 0) ? wcell : i, (dir == 1) ? wcell : j, k);
                    }
                });
            }
        }
    }
}
#endif
