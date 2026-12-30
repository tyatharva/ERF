#include "ERF.H"
#include "ERF_EOS.H"
#include "ERF_Utils.H"

using namespace amrex;

#ifdef ERF_USE_NETCDF
/**
 * Characteristic lateral boundary conditions of Motheau, Almgren and Bell (2017, AIAA J. 55(10),
 * doi:10.2514/1.J055885), "GC-NSCBC": erf.nscbc = true with erf.nscbc_ghost_cell = true.
 *
 * The normal derivatives in the first cell inside the domain are written as wave amplitudes.  The
 * waves that leave come from one-sided differences of the interior (their Eqs. 23, 39-40); those
 * that enter are modeled, and pull softly toward a target (Eqs. 35, 38, 42-44).  The derivatives
 * these give (Eq. 26) extend the state into the ghost cells.  With n the outward normal, u_n and
 * u_t the normal and tangential velocities, s = c^2 rho - p, M = |u_n|/c, L the length of the
 * domain, and T the transverse terms (Eqs. 36, 45, 46):
 *
 *   outflow  L1 = sigma c (1-M^2)/L (p - p_t) - (1-M) T1
 *   inflow   L1 = -eta rho c^2 (1-M^2)/L (u_n - u_nt) - T1
 *            L2 = eta c/L (s - s_t) - T2,     L3 = eta c/L (u_t - u_tt) - T3
 *
 * The signs are those that damp the departure in a frame along the outward normal.
 *
 * What differs from the paper:
 *  - It is applied to the departure of the model from the driving data, not to the state itself.
 *    The horizontal gradients of the atmosphere are mostly in balance with gravity and rotation and
 *    are not waves; the driving data carries them into the ghost cells.  The paper has no gravity.
 *  - init_from_custom_binary puts the columns in hydrostatic balance.  The driving density and
 *    rho theta are scaled by what that changed, cell by cell, so that the model starts at the target.
 *  - The normal velocity is on the faces: the wall face takes the value extended from the first
 *    face inside.  The acoustic substeps feel the ghost cells through it.
 *  - The ghost cells are extended linearly, and a departure there is no larger than the larger of
 *    those in the first two cells.  L2 and L3 are divided by u_n, which is not let below 1 m/s.
 *  - A corner belongs to its x wall, with one-sided transverse differences; the coupled corner
 *    system of their Sec. IV.B is not solved.
 *  - Moisture, turbulent kinetic energy, scalars and w, which the paper does not have, are treated
 *    as in apply_nscbc: specified at inflow, those of the first cell at outflow.
 *
 * The time integrator fills the density first, by itself and without coming here, and then the
 * other variables.  The density is therefore set here in every call, over the ghost cells of that
 * first fill, whether or not it is among the components to fill.
 *
 * @param[in,out] mfs         state to fill, already filled from the boundary data
 * @param[in]     icomp_cons  first conserved component to fill
 * @param[in]     ncomp_cons  number of conserved components to fill
 * @param[in]     ngvect_cons ghost cells to fill of the conserved variables
 * @param[in]     ngvect_vels ghost cells to fill of the velocities
 */
void
ERF::apply_ghost_cell_nscbc (const Vector<MultiFab*>& mfs, int icomp_cons, int ncomp_cons,
                             const IntVect& ngvect_cons, const IntVect& ngvect_vels)
{
    BL_PROFILE("ERF::apply_ghost_cell_nscbc()");

    // Before the first step the driving data is not yet on the mesh
    if (!real_bdy_target_ready) { return; }

    const int lev = 0;
    MultiFab& cons = *mfs[Vars::cons];
    const MultiFab& tgt = forecast_state_interp[lev][Vars::cons];

    const Box  domain = geom[lev].Domain();
    const auto dlo = lbound(domain);
    const auto dhi = ubound(domain);
    const auto dx  = geom[lev].CellSizeArray();
    const int  qv_comp = solverChoice.moisture_indices.qv;

    // Taken once, from the state at the start of the run, which a restart does not have
    if (nscbc_target_scale.boxArray() != cons.boxArray() || nscbc_target_scale.DistributionMap() != cons.DistributionMap()) {
        if (!restart_chkfile.empty()) { Abort("erf.nscbc_ghost_cell does not support restarts"); }
        nscbc_target_scale.define(cons.boxArray(), cons.DistributionMap(), 2, IntVect(cons.nGrow(0),cons.nGrow(1),0));
        MultiFab::Copy  (nscbc_target_scale, cons, Rho_comp, 0, 2, 0);
        MultiFab::Divide(nscbc_target_scale, tgt , Rho_comp, 0, 2, 0);
        nscbc_target_scale.FillBoundary(geom[lev].periodicity());
    }
    if (nscbc_regime.boxArray() != cons.boxArray() || nscbc_regime.DistributionMap() != cons.DistributionMap()) {
        nscbc_regime.define(cons.boxArray(), cons.DistributionMap(), 4, 0);
        nscbc_regime.setVal(-one);
    }

    // At the wall, held in the first cell: whether it is an inflow face, and of the departures of
    // p, rho, u_n and u_t the value, the outward derivative and the bound
    enum { inflow = 0, p_v, r_v, n_v, p_d, r_d, n_d, t_d, p_m, r_m, n_m, t_m, nwall };
    // (one more ghost cell than is filled: a face along the wall uses the cells on both its sides)
    MultiFab wall(cons.boxArray(), cons.DistributionMap(), nwall, max(ngvect_cons, ngvect_vels) + IntVect(1,1,0));
    wall.setVal(zero);

    // Velocities are turned into momenta with the density one cell further out
    const IntVect ngvect_rho = min(max(ngvect_cons, ngvect_vels + IntVect(1,1,0)),
                                   IntVect(cons.nGrow(0),cons.nGrow(1),0));

    const Real eps    = solverChoice.nscbc_eps;
    const Real sigma  = solverChoice.nscbc_sigma;
    const Real eta    = solverChoice.nscbc_eta;
    const Real tke_in = solverChoice.nscbc_inflow_tke;

    // Walls in the order xlo, xhi, ylo, yhi
    for (int iwall = 0; iwall < 4; ++iwall)
    {
        const int  dir   = iwall / 2;
        const int  out   = (iwall % 2 == 0) ? -1 : 1;
        const int  wcell = (dir == 0) ? ((out < 0) ? dlo.x : dhi.x) : ((out < 0) ? dlo.y : dhi.y);
        const int  iface = (out < 0) ? wcell + 1 : wcell;             // first face inside
        const Real rout  = static_cast<Real>(out);
        const Real dn    = dx[dir];
        const Real ds    = dx[1-dir];
        const Real len   = dn * domain.length(dir);
        const IntVect en = IntVect::TheDimensionVector(dir) * out;    // one cell outward
        const IntVect et = IntVect::TheDimensionVector(1-dir);        // one cell along the wall
        const int  tlo   = (dir == 0) ? dlo.y : dlo.x;
        const int  thi   = (dir == 0) ? dhi.y : dhi.x;
        const int  vnorm = (dir == 0) ? Vars::xvel : Vars::yvel;
        const int  vtang = (dir == 0) ? Vars::yvel : Vars::xvel;

        for (MFIter mfi(wall,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box bx = mfi.tilebox() & makeSlab(domain, dir, wcell);
            if (bx.isEmpty()) { continue; }

            const Array4<Real>&       wl = wall.array(mfi);
            const Array4<Real>&       rg = nscbc_regime.array(mfi);
            const Array4<const Real>& sc = nscbc_target_scale.const_array(mfi);
            const Array4<const Real>& cs = cons.const_array(mfi);
            const Array4<const Real>& ct = tgt.const_array(mfi);
            const Array4<const Real>& un = mfs[vnorm]->const_array(mfi);
            const Array4<const Real>& nt = forecast_state_interp[lev][vnorm].const_array(mfi);
            const Array4<const Real>& ut = mfs[vtang]->const_array(mfi);
            const Array4<const Real>& tt = forecast_state_interp[lev][vtang].const_array(mfi);

            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                const IntVect iv(i,j,k);

                // Pressure, and departures from the target at a cell or, for u_n, at the face
                // of a cell on its inner side
                auto pres = [&] (const IntVect& c) {
                    return getPgivenRTh(cs(c,RhoTheta_comp), (qv_comp >= 0) ? cs(c,qv_comp)/cs(c,Rho_comp) : zero); };
                auto dp = [&] (const IntVect& c) {
                    return pres(c) - getPgivenRTh(ct(c,RhoTheta_comp)*sc(c,1), (qv_comp >= 0) ? ct(c,qv_comp)/ct(c,Rho_comp) : zero); };
                auto dr = [&] (const IntVect& c) { return cs(c,Rho_comp) - ct(c,Rho_comp)*sc(c,0); };
                auto du = [&] (const IntVect& c) {
                    IntVect f(c); f[dir] += iface - wcell;
                    return rout * (un(f) - nt(f)); };
                auto dt = [&] (const IntVect& c) { return myhalf * ((ut(c) - tt(c)) + (ut(c+et) - tt(c+et))); };

                const Real rho  = cs(iv,Rho_comp);
                const Real p    = pres(iv);
                const Real c2   = Gamma * p / rho;
                const Real c    = std::sqrt(c2);
                IntVect fv(iv); fv[dir] = iface;
                const Real u_n  = rout * un(fv);
                const Real u_t  = myhalf * (ut(iv) + ut(iv+et));
                const Real mach = amrex::min(std::abs(u_n)/c, Real(0.9));

                Real is_in = rg(i,j,k,iwall);
                if (std::abs(u_n) >= eps || is_in < zero) { is_in = (u_n <= zero) ? one : zero; }
                rg(i,j,k,iwall) = is_in;

                // Outward derivatives of the departures, from the interior
                const IntVect i1 = iv - en, i2 = iv - 2*en;
                const Real p0 = dp(iv), p1 = dp(i1), r0 = dr(iv), r1 = dr(i1);
                const Real u0 = du(iv), u1 = du(i1), t0 = dt(iv), t1 = dt(i1);
                const Real h  = myhalf / dn;
                const Real p_n = h * (three*p0 - Real(4.0)*p1 + dp(i2));
                const Real r_n = h * (three*r0 - Real(4.0)*r1 + dr(i2));
                const Real u_nn= h * (three*u0 - Real(4.0)*u1 + du(i2));
                const Real t_n = h * (three*t0 - Real(4.0)*t1 + dt(i2));

                // and along the wall, one-sided at its ends
                IntVect jp(iv), jm(iv);
                jp[1-dir] = amrex::min(iv[1-dir]+1, thi);
                jm[1-dir] = amrex::max(iv[1-dir]-1, tlo);
                const Real hs  = one / (ds * static_cast<Real>(jp[1-dir] - jm[1-dir]));
                const Real p_s = hs * (dp(jp) - dp(jm));
                const Real r_s = hs * (dr(jp) - dr(jm));
                const Real u_s = hs * (du(jp) - du(jm));
                const Real t_s = hs * (dt(jp) - dt(jm));
                const Real T1  = u_t * (p_s - rho*c*u_s) + rho*c2*t_s;

                // Wave amplitudes over their speeds: outgoing sound, incoming sound, entropy, shear
                const Real a4 = p_n + rho*c*u_nn;
                Real a1, a2, a3;
                if (is_in > zero) {
                    const Real u_in = amrex::min(u_n, -one);
                    const Real T2   = u_t * (c2*r_s - p_s);
                    const Real T3   = u_t * t_s + p_s/rho;
                    a1 = (-eta*rho*c2*(one-mach*mach)/len * u0 - T1) / (u_n - c);
                    a2 = (eta*c/len * (c2*r0 - p0) - T2) / u_in;
                    a3 = (eta*c/len * t0 - T3) / u_in;
                } else {
                    a1 = (sigma*c*(one-mach*mach)/len * p0 - (one-mach)*T1) / (u_n - c);
                    a2 = c2*r_n - p_n;
                    a3 = t_n;
                }

                wl(i,j,k,inflow) = is_in;
                wl(i,j,k,p_v) = p0;
                wl(i,j,k,r_v) = r0;
                wl(i,j,k,n_v) = u0;
                wl(i,j,k,p_d) = myhalf * (a4 + a1);
                wl(i,j,k,r_d) = (a2 + myhalf * (a4 + a1)) / c2;
                wl(i,j,k,n_d) = myhalf * (a4 - a1) / (rho*c);
                wl(i,j,k,t_d) = a3;
                wl(i,j,k,p_m) = amrex::max(std::abs(p0), std::abs(p1));
                wl(i,j,k,r_m) = amrex::max(std::abs(r0), std::abs(r1));
                wl(i,j,k,n_m) = amrex::max(std::abs(u0), std::abs(u1));
                wl(i,j,k,t_m) = amrex::max(std::abs(t0), std::abs(t1));
            });
        }
        wall.FillBoundary(geom[lev].periodicity());

        // Conserved variables, the density last: until then it is the one the mixing ratios in
        // the ghost cells were multiplied by
        for (MFIter mfi(cons,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box xlo, xhi, ylo, yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_cons), domain, 1, xlo, xhi, ylo, yhi, ngvect_cons);
            const Box bx = (iwall == 0) ? xlo : (iwall == 1) ? xhi : (iwall == 2) ? ylo : yhi;
            realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_rho), domain, 1, xlo, xhi, ylo, yhi, ngvect_rho);
            const Box bx_rho = (iwall == 0) ? xlo : (iwall == 1) ? xhi : (iwall == 2) ? ylo : yhi;
            if (bx_rho.isEmpty()) { continue; }

            const Array4<Real>&       cs = cons.array(mfi);
            const Array4<const Real>& ct = tgt.const_array(mfi);
            const Array4<const Real>& sc = nscbc_target_scale.const_array(mfi);
            const Array4<const Real>& wl = wall.const_array(mfi);

            auto rho_bdy = [=] AMREX_GPU_DEVICE (int i, int j, int k, int iw, int jw) noexcept
            {
                const Real d = dn * static_cast<Real>(std::abs((dir == 0) ? i-iw : j-jw));
                const Real b = wl(iw,jw,k,r_m);
                return ct(i,j,k,Rho_comp)*sc(iw,jw,k,0) + amrex::Clamp(wl(iw,jw,k,r_v) + d*wl(iw,jw,k,r_d), -b, b);
            };

            ParallelFor(bx, ncomp_cons, [=] AMREX_GPU_DEVICE (int i, int j, int k, int m) noexcept
            {
                const int n = icomp_cons + m;
                if (n == Rho_comp) { return; }

                // The first cell of this column, and the same one within reach of this box
                const int  iw  = (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x);
                const int  jw  = (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y);
                const bool in  = wl(iw,jw,k,inflow) > zero;
                const Real rho = rho_bdy(i,j,k,iw,jw);

                if (n == RhoTheta_comp) {
                    const Real d    = dn * static_cast<Real>(std::abs((dir == 0) ? i-iw : j-jw));
                    const Real b    = wl(iw,jw,k,p_m);
                    const Real qv_t = (qv_comp >= 0) ? ct(i,j,k,qv_comp)/ct(i,j,k,Rho_comp) : zero;
                    const Real qv   = (in || qv_comp < 0) ? qv_t : cs(iw,jw,k,qv_comp)/cs(iw,jw,k,Rho_comp);
                    const Real p    = getPgivenRTh(ct(i,j,k,RhoTheta_comp)*sc(iw,jw,k,1), qv_t)
                                    + amrex::Clamp(wl(iw,jw,k,p_v) + d*wl(iw,jw,k,p_d), -b, b);
                    cs(i,j,k,n) = getRhoThetagivenP(p, qv);
                } else if (!in) {
                    cs(i,j,k,n) = rho * cs(iw,jw,k,n) / cs(iw,jw,k,Rho_comp);
                } else if (n == RhoKE_comp) {
                    cs(i,j,k,n) = rho * tke_in;
                } else if (n >= RhoScalar_comp && n < RhoScalar_comp + NSCALARS) {
                    cs(i,j,k,n) = zero;
                } else {
                    cs(i,j,k,n) *= rho / cs(i,j,k,Rho_comp);   // the boundary data's mixing ratio
                }
            });

            ParallelFor(bx_rho, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                cs(i,j,k,Rho_comp) = rho_bdy(i, j, k, (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x),
                                                      (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y));
            });
        }

        // Velocities.  fill_from_realbdy left the driving data there, w apart
        for (int ivel = 0; ivel < 3; ++ivel)
        {
            const int ivar = (ivel == 0) ? Vars::xvel : (ivel == 1) ? Vars::yvel : Vars::zvel;
            MultiFab& vel = *mfs[ivar];
            const Box vdomain = convert(domain, vel.ixType());
            for (MFIter mfi(vel,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box xlo, xhi, ylo, yhi;
                realbdy_bc_bxs_xy(mfi.growntilebox(ngvect_vels), vdomain, 1, xlo, xhi, ylo, yhi, ngvect_vels);
                const Box bx = (iwall == 0) ? xlo : (iwall == 1) ? xhi : (iwall == 2) ? ylo : yhi;
                if (bx.isEmpty()) { continue; }

                const Array4<Real>&       v  = vel.array(mfi);
                const Array4<const Real>& vt = forecast_state_interp[lev][ivar].const_array(mfi);
                const Array4<const Real>& wl = wall.const_array(mfi);

                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    const int iw = (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x);
                    const int jw = (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y);
                    if (ivel == 2) {
                        v(i,j,k) = (wl(iw,jw,amrex::min(k,dhi.z),inflow) > zero) ? zero : v(iw,jw,k);
                    } else if (ivel == dir) {
                        const Real d = dn * static_cast<Real>(std::abs(((dir == 0) ? i : j) - iface));
                        const Real b = wl(iw,jw,k,n_m);
                        v(i,j,k) += rout * amrex::Clamp(wl(iw,jw,k,n_v) + d*wl(iw,jw,k,n_d), -b, b);
                    } else {
                        // A face along the wall, between two of its cells
                        const int  i0 = (dir == 0) ? wcell : amrex::Clamp(i-1,dlo.x,dhi.x);
                        const int  j0 = (dir == 1) ? wcell : amrex::Clamp(j-1,dlo.y,dhi.y);
                        const int  fi = (dir == 0) ? wcell : amrex::Clamp(i,dlo.x,dhi.x+1);
                        const int  fj = (dir == 1) ? wcell : amrex::Clamp(j,dlo.y,dhi.y+1);
                        const Real d  = dn * static_cast<Real>(std::abs((dir == 0) ? i-wcell : j-wcell));
                        const Real b  = amrex::max(wl(i0,j0,k,t_m), wl(iw,jw,k,t_m));
                        const Real g  = myhalf * (wl(i0,j0,k,t_d) + wl(iw,jw,k,t_d));
                        v(i,j,k) += amrex::Clamp((v(fi,fj,k) - vt(fi,fj,k)) + d*g, -b, b);
                    }
                });
            }
        }
    }
}
#endif
