#include "ERF.H"
#include "ERF_EOS.H"
#include "ERF_TileNoZ.H"
#include "ERF_Utils.H"

#include <AMReX_MultiFabUtil.H>
#include <algorithm>
#include <numeric>

using namespace amrex;

#ifdef ERF_USE_NETCDF
/**
 * Normal velocity at a lateral wall, one vertical mode at a time (erf.nscbc_modal).
 *
 * The condition u' = p'/(rho c) with c the speed of sound lets out sound and nothing else.  What
 * leaves a weather model are mostly gravity waves, and hydrostatic ones separate into vertical
 * modes E_m(k), each of which obeys the same equations as sound in one dimension with a speed c_m
 * of its own.  With primes for the departure from the driving data, u' outward, f = p'/rho, and
 * modes normalized to E^T W E = 1, W the pressure thickness of the layers, the wall takes
 *
 *   u'(wall) = sum over c_m > cut of E_m E_m^T W f / c_m             (fast modes: let out)
 *            + (1 - sum over c_m > cut of E_m E_m^T W) u'(interior)  (the rest, at outflow only)
 *
 * At inflow the rest takes the driving data.  The modes are those of the mean column at the start
 * of the run, at rest and dry, on levels taken as flat, below a lid at the model top: a guess
 * where the terrain is high, in saturated air, and once the column has changed.
 *
 * The departures of p are from the driving data scaled, cell by cell, to have none at the start.
 */

/**
 * The state at the start of the run over the driving data's: density, rho theta.  Taken once, from
 * a state a restart does not have.
 */
void
ERF::nscbc_define_target_scale (const MultiFab& cons, const MultiFab& tgt)
{
    if (nscbc_target_scale.boxArray() == cons.boxArray() && nscbc_target_scale.DistributionMap() == cons.DistributionMap()) { return; }
    if (!restart_chkfile.empty()) { Abort("erf.nscbc_ghost_cell and erf.nscbc_modal do not support restarts"); }
    nscbc_target_scale.define(cons.boxArray(), cons.DistributionMap(), 2, IntVect(cons.nGrow(0),cons.nGrow(1),0));
    MultiFab::Copy  (nscbc_target_scale, cons, Rho_comp, 0, 2, 0);
    MultiFab::Divide(nscbc_target_scale, tgt , Rho_comp, 0, 2, 0);
    nscbc_target_scale.FillBoundary(geom[0].periodicity());
}

/**
 * The modes of the mean column, as the two matrices the wall condition multiplies p' and u' by.
 */
void
ERF::nscbc_define_modes (const MultiFab& cons)
{
    const Box  domain  = geom[0].Domain();
    const int  n       = domain.length(2);
    const int  qv_comp = solverChoice.moisture_indices.qv;
    const double area  = static_cast<double>(domain.length(0)) * domain.length(1);

    const auto r_line  = sumToLine(cons, Rho_comp     , 1, domain, 2);
    const auto rt_line = sumToLine(cons, RhoTheta_comp, 1, domain, 2);
    Gpu::HostVector<Real> rq_line(n, zero);
    if (qv_comp >= 0) { rq_line = sumToLine(cons, qv_comp, 1, domain, 2); }

    Vector<double> p(n), th(n), al(n), w(n);
    for (int k = 0; k < n; ++k) {
        const double r = r_line[k]/area, qv = rq_line[k]/r_line[k];
        p[k]  = getPgivenRTh(static_cast<Real>(rt_line[k]/area), static_cast<Real>(qv));
        th[k] = rt_line[k]/r_line[k];
        al[k] = 1.0/(r*(1.0+qv));
    }
    for (int k = 0; k < n; ++k) { w[k] = 0.5*(p[std::max(k-1,0)] - p[std::min(k+1,n-1)]); }

    // a = W^{-1/2} K W^{-1/2}, with K the second difference in p over the static stability and
    // the free surface's term at the ground; its eigenvalues are 1/c_m^2
    Vector<double> a(n*n, 0.0), v(n*n, 0.0);
    for (int k = 0; k < n-1; ++k) {
        const double dp = p[k]-p[k+1];
        const double s  = std::max((al[k]+al[k+1])/(th[k]+th[k+1]) * (th[k+1]-th[k])/dp, 1.e-9);
        const double q  = 1.0/(s*dp);
        a[k*n+k] += q;  a[(k+1)*n+k+1] += q;  a[k*n+k+1] -= q;  a[(k+1)*n+k] -= q;
    }
    a[0] += 1.0/al[0];
    for (int i = 0; i < n; ++i) {
        v[i*n+i] = 1.0;
        for (int j = 0; j < n; ++j) { a[i*n+j] /= std::sqrt(w[i]*w[j]); }
    }

    // Jacobi rotations
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0, diag = 0.0;
        for (int i = 0; i < n; ++i) { for (int j = 0; j < n; ++j) { ((i == j) ? diag : off) += a[i*n+j]*a[i*n+j]; } }
        if (off < 1.e-28*diag) { break; }
        for (int i = 0; i < n-1; ++i) { for (int j = i+1; j < n; ++j) {
            if (a[i*n+j] == 0.0) { continue; }
            const double tau = (a[j*n+j]-a[i*n+i])/(2.0*a[i*n+j]);
            const double t   = ((tau >= 0.0) ? 1.0 : -1.0)/(std::abs(tau)+std::sqrt(1.0+tau*tau));
            const double c   = 1.0/std::sqrt(1.0+t*t), s = t*c;
            for (int k = 0; k < n; ++k) { const double x = a[k*n+i], y = a[k*n+j]; a[k*n+i] = c*x-s*y; a[k*n+j] = s*x+c*y; }
            for (int k = 0; k < n; ++k) { const double x = a[i*n+k], y = a[j*n+k]; a[i*n+k] = c*x-s*y; a[j*n+k] = s*x+c*y; }
            for (int k = 0; k < n; ++k) { const double x = v[k*n+i], y = v[k*n+j]; v[k*n+i] = c*x-s*y; v[k*n+j] = s*x+c*y; }
        } }
    }
    Vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&] (int i, int j) { return a[i*n+i] < a[j*n+j]; });

    Gpu::HostVector<Real> from_p(n*n), from_u(n*n);
    Vector<double> fp(n*n, 0.0), fu(n*n, 0.0);
    for (int i = 0; i < n; ++i) { fu[i*n+i] = 1.0; }
    int nfast = 0;
    Print() << "erf.nscbc_modal: wave speeds [m/s]";
    for (int m = 0; m < n; ++m) {
        const int    im = order[m];
        const double c  = 1.0/std::sqrt(std::max(a[im*n+im], 1.e-12));
        if (m < 10) { Print() << " " << c; }
        if (c <= solverChoice.nscbc_modal_cut) { continue; }
        ++nfast;
        for (int k = 0; k < n; ++k) { for (int l = 0; l < n; ++l) {
            const double e = v[k*n+im]/std::sqrt(w[k]) * v[l*n+im]*std::sqrt(w[l]);   // E_m E_m^T W
            fp[k*n+l] += e*al[l]/c;
            fu[k*n+l] -= e;
        } }
    }
    Print() << " ...; the first " << nfast << " leave at their own speed" << std::endl;

    for (int i = 0; i < n*n; ++i) { from_p[i] = static_cast<Real>(fp[i]); from_u[i] = static_cast<Real>(fu[i]); }
    nscbc_modal_from_p.resize(n*n);
    nscbc_modal_from_u.resize(n*n);
    Gpu::copy(Gpu::hostToDevice, from_p.begin(), from_p.end(), nscbc_modal_from_p.begin());
    Gpu::copy(Gpu::hostToDevice, from_u.begin(), from_u.end(), nscbc_modal_from_u.begin());
}

/**
 * The departure of the outward normal velocity from the driving data at a wall.
 *
 * @param[in]     mfs       state, with the driving data at the walls
 * @param[in]     iwall     xlo, xhi, ylo, yhi
 * @param[in,out] wall      in the cells next to the wall: takes the departure
 * @param[in]     comp_in   component of wall that is positive at inflow
 * @param[in]     comp_un   component of wall to fill
 */
void
ERF::nscbc_modal_velocity (const Vector<MultiFab*>& mfs, int iwall, MultiFab& wall, int comp_in, int comp_un)
{
    BL_PROFILE("ERF::nscbc_modal_velocity()");

    const MultiFab& cons = *mfs[Vars::cons];
    const MultiFab& tgt  = forecast_state_interp[0][Vars::cons];
    nscbc_define_target_scale(cons, tgt);
    if (nscbc_modal_from_p.empty()) { nscbc_define_modes(cons); }

    const Box  domain  = geom[0].Domain();
    const auto dlo     = lbound(domain);
    const int  n       = domain.length(2);
    const int  qv_comp = solverChoice.moisture_indices.qv;
    const int  dir     = iwall / 2;
    const int  out     = (iwall % 2 == 0) ? -1 : 1;
    const Real rout    = static_cast<Real>(out);
    const int  wcell   = (out < 0) ? domain.smallEnd(dir) : domain.bigEnd(dir);
    const int  vnorm   = (dir == 0) ? Vars::xvel : Vars::yvel;
    const IntVect en   = IntVect::TheDimensionVector(dir) * out;                       // one cell outward
    const IntVect ef   = IntVect::TheDimensionVector(dir) * ((out < 0) ? 1 : 0);       // first face inside
    const Real* AMREX_RESTRICT from_p = nscbc_modal_from_p.data();
    const Real* AMREX_RESTRICT from_u = nscbc_modal_from_u.data();

    for (MFIter mfi(wall,TileNoZ()); mfi.isValid(); ++mfi)
    {
        const Box bx = mfi.tilebox() & makeSlab(domain, dir, wcell);
        if (bx.isEmpty()) { continue; }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bx.length(2) == n, "erf.nscbc_modal needs grids as high as the domain");

        FArrayBox dep(bx, 2, The_Async_Arena());     // p' extrapolated to the wall, u' one face inside
        const Array4<Real>&       d  = dep.array();
        const Array4<Real>&       wl = wall.array(mfi);
        const Array4<const Real>& sc = nscbc_target_scale.const_array(mfi);
        const Array4<const Real>& cs = cons.const_array(mfi);
        const Array4<const Real>& ct = tgt.const_array(mfi);
        const Array4<const Real>& un = mfs[vnorm]->const_array(mfi);
        const Array4<const Real>& nt = forecast_state_interp[0][vnorm].const_array(mfi);

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const IntVect iv(i,j,k);
            auto dp = [&] (const IntVect& c) {
                return getPgivenRTh(cs(c,RhoTheta_comp)         , (qv_comp >= 0) ? cs(c,qv_comp)/cs(c,Rho_comp) : zero)
                     - getPgivenRTh(ct(c,RhoTheta_comp)*sc(c,1) , (qv_comp >= 0) ? ct(c,qv_comp)/ct(c,Rho_comp) : zero); };
            d(i,j,k,0) = Real(1.5)*dp(iv) - myhalf*dp(iv-en);
            d(i,j,k,1) = rout * (un(iv+ef) - nt(iv+ef));
        });
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real* a = from_p + n*(k-dlo.z);
            const Real* b = from_u + n*(k-dlo.z);
            const Real  o = (wl(i,j,k,comp_in) > zero) ? zero : one;
            Real u = zero;
            for (int l = 0; l < n; ++l) { u += a[l]*d(i,j,dlo.z+l,0) + o*b[l]*d(i,j,dlo.z+l,1); }
            wl(i,j,k,comp_un) = u;
        });
    }
}
#endif
