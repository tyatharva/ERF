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
 * With erf.nscbc_modal_wind = true the waves are those of the column in the wind through the wall,
 * and the wall takes the whole of the state that leaves, not its normal wind alone.
 *
 * Hydrostatic motion across the wall obeys d/dt s + A d/dn s = 0, with s the departures of the
 * slope of the geopotential with pressure (psi, between the levels), of the surface pressure and of
 * the outward wind u, and A made of the stability, the wind of every level and its shear.  The part
 * of s on the eigenvectors of A of positive speed leaves: P s, P = (1 + sign A)/2.  The wall and the
 * cells beyond it take the driving data plus P s of the first cell inside, so nothing of the model's
 * comes back in.  McDonald (2009, Tellus A) gives the principle.  sign A comes by Newton's iteration.
 *
 * Where the wind through a wall is weak many waves have almost no speed, and which of them leave is a
 * matter of chance from one renewal of the matrices to the next: such a wall can run away.  With
 * erf.nscbc_modal_wind_slow = c > 0 the waves slower than c count as coming in, P = (1 + sign(A-c))/2.
 *
 * The pressure is taken from theta by hydrostatic balance and from its own column mean, which keeps
 * sound out of the wall's response: d(f/theta)/dp = -alpha theta'/theta^2 with f = p'/rho.
 *
 * A departure that stays is no wave, though P sees it as half of one going out and drives a steady
 * wind through the wall.  With erf.nscbc_slow_tau > 0 theta' less its running mean over that time
 * takes the place of theta' in s; the mean leaves with the wind, cell by cell, and has no part in the wall's
 * wind.  The column mean of p' and the wind keep all of theirs, so the mass of the box is still held.
 */

// The inverse, by Gauss-Jordan elimination with row pivoting
static void
invert (Vector<double>& a, int m)
{
    Vector<int> piv(m);
    for (int c = 0; c < m; ++c) {
        int r = c;
        for (int i = c+1; i < m; ++i) { if (std::abs(a[i*m+c]) > std::abs(a[r*m+c])) { r = i; } }
        piv[c] = r;
        if (r != c) { std::swap_ranges(&a[c*m], &a[c*m]+m, &a[r*m]); }
        const double d = 1.0/a[c*m+c];
        a[c*m+c] = 1.0;
        for (int j = 0; j < m; ++j) { a[c*m+j] *= d; }
        for (int i = 0; i < m; ++i) {
            const double f = a[i*m+c];
            if (i == c || f == 0.0) { continue; }
            a[i*m+c] = 0.0;
            for (int j = 0; j < m; ++j) { a[i*m+j] -= f*a[c*m+j]; }
        }
    }
    for (int c = m-1; c >= 0; --c) {
        if (piv[c] != c) { for (int i = 0; i < m; ++i) { std::swap(a[i*m+c], a[i*m+piv[c]]); } }
    }
}

/**
 * The 3n x 3n matrix that turns the departures of theta, p and the outward wind of a column into
 * their part that leaves.
 *
 * @param[in]  p, th, al, u  pressure, virtual potential temperature, specific volume and outward wind
 * @param[in]  slow          speed below which a wave does not leave
 * @param[out] nout          number of waves that leave, of 2n
 * @param[out] norm          Frobenius norm of P over sqrt(nout): 1 if the waves are orthogonal
 */
static Vector<double>
outgoing_matrix (const Vector<double>& p, const Vector<double>& th, const Vector<double>& al,
                 const Vector<double>& u, double slow, double& nout, double& norm)
{
    const int n = p.size(), m = 2*n;
    Vector<double> w(n), dp(n-1), s(n-1), uh(n-1), up(n-1), b(n-1), scale(m);
    for (int k = 0; k < n; ++k) { w[k] = 0.5*(p[std::max(k-1,0)] - p[std::min(k+1,n-1)]); }
    for (int k = 0; k < n-1; ++k) {
        dp[k] = p[k+1]-p[k];
        s[k]  = std::max(-(al[k]+al[k+1])/(th[k]+th[k+1]) * (th[k+1]-th[k])/dp[k], 1.e-9);
        uh[k] = 0.5*(u[k]+u[k+1]);
        up[k] = (u[k+1]-u[k])/dp[k];
        b[k]  = 2.0*dp[k]*(al[k]+al[k+1])/((th[k]+th[k+1])*(th[k]+th[k+1]));
        scale[k] = std::sqrt(-dp[k]/s[k]);
    }
    scale[n-1] = std::sqrt(al[0]);
    for (int k = 0; k < n; ++k) { scale[n+k] = std::sqrt(w[k]); }

    // A, column by column: psi in 0..n-2, the surface pressure in n-1, the wind in n..2n-1
    Vector<double> a(m*m), x(m), y(m), f(n), om(n+1);
    for (int c = 0; c < m; ++c) {
        std::fill(x.begin(), x.end(), 0.0);
        x[c] = 1.0/scale[c];
        om[n] = 0.0;
        for (int k = n-1; k >= 0; --k) { om[k] = om[k+1] - x[n+k]*w[k]; }
        f[0] = al[0]*x[n-1];
        for (int k = 0; k < n-1; ++k) { f[k+1] = f[k] + x[k]*dp[k]; }
        for (int k = 0; k < n-1; ++k) { y[k] = uh[k]*x[k] + s[k]*om[k+1]; }
        y[n-1] = u[0]*x[n-1] - om[0];
        for (int k = 0; k < n; ++k) {
            y[n+k] = u[k]*x[n+k] + f[k] + ((k > 0  ) ? 0.5*om[k  ]*up[k-1] : 0.0)
                                        + ((k < n-1) ? 0.5*om[k+1]*up[k  ] : 0.0);
        }
        for (int i = 0; i < m; ++i) { a[i*m+c] = y[i]*scale[i]; }
        a[c*m+c] -= slow;
    }

    // sign A
    auto size = [&] (const Vector<double>& q) { double t = 0.0; for (double v : q) { t += v*v; } return std::sqrt(t); };
    double change = 1.0;
    for (int it = 0; it < 60 && change > 1.e-11; ++it) {
        Vector<double> ai = a;
        invert(ai, m);
        const double g = (change > 1.e-2) ? std::sqrt(size(ai)/size(a)) : 1.0;
        double d = 0.0;
        for (int i = 0; i < m*m; ++i) {
            const double v = 0.5*(g*a[i] + ai[i]/g);
            d += (v-a[i])*(v-a[i]);
            a[i] = v;
        }
        change = std::sqrt(d)/size(a);
    }
    if (!(change < 1.e-6)) { Abort("erf.nscbc_modal_wind: the waves at a wall could not be told apart"); }
    nout = 0.0;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) { a[i*m+j] = 0.5*(a[i*m+j] + ((i == j) ? 1.0 : 0.0)); }
        nout += a[i*m+i];
    }
    norm = size(a)/std::sqrt(std::max(nout,1.0));

    // From the departures of theta, p and wind to s, P, and back
    double wth = 0.0;
    for (int k = 0; k < n; ++k) { wth += w[k]*th[k]; }
    Vector<double> out(9*n*n), h(n), t(n-1);
    for (int c = 0; c < 3*n; ++c) {
        auto in = [&] (int v, int k) { return (c == v*n+k) ? 1.0 : 0.0; };
        double wf = 0.0, wh = 0.0;
        h[0] = 0.0;
        for (int k = 0; k < n-1; ++k) { h[k+1] = h[k] - b[k]*0.5*(in(0,k)+in(0,k+1)); }
        for (int k = 0; k < n; ++k) { wf += w[k]*al[k]*in(1,k); wh += w[k]*th[k]*h[k]; }
        for (int k = 0; k < n; ++k) { f[k] = th[k]*(h[k] + (wf-wh)/wth); }
        for (int k = 0; k < n-1; ++k) { x[k] = (f[k+1]-f[k])/dp[k]*scale[k]; }
        x[n-1] = f[0]/al[0]*scale[n-1];
        for (int k = 0; k < n; ++k) { x[n+k] = in(2,k)*scale[n+k]; }

        for (int i = 0; i < m; ++i) {
            y[i] = 0.0;
            for (int j = 0; j < m; ++j) { y[i] += a[i*m+j]*x[j]; }
            y[i] /= scale[i];
        }

        f[0] = al[0]*y[n-1];
        for (int k = 0; k < n-1; ++k) { f[k+1] = f[k] + y[k]*dp[k]; }
        for (int k = 0; k < n-1; ++k) { t[k] = -(f[k+1]/th[k+1] - f[k]/th[k])/b[k]; }
        for (int k = 0; k < n; ++k) {
            const int lo = std::max(k-1,0), hi = std::min(k,n-2);
            // What theta has between the levels' means travels with the wind
            const double rest = in(0,k) - 0.25*(in(0,lo)+in(0,lo+1)+in(0,hi)+in(0,hi+1));
            out[       k *3*n+c] = 0.5*(t[lo]+t[hi]) + ((u[k] > 0.0) ? rest : 0.0);
            out[(  n+k)*3*n+c] = f[k]/al[k];
            out[(2*n+k)*3*n+c] = y[n+k];
        }
    }
    return out;
}

/**
 * The matrices of the four walls, from the mean of the driving data along each of them.
 */
void
ERF::nscbc_define_wind_modes ()
{
    BL_PROFILE("ERF::nscbc_define_wind_modes()");

    const Box  domain  = geom[0].Domain();
    const int  n       = domain.length(2);
    const int  qv_comp = solverChoice.moisture_indices.qv;
    const MultiFab& tgt = forecast_state_interp[0][Vars::cons];

    nscbc_wind_modes.resize(4*9*n*n);
    for (int iwall = 0; iwall < 4; ++iwall)
    {
        const int dir = iwall / 2;
        const int out = (iwall % 2 == 0) ? -1 : 1;
        const Box cells = makeSlab(domain, dir, (out < 0) ? domain.smallEnd(dir) : domain.bigEnd(dir));
        const Box faces = makeSlab(surroundingNodes(domain, dir), dir, (out < 0) ? domain.smallEnd(dir)+1 : domain.bigEnd(dir));
        const double area = static_cast<double>(cells.numPts()) / n;

        const auto r_line  = sumToLine(tgt, Rho_comp     , 1, cells, 2);
        const auto rt_line = sumToLine(tgt, RhoTheta_comp, 1, cells, 2);
        const auto u_line  = sumToLine(forecast_state_interp[0][(dir == 0) ? Vars::xvel : Vars::yvel], 0, 1, faces, 2);
        Gpu::HostVector<Real> rq_line(n, zero);
        if (qv_comp >= 0) { rq_line = sumToLine(tgt, qv_comp, 1, cells, 2); }

        Vector<double> p(n), th(n), al(n), u(n);
        for (int k = 0; k < n; ++k) {
            const double qv = rq_line[k]/r_line[k];
            p[k]  = getPgivenRTh(static_cast<Real>(rt_line[k]/area), static_cast<Real>(qv));
            th[k] = rt_line[k]/r_line[k] * (1.0 + RvoRd*qv)/(1.0 + qv);
            al[k] = area/(r_line[k]*(1.0 + qv));
            u[k]  = out*u_line[k]/area;
        }
        for (int pass = 0; pass < 2; ++pass) {
            const Vector<double> v = u;
            for (int k = 1; k < n-1; ++k) { u[k] = 0.25*v[k-1] + 0.5*v[k] + 0.25*v[k+1]; }
        }

        double nout, norm;
        const Vector<double> mat = outgoing_matrix(p, th, al, u, solverChoice.nscbc_modal_wind_slow, nout, norm);
        Gpu::HostVector<Real> h(9*n*n);
        for (int i = 0; i < 9*n*n; ++i) { h[i] = static_cast<Real>(mat[i]); }
        Gpu::copy(Gpu::hostToDevice, h.begin(), h.end(), nscbc_wind_modes.begin() + iwall*9*n*n);
        Print() << "erf.nscbc_modal_wind: wall " << iwall << ", outward wind " << *std::min_element(u.begin(),u.end()) << " to "
                << *std::max_element(u.begin(),u.end()) << " m/s: " << nout << " of " << 2*n << " waves leave, norm " << norm << std::endl;
    }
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

/**
 * Bring the running mean of the departure of theta_v from the driving data to the present step.
 */
void
ERF::nscbc_update_slow_theta (const MultiFab& cons, const MultiFab& tgt)
{
    if (nscbc_slow_theta.boxArray() != cons.boxArray() || nscbc_slow_theta.DistributionMap() != cons.DistributionMap()) {
        nscbc_slow_theta.define(cons.boxArray(), cons.DistributionMap(), 1, 0);
        nscbc_slow_theta.setVal(zero);
        nscbc_slow_theta_time = t_new[0];
    }
    if (t_new[0] == nscbc_slow_theta_time) { return; }
    const Real a = static_cast<Real>(amrex::min((t_new[0]-nscbc_slow_theta_time)/solverChoice.nscbc_slow_tau, 1.0));
    nscbc_slow_theta_time = t_new[0];

    const int qv_comp = solverChoice.moisture_indices.qv;
    for (MFIter mfi(nscbc_slow_theta,TilingIfNotGPU()); mfi.isValid(); ++mfi)
    {
        const Array4<Real>&       m  = nscbc_slow_theta.array(mfi);
        const Array4<const Real>& sc = nscbc_target_scale.const_array(mfi);
        const Array4<const Real>& cs = cons.const_array(mfi);
        const Array4<const Real>& ct = tgt.const_array(mfi);
        ParallelFor(mfi.tilebox(), [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const Real qv_i = (qv_comp >= 0) ? cs(i,j,k,qv_comp)/cs(i,j,k,Rho_comp) : zero;
            const Real qv_t = (qv_comp >= 0) ? ct(i,j,k,qv_comp)/ct(i,j,k,Rho_comp) : zero;
            const Real d = cs(i,j,k,RhoTheta_comp)/cs(i,j,k,Rho_comp) * (one + RvoRd*qv_i)/(one + qv_i)
                         - ct(i,j,k,RhoTheta_comp)*sc(i,j,k,1)/(ct(i,j,k,Rho_comp)*sc(i,j,k,0)) * (one + RvoRd*qv_t)/(one + qv_t);
            m(i,j,k) += a*(d - m(i,j,k));
        });
    }
}

/**
 * The state beyond a wall: the driving data plus what leaves of the departure from it.
 *
 * @param[in]     mfs         state
 * @param[in]     iwall       xlo, xhi, ylo, yhi
 * @param[in,out] wall        in the cells next to the wall: takes the solution
 * @param[in]     comp_in     component of wall that is positive at inflow
 * @param[in]     comp_rho    component of wall for the density
 * @param[in]     comp_rt     component of wall for rho theta
 * @param[in]     comp_un     component of wall for the departure of the outward normal velocity
 * @param[in]     comp_ratio  component of wall for the density over that in the first ghost cell
 */
void
ERF::nscbc_wind_modal_state (const Vector<MultiFab*>& mfs, int iwall, MultiFab& wall,
                             int comp_in, int comp_rho, int comp_rt, int comp_un, int comp_ratio)
{
    BL_PROFILE("ERF::nscbc_wind_modal_state()");

    const MultiFab& cons = *mfs[Vars::cons];
    const MultiFab& tgt  = forecast_state_interp[0][Vars::cons];
    nscbc_define_target_scale(cons, tgt);

    const bool split = solverChoice.nscbc_slow_tau > zero;
    if (split) { nscbc_update_slow_theta(cons, tgt); }

    // The wind through the walls changes with the weather
    if (nscbc_wind_modes.empty() || std::abs(t_new[0] - nscbc_wind_modes_time) >= 600.0) {
        nscbc_define_wind_modes();
        nscbc_wind_modes_time = t_new[0];
    }

    const Box  domain  = geom[0].Domain();
    const int  klo     = domain.smallEnd(2);
    const int  n       = domain.length(2);
    const int  qv_comp = solverChoice.moisture_indices.qv;
    const int  dir     = iwall / 2;
    const int  out     = (iwall % 2 == 0) ? -1 : 1;
    const Real rout    = static_cast<Real>(out);
    const int  wcell   = (out < 0) ? domain.smallEnd(dir) : domain.bigEnd(dir);
    const int  vnorm   = (dir == 0) ? Vars::xvel : Vars::yvel;
    const IntVect en   = IntVect::TheDimensionVector(dir) * out;                       // one cell outward
    const IntVect ef   = IntVect::TheDimensionVector(dir) * ((out < 0) ? 1 : 0);       // first face inside
    const Real* AMREX_RESTRICT mat = nscbc_wind_modes.data() + iwall*9*n*n;

    for (MFIter mfi(wall,TileNoZ()); mfi.isValid(); ++mfi)
    {
        const Box bx = mfi.tilebox() & makeSlab(domain, dir, wcell);
        if (bx.isEmpty()) { continue; }
        AMREX_ALWAYS_ASSERT_WITH_MESSAGE(bx.length(2) == n, "erf.nscbc_modal_wind needs grids as high as the domain");

        FArrayBox dep(bx, 5, The_Async_Arena());     // departures of theta_v, p, u_n; theta_v and p of the driving data
        const Array4<Real>&       d  = dep.array();
        const Array4<Real>&       wl = wall.array(mfi);
        const Array4<const Real>& sc = nscbc_target_scale.const_array(mfi);
        const Array4<const Real>& cs = cons.const_array(mfi);
        const Array4<const Real>& ct = tgt.const_array(mfi);
        const Array4<const Real>& un = mfs[vnorm]->const_array(mfi);
        const Array4<const Real>& nt = forecast_state_interp[0][vnorm].const_array(mfi);
        const Array4<const Real> slow = split ? nscbc_slow_theta.const_array(mfi) : Array4<const Real>{};

        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            const IntVect iv(i,j,k);
            const Real qv_i = (qv_comp >= 0) ? cs(iv,qv_comp)/cs(iv,Rho_comp) : zero;
            const Real qv_t = (qv_comp >= 0) ? ct(iv,qv_comp)/ct(iv,Rho_comp) : zero;
            const Real rt_t = ct(iv,RhoTheta_comp)*sc(iv,1);
            d(iv,3) = rt_t/(ct(iv,Rho_comp)*sc(iv,0)) * (one + RvoRd*qv_t)/(one + qv_t);
            d(iv,4) = getPgivenRTh(rt_t, qv_t);
            d(iv,0) = cs(iv,RhoTheta_comp)/cs(iv,Rho_comp) * (one + RvoRd*qv_i)/(one + qv_i) - d(iv,3);
            d(iv,1) = getPgivenRTh(cs(iv,RhoTheta_comp), qv_i) - d(iv,4);
            d(iv,2) = rout * (un(iv+ef) - nt(iv+ef));
            if (slow) { d(iv,0) -= slow(iv); }
        });
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            Real x[3] = {zero, zero, zero};
            for (int v = 0; v < 3; ++v) {
                const Real* row = mat + (v*n + k-klo)*3*n;
                for (int m = 0; m < 3; ++m) { for (int l = 0; l < n; ++l) { x[v] += row[m*n+l]*d(i,j,klo+l,m); } }
            }
            const Real qv = (qv_comp < 0) ? zero : (wl(i,j,k,comp_in) > zero) ? ct(i,j,k,qv_comp)/ct(i,j,k,Rho_comp)
                                                                              : cs(i,j,k,qv_comp)/cs(i,j,k,Rho_comp);
            if (slow && !(wl(i,j,k,comp_in) > zero)) { x[0] += slow(i,j,k); }
            const Real rt = getRhoThetagivenP(d(i,j,k,4) + x[1], qv);
            wl(i,j,k,comp_un)  = x[2];
            wl(i,j,k,comp_rt)  = rt;
            wl(i,j,k,comp_rho) = rt * (one + RvoRd*qv)/(one + qv) / (d(i,j,k,3) + x[0]);
            wl(i,j,k,comp_ratio) = wl(i,j,k,comp_rho) / cs(IntVect(i,j,k)+en,Rho_comp);
        });
    }
}
#endif
