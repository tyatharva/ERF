#ifndef ERF_HYDROMETEOR_NUMBERS_H_
#define ERF_HYDROMETEOR_NUMBERS_H_

#include "ERF_Constants.H"
#include "ERF_DataStruct.H"
#include "ERF_EOS.H"

/**
 * Number concentrations [#/m^3] for hydrometeors known by their mass alone, as the custom binary
 * files give them.  Without a number, Morrison takes every particle to be of its largest mean size,
 * and it falls out.  Rain, snow and graupel follow N0 exp(-lambda D), with N0 = 8e6 m^-4
 * (Marshall and Palmer), 2e6 exp(0.12 (273.15 - T)) and 4e6 (as WSM6 has them), and densities
 * 997, 100 and 400 kg/m^3; cloud ice has the number of Cooper's nuclei at its temperature.
 */
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void
hydrometeor_numbers_from_mass (int i, int j, int k, const amrex::Array4<amrex::Real>& cons,
                               const MoistureComponentIndices& mi) noexcept
{
    using amrex::Real;
    const Real T    = getTgivenRandRTh(cons(i,j,k,Rho_comp), cons(i,j,k,RhoTheta_comp),
                                       (mi.qv >= 0) ? cons(i,j,k,mi.qv)/cons(i,j,k,Rho_comp) : Real(0));
    const Real cold = amrex::Clamp(Real(273.15) - T, Real(0), Real(60));
    auto number = [&] (int q, int n, Real n0, Real density) {
        if (q < 0 || n < 0) { return; }
        const Real m = cons(i,j,k,q);
        cons(i,j,k,n) = (m > Real(1.e-12)) ? n0 * std::pow(m / (PI * density * n0), Real(0.25)) : Real(0);
    };
    number(mi.qr, mi.nr, Real(8.e6), Real(997));
    number(mi.qs, mi.ns, Real(2.e6)*std::exp(Real(0.12)*cold), Real(100));
    number(mi.qg, mi.ng, Real(4.e6), Real(400));
    if (mi.qi >= 0 && mi.ni >= 0) {
        cons(i,j,k,mi.ni) = (cons(i,j,k,mi.qi) > Real(1.e-12))
                          ? amrex::min(Real(5.e3)*std::exp(Real(0.304)*cold), Real(5.e5)) : Real(0);
    }
}
#endif
