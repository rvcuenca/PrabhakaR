#ifndef PRABHAKAR_RADIAL_BRIDGE_H
#define PRABHAKAR_RADIAL_BRIDGE_H
#include <flint/arb.h>

// Internal C++ interface. All 30 output balls must already be initialized.
// Strata 0..4: Gaussian, Student, linked, beta, ordinary. The caller proves
// the exact source lies on its stated canonical stratum. Inputs may be balls.
// Only active tangential derivatives are defined. See pnd9013::radial in core.cpp.
namespace pnd9013 {
void reset_radial_plan() noexcept;
bool radial(arb_ptr out, arb_srcptr rho, arb_srcptr u, arb_srcptr v,
            arb_srcptr q, int d, int stratum, int order, slong bits,
            int max_terms, int& work, const char*& method, bool region=false);
}
#endif
