#ifndef EXAGEOSTAT_OPTIMIZER_STOPPING_HPP
#define EXAGEOSTAT_OPTIMIZER_STOPPING_HPP

#include <nlopt.hpp>

namespace exageostat::utilities {
// Stop on likelihood tolerance or the evaluation budget, not parameter changes.
// Explicitly clear both parameter tolerances in case this optimizer is reused.
// NLopt may still report numerical failure or roundoff limitations.
inline void ConfigureMLEStopping(nlopt::opt &optimizer, double likelihoodTolerance,
                                 int maximumEvaluations) {
    optimizer.set_ftol_abs(likelihoodTolerance);
    optimizer.set_xtol_rel(0.0);
    optimizer.set_xtol_abs(0.0);
    optimizer.set_maxeval(maximumEvaluations);
}
}
#endif
