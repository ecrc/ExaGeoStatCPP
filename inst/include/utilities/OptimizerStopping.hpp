#ifndef EXAGEOSTAT_OPTIMIZER_STOPPING_HPP
#define EXAGEOSTAT_OPTIMIZER_STOPPING_HPP

#include <nlopt.hpp>

namespace exageostat::utilities {
// BOBYQA's likelihood tolerance alone does not terminate a flat objective:
// its ftol check is reached on improving steps. Also terminate when the
// trust-region search reaches a small relative parameter step. Do not count
// unchanged trial likelihoods as independent evidence of convergence.
inline void ConfigureMLEStopping(nlopt::opt &optimizer, double likelihoodTolerance,
                                 int maximumEvaluations) {
    optimizer.set_ftol_abs(likelihoodTolerance);
    optimizer.set_xtol_rel(1e-8);
    optimizer.set_maxeval(maximumEvaluations);
}
}
#endif
