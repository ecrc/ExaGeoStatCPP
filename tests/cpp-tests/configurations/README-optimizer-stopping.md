MLE stopping regression checks
==============================

Both runtime solvers configure BOBYQA through `utilities/OptimizerStopping.hpp`.
The helper keeps the configured absolute log-likelihood tolerance and maximum
likelihood-evaluation budget. Relative and absolute parameter tolerances are
explicitly zero, including when an optimizer instance is reused. There is no
parameter-change convergence criterion.

For the MX reruns, `--tolerance=9 --max_mle_iterations=2000` means an absolute
LLH tolerance of 1e-9 and at most 2,000 objective evaluations. Matrix accuracy
(e.g. 1e-6) remains independent. Rebuild ExaGeoStatCPP after pulling this change.
No HiCMA-X precision configuration is changed.

The LLH tolerance is evaluated by BOBYQA on its accepted progress, not simply
between the last two trial evaluations. Failures can still distort the search.
Disabling parameter tolerances does not guarantee the Dense optimum or force a
numerically unstable objective to attain the LLH tolerance. NLopt numerical
errors (including roundoff limitations), forced stops and runtime failures must
remain distinct from converged fits. An evaluation-limit return is capped.

`TestOptimizerStopping.cpp` checks that stale parameter tolerances are cleared,
a smooth likelihood reaches FTOL_REACHED, and a flat likelihood reaches exact
budgets of 1 and 25 evaluations. Run the Catch2 executable with `[optimizer]`.
