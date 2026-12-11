MLE stopping regression checks
==============================

Both runtime solvers configure BOBYQA through `utilities/OptimizerStopping.hpp`.
The existing physical absolute log-likelihood tolerance is unchanged. A relative
parameter-step tolerance of `1e-8` lets BOBYQA terminate with `XTOL_REACHED` when
its trust region contracts on a flat or numerically rounded likelihood surface.
A single non-improving trial is not treated as convergence. This is a local
stopping criterion, not evidence of global optimality. `MAXEVAL_REACHED` remains
a capped fit, distinct from `FTOL_REACHED` and `XTOL_REACHED`.

`TestOptimizerStopping.cpp` exercises constant, smoothly improving and rounded
objectives with heterogeneous parameter scales, plus a one-evaluation cap.
Run the existing Catch2 test executable with `[optimizer]` to select these cases.
The same shared helper was additionally validated against NLopt 2.8.0 and an
isolated PaRSEC real-data test on Shaheen; see the experiment evidence directory
`outputs/MLE-Stopping-20261211` in the working workspace.
