# Global test tolerance standard for mostr.
#
# Use the tightest tolerance that reflects the numerical relationship between
# the quantities being compared:
#
# - `MOSTR_TOL_EXACT` (1e-14): identical-algorithm matches against an external
#   reference using the exact same fitted coefficients (e.g.,
#   `Hmisc::soprobMarkovOrdm()`).
# - `MOSTR_TOL_INTERNAL` (1e-12): identical-algorithm internal consistency
#   checks, such as compiled C++ vs. pure-R engines or equivalent package
#   entry points operating on the same fit.
#
# Any test that uses a looser tolerance than these defaults MUST include an
# inline comment explaining why the discrepancy exists (for example, different
# optimizer convergence criteria across packages, finite-difference Hessian or
# Jacobian step error, or Monte Carlo noise).

MOSTR_TOL_EXACT <- 1e-14
MOSTR_TOL_INTERNAL <- 1e-12
