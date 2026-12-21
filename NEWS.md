---
title: NEWS/Changelog for package pvars
subtitle: pvars - VAR Modeling for Heterogeneous Panels
          | CRAN <https://cran.r-project.org/package=pvars> 
          | development repository <https://github.com/Lenni89/pvars>
---
***
# pvars 1.3.0

### Bug Fixes: 
* `as.varx.svars` now rescales the structural impact matrix `B` of SVAR models 
identified by Cholesky decomposition, distance covariances, or Cramer-von Mises 
distance to the least-squares covariance matrix `SIGMA`, whose degrees of freedom 
account for all deterministic and exogenous regressors. Previously, `B` relied on 
the covariance matrix of **svars**, which counts a constant only. Thereby, `B` 
is consistent with its bootstrap counterparts in `sboot.mb`. If the VAR model 
contains further regressors than a constant, the coerced `B` differs from the 
original one in **svars** by a scalar factor.
* `fevd.varx` now calculates the forecast error variance by the model-implied 
covariance matrix `B B'` if all shocks are identified. Previously, the FEVD of 
SVAR models identified by `OMEGA`, e.g. via `id.grt` or `id.iv`, added up to 
less than 100% even under full identification. In accordance with **vars** and 
**svars**, over-identified SVAR models are decomposed by their model-implied 
forecast error variance, too. Under partial identification, `fevd.varx` uses the 
covariance matrix `cov_u` that has been used for the identification of `B`.
* `as.t_D` now removes unrecognized elements from the list `t_D` and keeps the 
recognized ones, as announced by its warning. Previously, it kept the 
unrecognized elements only (such as the misspelled name `t_breaks`) and, after 
the warning, dropped all correctly specified period-specific deterministic 
regressors.

### Features: 
* `id.grt` and `pid.grt` now allow selecting the residual covariance matrix via 
`cov_u`, as in `id.iv` and `pid.iv`. The default `cov_u="OMEGA"` maintains the 
previous results.
* `hd.exact` is a new tool for dynamic analysis in **pvars** that implements 
(exact) historical decomposition of the observed time series.

### Changes or Improvements: 
* `fevd.id` has been renamed into `fevd.varx` to dispatch on the parent class 
'varx' as all other S3 methods. Unidentified VAR models of class 'varx' are 
rejected with an informative error since the FEVD requires orthogonal shocks.
* `as.varx.svars` additionally returns the orthogonal matrix `Q` of the 
identified rotation.
* `plot.svarfevd` now displays the full range of 0 to 100% on the y-axis, also 
if the FEVD do not add up to 100% under partial identification.

***
# pvars 1.2.0

### Features: 
* `pid.iv` and `id.iv` now allow imposing all listed `S2` restrictions on SVD 
results automatically.

### Removed: 
* Unused argument `R0` with misleading documentation has been removed from 
`pid.iv` and `id.iv`.

### Changes or Improvements: 
* Argument `MG_IRF` in `irf.pvarx` and `sboot.pmb` is now set to the recommended 
default `FALSE`.
* Minor improvements to spelling, wording, and notation in the documentation.

***
# pvars 1.1.0

### Documentation: 
* A vignette has been added to the package.

### Features: 
* `rboot.normality` now summarizes the function calls for bootstrapping the test 
distribution, calculating empirical test statistics, and retrieving p-values.

***
# pvars 1.0.0

Initial version for new submission to CRAN. 
