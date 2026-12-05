## R CMD check results

0 errors | 0 warnings | 0 notes

## Resubmission / Fix for CRAN check warning

* Fixed the `-Wdeprecated-declarations` warning in `src/svdEigen.cpp` reported on `r-devel-linux-x86_64-fedora-gcc` under `RcppEigen >= 0.5.0` (Eigen 5.0.1) by specifying `Eigen::BDCSVD` computation options as a class template parameter when `EIGEN_VERSION_AT_LEAST(5, 0, 0)`, while preserving backward compatibility with Eigen 3.4.
* Verified locally against both `RcppEigen 0.3.4.0.2` (Eigen 3.4.0) and `RcppEigen 0.5.0.1-1` (Eigen 5.0.1).
* Verified on win-builder (`R Under development`, `2026-11-17 r90926 ucrt`): `Status: OK` (0 errors | 0 warnings | 0 notes).
