# Apples-with-Apples comparison

Cross-formulation results from `bin/nrtest` (`test_awa.f90`) with identical
numerics: RK4, `fd_order = 4`, domain length 1, wavenumber \(k = 2\pi\).

Tolerances below are the acceptance thresholds used by the unit tests (just
above the measured L2 errors on these grids).

## One-crossing / short-run table

| Benchmark | BSSN | Z4c | CCZ4 | GHG |
|-----------|------|-----|------|-----|
| Gauge wave (\(t=0.5\), \(A=0.01\)) | \(8.9\times10^{-7}\) | \(1.39\times10^{-6}\) | \(1.4\times10^{-6}\) | \(7.4\times10^{-7}\) |
| Shifted gauge wave (\(t=0.25\), \(\beta^x=0.05\)) | \(2.2\times10^{-7}\) | \(3.51\times10^{-7}\) | \(3.51\times10^{-7}\) | \(4.6\times10^{-7}\) |
| Linearised gauge wave (\(A=10^{-4}\)) | \(2.1\times10^{-9}\) | \(3.34\times10^{-9}\) | \(3.34\times10^{-9}\) | \(4.4\times10^{-9}\) |
| Linear wave (\(g_{zz}\), one crossing) | \(3.8\times10^{-13}\) | \(3.7\times10^{-13}\) | \(3.7\times10^{-13}\) | \(3.7\times10^{-13}\) |
| Expanding Gowdy (\(t=1\to1.1\)) | \(5.4\times10^{-6}\) | \(2.29\times10^{-6}\) | \(1.6\times10^{-6}\) | \(2.54\times10^{-6}\) |

Gauge-wave runs use harmonic slicing (\(\partial_t\alpha = -\alpha^2 K\)) with a
frozen shift. Linear-wave and Gowdy use frozen / prescribed lapse as in
`test_awa.f90`.

## Long gauge-wave robustness

`test_awa_gauge_wave_long` evolves the gauge wave for many light crossings on
an \(n_x=16\) grid and checks that the L2 error stays finite and does not
grow by more than a factor of 20 relative to a one-crossing run.

- Default in `make test`: **10 crossings** (unit-test budget).
- Overnight robustness: set `NR_AWA_NCROSS=1000` (see
  [`scripts/run_awa_long.sh`](../scripts/run_awa_long.sh)).

## FLRW matter

From the standalone FLRW suite (`test_flrw.f90`), error in \(a\) at
\(a_\mathrm{final}=4\):

| | BSSN | Z4c | CCZ4 | GHG |
|---|------|-----|------|-----|
| Dust | \(6.1\times10^{-7}\) | \(6.9\times10^{-7}\) | \(1.67\times10^{-6}\) | \(9.8\times10^{-6}\) |
| Radiation | \(4.3\times10^{-6}\) | \(4.23\times10^{-6}\) | \(4.23\times10^{-6}\) | \(4.68\times10^{-5}\) |

All four formulations are kept until the full investigation (including
Phantom-coupled runs and moving punctures) is finished.
