# R3 confirmation (07-Sep-2026 14:25:54)
EngineOpts: 

## Table 3a (random 60/20/20, cal n = 178, test n = 177)
| model | MARE | RMSE | ratio mean | ratio std | unsafe | PICP |
|---|---|---|---|---|---|---|
| base (blended, uniform equivalent) | 17.1% | 3.25e+05 | 1.09 | 0.21 | 0.661 | - |
| profile aware engine | 12.3% | 2.15e+05 | 1.02 | 0.18 | 0.588 | - |
| engine + conformal LCB | - | - | - | - | 0.056 | 0.972 |

In-domain low pressure (P < 6.91 MPa, n = 54): base 12.6% (1.01), engine 12.5% (1.00), LCB unsafe 0.056

## Table 5 engine rows (mean ratio / MARE by peaking tertile; n = 58, 56, 63)
| base | 17.1% | 1.09 | 0.661 | 1.02 / 11.8% | 1.13 / 18.8% | 1.13 / 20.4% |
| engine | 12.3% | 1.02 | 0.588 | 1.01 / 11.4% | 1.04 / 12.3% | 1.00 / 13.0% |
| engine+LCB | 22.1% | 0.79 | 0.056 | 0.79 / 24.4% | 0.81 / 19.3% | 0.78 / 22.5% |

## Table 6 (regime: n, base MARE, engine MARE, engine bias, LCB unsafe)
| subcooled DNB | 18 | 28.7% | 11.4% | 1.07 | 0.056 |
| low quality DNB | 39 | 12.8% | 6.2% | 1.03 | 0.000 |
| high quality dryout | 120 | 16.7% | 14.4% | 1.01 | 0.075 |

## Table 3b (priors recomputed per split)
| split | n | base MARE | engine MARE | dMARE | engine bias | engine unsafe |
|---|---|---|---|---|---|---|
| random (reference) | 178 | 17.2% | 12.5% | +4.7 | 1.03 | 0.60 |
| pressure-low-out | 275 | 14.3% | 14.2% | +0.1 | 0.91 | 0.20 |
| pressure-mid-out | 314 | 16.1% | 13.5% | +2.6 | 1.04 | 0.64 |
| pressure-high-out | 299 | 22.8% | 16.9% | +5.9 | 1.06 | 0.62 |
| peaking-low-out | 274 | 13.4% | 14.4% | -1.0 | 1.02 | 0.57 |
| peaking-mid-out | 300 | 14.4% | 14.0% | +0.4 | 0.98 | 0.48 |
| peaking-high-out | 314 | 23.1% | 20.3% | +2.9 | 1.13 | 0.75 |
| massflux-low-out | 294 | 22.3% | 21.0% | +1.3 | 1.16 | 0.78 |
| massflux-mid-out | 297 | 12.5% | 11.8% | +0.7 | 0.98 | 0.47 |
| massflux-high-out | 297 | 20.5% | 20.9% | -0.4 | 1.07 | 0.49 |
| profile-inlet-peaked-out | 194 | 19.9% | 18.6% | +1.2 | 1.06 | 0.62 |
| profile-mid-out | 554 | 14.4% | 14.4% | -0.1 | 0.97 | 0.38 |
| profile-outlet-peaked-out | 140 | 24.7% | 21.3% | +3.3 | 1.16 | 0.76 |
grouped mean: base 18.2%, engine 16.8%, engine better on 9/12

## Table 4
| split | point unsafe | LCB unsafe | verdict | weighted LCB unsafe | no support | nEff | weighted verdict |
|---|---|---|---|---|---|---|---|
| random (reference) | 0.59 | 0.101 | requires local recalibration | 0.101 | 0.00 | 134 | requires local recalibration |
| pressure-low-out | 0.18 | 0.011 | calibrated | NaN | 1.00 | 66 | no calibration support |
| pressure-mid-out | 0.63 | 0.035 | calibrated | NaN | 1.00 | 67 | no calibration support |
| pressure-high-out | 0.64 | 0.040 | calibrated | NaN | 1.00 | 61 | no calibration support |
| peaking-low-out | 0.48 | 0.055 | marginal | 0.033 | 0.22 | 19 | calibrated |
| peaking-mid-out | 0.31 | 0.010 | calibrated | 0.000 | 0.41 | 14 | calibrated |
| peaking-high-out | 0.75 | 0.185 | requires local recalibration | 0.033 | 0.23 | 25 | calibrated |
| massflux-low-out | 0.79 | 0.177 | requires local recalibration | NaN | 1.00 | 6 | no calibration support |
| massflux-mid-out | 0.48 | 0.010 | calibrated | 0.013 | 0.00 | 93 | calibrated |
| massflux-high-out | 0.49 | 0.081 | marginal | NaN | 1.00 | 13 | no calibration support |
| profile-inlet-peaked-out | 0.62 | 0.077 | marginal | 0.036 | 0.14 | 23 | calibrated |
| profile-mid-out | 0.38 | 0.051 | marginal | 0.000 | 0.50 | 20 | calibrated |
| profile-outlet-peaked-out | 0.76 | 0.150 | requires local recalibration | 0.043 | 0.00 | 95 | calibrated |
