# PSBT bundle applicability check (08-Sep-2026 11:33:36)
EngineOpts: (engine defaults) | interior subchannel D = 11.78 mm, bundle D_h = 9.70 / 9.98 / 9.44 mm (5x5, 6x6, thimble), L = 3.658 m, F_r = 1.106 / 1.111 / 1.091 (A, B, D)
training box: P 0.43..18.00 MPa, G 328..8916 kg/m2s, D 5.4..28.3 mm, L 0.06..7.00 m, hIn 45..2478 kJ/kg

## M1 hot subchannel, no mixing
| series | assembly | n | meas mean [MW] | engine mean [MW] | ratio of means | MARE (KO identified) | ratio (min..max) | MARE (engine ordered, bound) | rank agreement | LCB below measured | participants MARE (ratio) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | A0 5x5 uniform radial A | 9 | 4.16 | 3.41 | 0.821 | 17.4% | 0.83 (0.59..1.01) | 17.5% | 0.56 | 1.00 | 6.1% (1.03) |
| 02 | A2 5x5 uniform radial A | 11 | 3.76 | 3.85 | 1.023 | 34.1% | 1.18 (0.67..2.51) | 19.9% | 0.09 | 0.82 | 15.5% (0.95) |
| 03 | A3 6x6 uniform radial D | 8 | 6.20 | 4.33 | 0.698 | 28.2% | 0.72 (0.54..0.92) | 28.7% | 0.25 | 1.00 | 11.4% (0.89) |
| 04 | A4 5x5 cosine radial A | 11 | 3.61 | 2.42 | 0.672 | 36.7% | 0.73 (0.44..1.28) | 30.4% | 0.27 | 1.00 | 11.1% (0.93) |
| 08 | A8 5x5 thimble cosine radial B | 13 | 3.32 | 2.43 | 0.730 | 27.6% | 0.74 (0.61..1.07) | 26.9% | 0.69 | 1.00 | 9.1% (0.97) |
| 13 | A4 (series 13) 5x5 cosine radial A | 12 | 3.61 | 2.32 | 0.644 | 35.7% | 0.64 (0.53..0.76) | 35.9% | 0.33 | 1.00 | 9.1% (0.92) |
| all | | 64 | | | | 30.5% | 0.81 | 26.9% | 0.38 | 0.97 | 10.4% (0.95) |

M1 applicability score max 0.002 (0 = inside the tube training box), cases with score > 0: 1; cases with G < 600 kg/m2s: 6 (ratios [1.78 2.51 0.81 1.26 1.28 0.76])

## M2 bundle average D_h, hot rod
| series | assembly | n | meas mean [MW] | engine mean [MW] | ratio of means | MARE (KO identified) | ratio (min..max) | MARE (engine ordered, bound) | rank agreement | LCB below measured | participants MARE (ratio) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | A0 5x5 uniform radial A | 9 | 4.16 | 3.15 | 0.756 | 23.8% | 0.76 (0.54..0.93) | 23.9% | 0.56 | 1.00 | 6.1% (1.03) |
| 02 | A2 5x5 uniform radial A | 11 | 3.76 | 3.55 | 0.943 | 30.8% | 1.09 (0.62..2.31) | 16.1% | 0.09 | 0.82 | 15.5% (0.95) |
| 03 | A3 6x6 uniform radial D | 8 | 6.20 | 4.03 | 0.651 | 33.0% | 0.67 (0.50..0.85) | 33.5% | 0.25 | 1.00 | 11.4% (0.89) |
| 04 | A4 5x5 cosine radial A | 11 | 3.61 | 2.23 | 0.619 | 38.8% | 0.67 (0.41..1.18) | 35.7% | 0.27 | 1.00 | 11.1% (0.93) |
| 08 | A8 5x5 thimble cosine radial B | 13 | 3.32 | 2.20 | 0.662 | 32.5% | 0.67 (0.56..0.97) | 32.8% | 0.69 | 1.00 | 9.1% (0.97) |
| 13 | A4 (series 13) 5x5 cosine radial A | 12 | 3.61 | 2.13 | 0.592 | 40.9% | 0.59 (0.49..0.70) | 41.1% | 0.33 | 1.00 | 9.1% (0.92) |
| all | | 64 | | | | 33.7% | 0.74 | 30.8% | 0.38 | 0.97 | 10.4% (0.95) |

## M3 bundle average D_h, average rod
| series | assembly | n | meas mean [MW] | engine mean [MW] | ratio of means | MARE (KO identified) | ratio (min..max) | MARE (engine ordered, bound) | rank agreement | LCB below measured | participants MARE (ratio) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | A0 5x5 uniform radial A | 9 | 4.16 | 3.48 | 0.837 | 16.3% | 0.84 (0.60..1.03) | 15.9% | 0.56 | 1.00 | 6.1% (1.03) |
| 02 | A2 5x5 uniform radial A | 11 | 3.76 | 3.93 | 1.043 | 34.9% | 1.21 (0.69..2.56) | 20.7% | 0.09 | 0.82 | 15.5% (0.95) |
| 03 | A3 6x6 uniform radial D | 8 | 6.20 | 4.40 | 0.710 | 26.9% | 0.73 (0.55..0.93) | 27.5% | 0.25 | 1.00 | 11.4% (0.89) |
| 04 | A4 5x5 cosine radial A | 11 | 3.61 | 2.47 | 0.685 | 36.2% | 0.74 (0.46..1.30) | 28.9% | 0.27 | 1.00 | 11.1% (0.93) |
| 08 | A8 5x5 thimble cosine radial B | 13 | 3.32 | 2.45 | 0.736 | 27.2% | 0.75 (0.62..1.07) | 26.4% | 0.69 | 1.00 | 9.1% (0.97) |
| 13 | A4 (series 13) 5x5 cosine radial A | 12 | 3.61 | 2.36 | 0.655 | 34.7% | 0.65 (0.54..0.77) | 34.8% | 0.33 | 1.00 | 9.1% (0.92) |
| all | | 64 | | | | 29.9% | 0.82 | 26.1% | 0.38 | 0.97 | 10.4% (0.95) |

## M4 hot subchannel, full mixing
| series | assembly | n | meas mean [MW] | engine mean [MW] | ratio of means | MARE (KO identified) | ratio (min..max) | MARE (engine ordered, bound) | rank agreement | LCB below measured | participants MARE (ratio) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 00 | A0 5x5 uniform radial A | 9 | 4.16 | 3.56 | 0.857 | 14.9% | 0.86 (0.61..1.05) | 13.9% | 0.56 | 1.00 | 6.1% (1.03) |
| 02 | A2 5x5 uniform radial A | 11 | 3.76 | 4.02 | 1.068 | 36.4% | 1.24 (0.70..2.62) | 22.4% | 0.09 | 0.82 | 15.5% (0.95) |
| 03 | A3 6x6 uniform radial D | 8 | 6.20 | 4.49 | 0.724 | 25.5% | 0.75 (0.56..0.95) | 26.0% | 0.25 | 1.00 | 11.4% (0.89) |
| 04 | A4 5x5 cosine radial A | 11 | 3.61 | 2.52 | 0.700 | 35.7% | 0.76 (0.46..1.33) | 27.6% | 0.27 | 1.00 | 11.1% (0.93) |
| 08 | A8 5x5 thimble cosine radial B | 13 | 3.32 | 2.54 | 0.763 | 25.7% | 0.78 (0.63..1.12) | 24.3% | 0.69 | 1.00 | 9.1% (0.97) |
| 13 | A4 (series 13) 5x5 cosine radial A | 12 | 3.61 | 2.42 | 0.671 | 33.1% | 0.67 (0.55..0.78) | 33.2% | 0.33 | 1.00 | 9.1% (0.92) |
| all | | 64 | | | | 29.1% | 0.84 | 25.0% | 0.38 | 0.97 | 10.4% (0.95) |

## Leave one series out bundle transfer factor
Factor = geometric mean of measured/predicted on the other series (all others, or the other cosine series); applied to the held out series.
| mapping | held out | factor (all others) | MARE after | mean ratio after | LCB x factor below measured | factor (cosine others) | MARE after |
|---|---|---|---|---|---|---|---|
| M1 hot subchannel, no mixing | 00 | 1.319 | 14.1% | 1.09 | 1.00 | NaN | NaN% |
| M1 hot subchannel, no mixing | 02 | 1.407 | 67.5% | 1.67 | 0.36 | NaN | NaN% |
| M1 hot subchannel, no mixing | 03 | 1.290 | 17.2% | 0.93 | 1.00 | NaN | NaN% |
| M1 hot subchannel, no mixing | 04 | 1.277 | 29.6% | 0.93 | 0.82 | 1.457 | 27.4% |
| M1 hot subchannel, no mixing | 08 | 1.290 | 15.5% | 0.96 | 0.85 | 1.508 | 15.9% |
| M1 hot subchannel, no mixing | 13 | 1.252 | 19.5% | 0.80 | 1.00 | 1.404 | 10.8% |
| M4 hot subchannel, full mixing | 00 | 1.266 | 14.2% | 1.09 | 1.00 | NaN | NaN% |
| M4 hot subchannel, full mixing | 02 | 1.350 | 67.7% | 1.67 | 0.36 | NaN | NaN% |
| M4 hot subchannel, full mixing | 03 | 1.236 | 17.3% | 0.92 | 1.00 | NaN | NaN% |
| M4 hot subchannel, full mixing | 04 | 1.224 | 30.0% | 0.93 | 0.82 | 1.396 | 27.9% |
| M4 hot subchannel, full mixing | 08 | 1.239 | 15.3% | 0.96 | 0.85 | 1.448 | 16.2% |
| M4 hot subchannel, full mixing | 13 | 1.201 | 19.6% | 0.80 | 1.00 | 1.346 | 10.8% |

## Participant coverage grouping (Table AII-1 read by cell position + legend styles; M1 mapping)
| series | groups (sizes) | figure consistent with table | group constrained MARE, engine / Katto and Ohno ordering | identified cases |
|---|---|---|---|---|
| 04 | 3 ([4 6 1]) | 1 | 33.1% / 36.6% | 04-2220 |
| 08 | 3 ([3 1 9]) | 1 | 28.3% / 29.0% | 08-5220 |
| 13 | 1 (12) | 0 | NaN% / NaN% |  |

| identified case | G [kg/m2s] | measured [MW] | engine [MW] | engine / measured | LCB / measured |
|---|---|---|---|---|---|
| 04-2220 | 581 | 2.04 | 2.56 | 1.26 | 0.93 |
| 08-5220 | 575 | 1.20 | 1.42 | 1.18 | 0.88 |
