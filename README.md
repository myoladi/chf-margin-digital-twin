# chf-margin-digital-twin

Profile aware conservative critical heat flux (CHF/DNB) margin monitoring under
nonuniform axial power, with a flux based digital twin demonstrator.

This repository is the supplementary code for the manuscript:

> M. Yoladi, *Profile Aware Conservative Critical Heat Flux Margin Monitoring
> under Nonuniform Axial Power Using a Flux Based Digital Twin Demonstrator*,
> Progress in Nuclear Energy (accepted for publication).

## Method (revised backbone)

1. **Base model.** A log linear CHF model fitted on the uniform heating
   envelope, blended in log space into the Katto and Ohno correlation outside
   its sampled support (`fitBlendedLogLinearCHF.m`, `fitAnchoredLogLinearCHF.m`,
   `kattoOhnoCHF.m`; `bowringCHF.m` and `ciseCHF.m` are available as
   alternative anchors).
2. **Physics prior.** The mean of the Tong memory correction d_F and the full
   classical shape correction d_S (`addTongMemoryColumn.m`, `tongFFactorCHF.m`,
   `tongFFactor.m`, `fitLocalCHF.m`, `heatBalanceQuality.m`, `iapwsSat.m`) is
   subtracted from the residual target; the engine computes it itself when a
   table does not carry the columns.
3. **Residual.** A Gaussian process on the axial profile descriptors (peaking,
   skew, nonuniformity), gated by support box scores in the operating space and
   in the profile space (`applicabilityScore.m`, `profileApplicabilityScore.m`).
4. **Conservative bound.** A split conformal lower bound
   (`calibrateConservativeCHFBound.m`, `conservativeCHFBound.m`) and a likelihood
   ratio weighted recalibration under covariate shift
   (`weightedConservativeCHFBound.m`).
5. **Audits.** Leave one regime out (`runDomainOutAudit.m`) and conformal shift
   (`runConformalShiftAudit.m`) audits, the classical F factor comparison
   (`run_r2_ffactor_comparison.m`), the backbone development loop
   (`run_r3_anchor_loop.m`, `run_r3_prior_variants.m`, log in
   `results/r3_karpathy_log.md`) and its leakage free confirmation
   (`run_r3_confirm.m`, `results/r3_confirm.md`).
6. **Bundle transfer check.** `run_r3_bundle_psbt.m` maps the engine to the hot
   subchannel of the OECD/NRC PSBT steady state DNB exercise cases. Its three
   input files (`data/psbt/`: test conditions, exercise case identities, and the
   measured power sets read from the vector graphics of the results report) are
   **not redistributed**; `extract_psbt_public.py` regenerates them from the two
   public benchmark reports (Volume I specification, 2012, and Volume III
   results, NEA/NSC/R(2015)7, both free downloads from www.oecd-nea.org).
   `extract_psbt_public.py` also reads the participant coverage of Table AII-1
   (by cell position) and maps marker styles to participants through the figure
   legend, which the harness uses to group cases and clusters by participant set
   (partial case identification). `results/` holds the comparison tables
   (aggregate statistics only).
7. **Transient demonstrator.** `transientCHFMargin.m` (with the fuel and
   cladding thermal lag) and `makeIndividualFigures.m`, which regenerates every
   manuscript figure.

## Requirements

- **MATLAB** R2025b with the Statistics and Machine Learning Toolbox.
- **Python 3.9+** *only* for `extract_psbt_public.py`, which regenerates the
  PSBT inputs, with `pymupdf`. Not needed for the rest of the analysis.

## Data

The tube CHF datasets are **not** redistributed here. They are the digitized
OECD/NEA CHF benchmark Phase II subsets released on Zenodo:

> doi:10.5281/zenodo.15691382 (CC BY 4.0)

Download them and point the `dataDir` variable of `loadCHFDataset.m` and of the
`run_*.m` / `make*.m` scripts to your local copy (the scripts expect
`uniform.xml` and `nonuniform.xml` under `data/raw`). The PSBT inputs are regenerated from the public benchmark reports with
`extract_psbt_public.py` (Section 2.13 of the manuscript); the original measured
data remain subject to the NEA data agreement and are not redistributed here.

## Tests

Run `runtests(pwd)` in MATLAB from the repository root: 50 unit tests.

## License

Apache License 2.0 (see `LICENSE` and `NOTICE`).
