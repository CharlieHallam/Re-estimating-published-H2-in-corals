# Re-estimating Published Heritability (H²) Estimates in Corals

Independent research project (University of Queensland, 2026) re-analysing broad-sense heritability
(H²) estimates from six published coral studies (Dixon 2015, Jury 2019, Kenkel 2015, Manzello 2019,
Muller 2021, Zhang 2019) to test whether published H² values reliably predict coral adaptive potential
to climate change.

**Finding:** published H² estimates systematically omit fixed-effect variance (V_F) from the phenotypic
variance (V_P) denominator, inflating apparent heritability. Recalculating V_P to include V_F reduced
H² across all 22 re-estimated trait-level estimates — two by 27–43% — suggesting coral adaptive
potential is overestimated in the current literature.

## Method
- Re-ran published models in R (`lmer`/`glmer`/`MCMCglmm`), extracting V_F as the variance of
  fixed-effect predictions.
- Corrected V_P by adding V_F: `V_P_corrected = V_G + V_E + V_R + V_F`.
- 22 broad-sense H² estimates recalculated across 6 studies (4 further studies excluded — pedigree
  data unavailable or model incompatibility).
- See `Results.R` / `Results.xlsx` for the consolidated comparison, `Figure1_Scatter.png` for
  corrected vs. uncorrected H² across all estimates, `Figure2_BarChart.png` for the scale of the
  correction by study and trait.

## Result
Published H² estimates show a consistent trend toward inflation — suggesting coral adaptive potential
may currently be overestimated in the literature. Presented to a panel of associate professors,
University of Queensland, 2026.

Supervised by Katrina McGuigan, School of the Environment, University of Queensland.
