Pouliquen_2015_mepolizumab_dose_response <- function() {
  description <- "Non-linear 3-parameter inhibition Imax dose-response model of the week-12 (day 84) change from baseline in log10 blood eosinophil count after three every-4-week mepolizumab doses in adults with eosinophilic asthma (Pouliquen 2015, Figure 5). Algebraic landmark model (no PK, no time course): R = beta * log10(baseline GI/L) + Imax * D / (D + ID50), with D the SC or SC-equivalent dose per administration (75 mg IV counted as 100 mg SC). The output is the predicted week-12 blood eosinophil count. Fitted by least squares in SAS without random effects; the residual variance is not reported, so the model is typical-value only."
  reference <- "Pouliquen IJ, Kornmann O, Barton SV, Price JA, Ortega HG. Characterization of the relationship between dose and blood eosinophil response following subcutaneous administration of mepolizumab. Int J Clin Pharmacol Ther. 2015;53(12):1015-1027. doi:10.5414/CP202446"
  vignette <- "Pouliquen_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "10^9 cells/L")

  covariateData <- list(
    EOS = list(
      description = "Baseline blood eosinophil count (time-fixed per subject)",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters as Bl = log10 of the baseline count in GI/L, log10(EOS / 1000), uncentred (Figure 5 caption: 'Bl = Baseline log10 blood eosinophils (mean across all dose groups = -0.36)'). The uncentred form is confirmed by the minimal proportion remaining, 10^(-0.84 * -0.36 - 1.27) = 0.11, which matches the Results.",
      source_name = "Bl (baseline log10 blood eosinophils, GI/L)"
    ),
    DOSE_MEPOLIZUMAB_MG = list(
      description = "Mepolizumab dose per administration of the subject's arm, in mg, as an SC or SC-equivalent dose",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Figure 5 caption: 'D = Dose (mg) (SC or SC dose equivalent)' and '75 mg IV assumed to equate to 100 mg SC within model' (Methods: absolute SC bioavailability assumed 75%). Doses in the study: 12.5, 125 and 250 mg SC and 75 mg IV (D = 100), each given every 4 weeks for 3 doses.",
      source_name = "D"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    age_range = "18-63 years",
    age_median = "mean 42.3 years",
    weight_range = "42.0-160.0 kg",
    weight_median = "mean 75.5 kg",
    sex_female_pct = 53,
    race_ethnicity = c(White = 94, Black = 3, Asian = 3),
    disease_state = "Adults with asthma on stable inhaled corticosteroid (+/- LABA), FEV1 45-90% predicted, and blood eosinophils > 300 cells/uL (>= 200 cells/uL in 4 subjects after a protocol amendment)",
    dose_range = "Mepolizumab 12.5, 125 or 250 mg SC or 75 mg IV every 4 weeks for 3 doses",
    regions = "Estonia, France, Germany, USA (11 centres)",
    notes = "Phase IIa study NCT01366521 (Pouliquen 2015 Table 1). Fitted to the change from baseline in log10 blood eosinophils at week 12 (day 84) across all four arms; zero counts were imputed as half the minimum value before log transformation (Figure 5 caption). Analyses in SAS 9.1.3 / 9.2."
  )

  ini({
    # Figure 5 caption: R = beta * Bl + D * Imax / (D + ID50); 'Response at zero
    # dose was assumed to be zero' (Methods), so there is no free intercept.
    e0 <- fixed(0); label("Intercept of the week-12 change from baseline in log10 blood eosinophils; log10 of a ratio (unitless)") # Methods 'Blood eosinophils dose response': response at zero dose assumed zero; 3-parameter model (beta, Imax, ID50)
    cov_eos_e0 <- -0.84; label("Coefficient of baseline log10 blood eosinophils on the intercept, beta (unitless)") # Figure 5 caption 'beta ... (estimate: -0.84; 95% CI: (-1.14 - -0.55))'
    imax <- -1.27; label("Maximal change from baseline in log10 blood eosinophils at week 12, Imax; log10 of a ratio (unitless)") # Figure 5 caption 'Imax ... (estimate: -1.27; 95% CI: (-1.43 to -1.11))'
    led50 <- log(11.02); label("Log of the SC dose inducing half the maximal drug effect, ID50 (mg)") # Figure 5 caption 'ID50 ... (estimate: 11.02; 95% CI: (5.19 - 16.85))'; Abstract/Results ID50 11 mg, ID90 99 mg
  })

  model({
    ed50 <- exp(led50)
    bl_log10 <- log10(EOS / 1000)

    # Change from baseline in log10 blood eosinophils at week 12 (day 84)
    eos_log10_cfb <- e0 + cov_eos_e0 * bl_log10 +
      imax * DOSE_MEPOLIZUMAB_MG / (DOSE_MEPOLIZUMAB_MG + ed50)

    # Predicted week-12 blood eosinophil count (GI/L)
    blood_eosinophils <- (EOS / 1000) * 10^eos_log10_cfb
  })
}
