Chen_2025_tarlatamab_btsr_cmax <- function() {
  description <- paste(
    "Exposure-efficacy Imax model for BEST TUMOR SIZE RESPONSE (BTSR:",
    "best, i.e. nadir, percent change from baseline in the sum of",
    "target lesion diameters) versus the Cmax, first cycle (CMAX,",
    "ng/mL) in adults with previously treated small cell lung cancer",
    "receiving tarlatamab, pooled from DeLLphi-300 and DeLLphi-301",
    "(Chen 2025, n = 317). BTSR = beta0 - Imax * CMAX / (IC50 + CMAX)",
    "(Chen 2025 Eq. D), with beta0 = 21.2% (tumour growth without",
    "drug), Imax = 55.1% and IC50 = 316 ng/mL, so the high-exposure",
    "plateau is about -33.9%. There is no PK layer and no ODE; exposure",
    "is supplied as a data column. One of 21 models in the",
    "Chen_2025_tarlatamab_* family."
  )
  reference <- paste(
    "Chen P-W, Minocha M, Kong S, Jiang T, Anderson ES, Parkes A, Martinez P,",
    "Houk BE, Lin C-W. Tarlatamab Exposure-Efficacy and Exposure-Safety",
    "Relationships to Inform Dose Selection in Patients with Small Cell Lung",
    "Cancer. Clin Cancer Res. 2025;31(22):4688-4697.",
    "doi:10.1158/1078-0432.CCR-25-2134. PMCID PMC12616239.",
    "Parameters from Supplemental Table 3 (BTSR rows)."
  )
  vignette <- "Chen_2025_tarlatamab_exposure_response"
  units <- list(
    time = "n/a (static per-patient best response; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as a data column)",
    concentration = "nadir_sld_pct_change (best percent change from baseline in the sum of target lesion diameters, %; negative = shrinkage)"
  )

  covariateData <- list(
    CMAX = list(
      description = "Model-predicted maximum serum tarlatamab concentration over the first treatment cycle (Cmax, first cycle)",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplied as data; this model has no PK layer. Chen 2025 Methods:",
        "derived for each patient from the tarlatamab population PK model",
        "of Kong et al. (Clin Pharmacokinet 2025;64:729-41,",
        "doi:10.1007/s40262-025-01499-z) using the actual dosing records.",
        "The paper does not state whether the concentration is total or",
        "free tarlatamab. Enters LINEARLY through the Imax function (not on",
        "the log scale). Units are ng/mL, the units of the EC50 / IC50 rows",
        "of Supplemental Tables 1-3; Figure 6 plots the same metric in",
        "ug/mL. Figure 6 Cmax quartile medians (safety set, n = 412):",
        "0.352, 4.06, 24.9 and 39.4 ug/mL (352, 4060, 24900 and 39400",
        "ng/mL); quartile ranges 0.001-3.27, 3.27-5.45, 5.45-32.6 and",
        "32.6-81.4 ug/mL."
      ),
      source_name = "Cmax, first cycle"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 317L,
    n_studies = 2L,
    age_range = "32-82 years (median 63)",
    weight_range = "35-149 kg (median 73)",
    sex_female_pct = 36.2,
    race_ethnicity = c(White = 69.4, Asian = 24.3, Black = 1.9, Other = 4.4),
    disease_state = "Small cell lung cancer that progressed or recurred after at least one platinum-based regimen (DeLLphi-300) or after two or more prior lines (DeLLphi-301)",
    dose_range = "Tarlatamab IV 0.003-100 mg every 2 weeks and 200 mg every 3 weeks (DeLLphi-300 dose exploration, including one-step, two-step and extended-infusion cycle-1 regimens); 10 or 100 mg every 2 weeks (DeLLphi-301)",
    regions = "Multinational",
    notes = paste(
      "BTSR analysis set (Figure 1): 317 of the 377 efficacy patients,",
      "after excluding 60 patients without a post-screening tumour-size",
      "evaluation. Pooled DeLLphi-300 (phase I, n = 195) and DeLLphi-301",
      "(phase II, n = 217) patients who received at least one dose of",
      "tarlatamab monotherapy and had at least one post-dose",
      "concentration (Chen 2025 Table 1 and Figure 1). Table 1 (n = 412):",
      "64% male; 10.0% ADA-positive at any time; median baseline sum of",
      "target lesion diameters 97 mm (11-643; 61 missing); 26% brain and",
      "40% liver metastases at screening; 67% prior PD-1/PD-L1 therapy;",
      "prior anticancer therapies 1 (13%), 2 (53%), 3 (18%), > 3 (15%)."
    )
  )

  ini({
    # Chen 2025 Supplemental Table 3, BTSR rows; Eq. D, BTSR = beta0 -
    # Imax * PK / (IC50 + PK), selected over the log-linear effect model
    # of Eq. C. All three printed 95% confidence intervals are symmetric
    # on the log scale (for example ln-CI half-widths of 0.93 / 0.93 for
    # beta0 of the Cavg model), so the parameters were estimated on the
    # log scale and are encoded that way.
    le0 <- log(21.2); label("Best percent change from baseline in tumor size without drug effect, beta0 (%)") # Supplemental Table 3 BTSR 'beta0: baseline effect' 21.2, SE 10.9, 95% CI [7.72, 58.3]
    limax <- log(55.1); label("Maximal drug-related reduction in best percent change from baseline, Imax (%)") # Supplemental Table 3 BTSR 'Imax: maximum inhibition from drug effect' 55.1, SE 10.8, 95% CI [37.4, 81.0]
    lic50 <- log(316); label("Cmax, first cycle giving half the maximal reduction, IC50 (ng/mL)") # Supplemental Table 3 BTSR 'IC50' 316 ng/mL, SE 235, 95% CI [73.7, 1350]

    # Eq. D carries a patient subscript on beta0, Imax and IC50, but no
    # between-subject variance or residual error is reported anywhere in
    # the paper or its supplement. The placeholder additive term exists
    # only because rxode2 requires an observation declaration; see the
    # vignette Assumptions and deviations.
    addSd <- fixed(0.001); label("Placeholder additive residual SD on the best percent change from baseline; not reported by the source (%)") # not from source; see vignette Assumptions and deviations
  })

  model({
    e0 <- exp(le0)
    imax <- exp(limax)
    ic50 <- exp(lic50)

    # Chen 2025 Eq. D. Signed: positive = growth, negative = shrinkage.
    nadir_sld_pct_change <- e0 - imax * CMAX / (ic50 + CMAX)

    nadir_sld_pct_change ~ add(addSd)
  })
}
