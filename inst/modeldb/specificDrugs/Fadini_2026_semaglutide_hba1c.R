Fadini_2026_semaglutide_hba1c <- function() {
  description <- paste0(
    "Emax exposure-response model for the change from baseline in HbA1c ",
    "(percentage points) against the estimated average steady-state ",
    "plasma concentration of oral semaglutide in real-world adults with ",
    "type 2 diabetes (Fadini 2026, single-centre retrospective cohort, ",
    "3/7/14 mg once daily). Closed form with no baseline term: ",
    "dHbA1c = Emax * eCavg / (EC50 + eCavg), Emax = -0.8 percentage ",
    "points (a ceiling on the reduction) and EC50 = 3.4 nmol/L, fitted ",
    "to all visits of all patients pooled (Results 'Exposure and ",
    "Glycaemic Improvement' and Figure 2A, red curve). There is no PK ",
    "layer and no ODE: exposure enters as the covariate CAV (nmol/L). ",
    "Fadini 2026 never measured semaglutide; it computed CAV at each ",
    "visit from the prescribed dose, body weight, sex, Asian ethnicity ",
    "and upper GI tract disorders with an algebraic formula taken from ",
    "Overgaard 2021 (Methods 'Definition of Exposure'), reproduced in ",
    "the vignette. No between-subject variability or residual error was ",
    "reported, so the model is typical-value only. Companion models ",
    "from the same paper: Fadini_2026_semaglutide_weight (percent ",
    "body-weight change) and Fadini_2026_semaglutide_gi_ae (probability ",
    "of a GI side effect)."
  )
  reference <- paste(
    "Fadini GP, Morieri ML, Boscaro C, Bonora BM, Cignarella A.",
    "Estimated Oral Semaglutide Exposure Has Distinct Relationships With",
    "Glycaemic Response, Weight Loss and Gastrointestinal Tolerability.",
    "Diabetes Obes Metab. 2026. doi:10.1111/dom.70840.",
    "The exposure formula Fadini 2026 used to compute CAV is from",
    "Overgaard RV, et al. Cell Rep Med. 2021;2(9):100387",
    "(doi:10.1016/j.xcrm.2021.100387), which is not part of this file.",
    sep = " "
  )
  vignette <- "Fadini_2026_semaglutide"
  units <- list(
    time = "n/a (exposure-response fit pooled over visits; the model carries no time term)",
    dosing = "n/a (no dose events; exposure enters as the covariate CAV in nmol/L)",
    concentration = "hba1ccfb (change from baseline in HbA1c, percentage points; negative is an improvement)"
  )

  covariateData <- list(
    CAV = list(
      description = paste(
        "Estimated average steady-state plasma concentration of oral",
        "semaglutide at the prescribed once-daily dose (eCavg)."
      ),
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Fadini 2026 computed this per visit, without measuring",
        "semaglutide, as 1.2233 * dose (mg) * 0.814^male * 1.1^Asian *",
        "1.13^(upper GI tract disorder) * (body weight / 85 kg)^-0.636",
        "(Methods 'Definition of Exposure', from Overgaard 2021), using",
        "the dose prescribed at that visit and the weight measured at",
        "it. In nlmixr2lib covariate names that is",
        "1.2233 * dose * 0.814^(1 - SEXF) * 1.1^RACE_ASIAN *",
        "1.13^(upper GI disorder) * (WT / 85)^-0.636; the vignette",
        "implements it. Observed range in the cohort roughly 2-24",
        "nmol/L (Figure 1B). The nmol/L scale is the one the EC50 is",
        "printed in. Set to 0 off treatment, which gives zero change."
      ),
      source_name = "eCavg"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 256L,
    n_studies = 1L,
    age_mean = "65.6 years (SD 11.7)",
    weight_mean = "84.6 kg (SD 16.8)",
    sex_female_pct = 31.6,
    race_ethnicity = "Asian 6.3% (16/256); other groups not reported",
    disease_state = "type 2 diabetes, GLP-1 receptor agonist naive, baseline HbA1c 8.0% (SD 1.3), BMI 29.3 kg/m^2 (SD 5.4), diabetes duration 12.6 years (SD 8.8)",
    dose_range = "oral semaglutide 3, 7 or 14 mg once daily as prescribed; at the end of the on-drug period 51.2% were on 14 mg, 46.1% on 7 mg and 2.7% on 3 mg",
    regions = "Italy (diabetes outpatient clinic, University Hospital of Padua)",
    co_medication = "metformin 85.9%, SGLT2 inhibitors 37.9%, insulin 14.8%, sulphonylureas 8.2%, pioglitazone 3.5%",
    follow_up = "median 19 months (IQR 12-31); 18.8% discontinued",
    notes = "Retrospective real-world cohort (Fadini 2026 Table 1). Plasma semaglutide was never measured; exposure was estimated from covariates. The model was fitted to all visits of all patients pooled, in SPSS version 28 or later."
  )

  paper_specific_compartments <- c("hba1ccfb")

  ini({
    # Fadini 2026 Results, 'Exposure and Glycaemic Improvement': "we
    # modelled an Emax relationship between eCavg and dHbA1c with a
    # ceiling effect of -0.8% HbA1c reduction (95% from -0.5% to -1.5%)
    # and an EC50 ... equal to 3.4 nmol/L, with an upper limit of the 95%
    # C.I. up to 15.8 nmol/L (Figure 2A)." Figure 2A's red curve starts
    # at 0 for eCavg = 0, so there is no baseline (E0) term.
    #
    # Bare emax, not lemax: the estimate is negative (a reduction) and
    # cannot be log-transformed.
    emax <- -0.8 ; label("Maximum change from baseline in HbA1c at saturating semaglutide exposure, in percentage points (%)")  # Results 'Exposure and Glycaemic Improvement': ceiling effect -0.8% (95% CI -0.5% to -1.5%); Figure 2A red curve
    lec50 <- log(3.4) ; label("Estimated average semaglutide concentration giving half the maximum HbA1c change (nmol/L)")  # Results 'Exposure and Glycaemic Improvement': EC50 3.4 nmol/L (upper 95% CI limit 15.8 nmol/L); Figure 2A red curve

    # No residual error was reported; fixed at 0 so the model is a
    # typical-value prediction.
    addSd <- fixed(0) ; label("Additive residual error on the HbA1c change; not reported, set to 0 (%)")
  })

  model({
    ec50 <- exp(lec50)
    hba1ccfb <- emax * CAV / (ec50 + CAV)
    hba1ccfb ~ add(addSd)
  })
}
