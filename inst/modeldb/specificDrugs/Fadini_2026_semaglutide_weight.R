Fadini_2026_semaglutide_weight <- function() {
  description <- paste0(
    "Emax exposure-response model for the percent change from baseline ",
    "in body weight against the estimated average steady-state plasma ",
    "concentration of oral semaglutide in real-world adults with type 2 ",
    "diabetes (Fadini 2026, single-centre retrospective cohort, 3/7/14 mg ",
    "once daily). Closed form with no baseline term: ",
    "dBW% = Emax * eCavg / (EC50 + eCavg), Emax = -12.9% and ",
    "EC50 = 23.5 nmol/L, fitted to all visits of all patients pooled ",
    "(Results 'Exposure and Weight Loss' and Figure 2A, blue curve). The ",
    "curve does not plateau within the observed exposure range (up to ",
    "about 24 nmol/L), so both parameters are extrapolations and Fadini ",
    "2026 advises caution in reading them; no confidence intervals were ",
    "printed. The concentration-response is right-shifted relative to ",
    "HbA1c (EC50 3.4 nmol/L, Fadini_2026_semaglutide_hba1c). There is no ",
    "PK layer and no ODE: exposure enters as the covariate CAV (nmol/L), ",
    "computed by Fadini 2026 from dose and covariates with the Overgaard ",
    "2021 formula reproduced in the vignette. No between-subject ",
    "variability or residual error was reported, so the model is ",
    "typical-value only."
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
    concentration = "bwpctcfb (percent change from baseline in body weight, %; negative is a loss)"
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
        "it. Because the current weight enters the formula, exposure",
        "rises as a patient loses weight on a fixed dose, a feedback the",
        "Fadini 2026 Discussion notes. The vignette implements the",
        "formula. Observed range in the cohort roughly 2-24 nmol/L",
        "(Figure 1B). Set to 0 off treatment, which gives zero change."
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

  paper_specific_compartments <- c("bwpctcfb")

  ini({
    # Fadini 2026 Results, 'Exposure and Weight Loss': "the observed
    # relationship between eCavg and percentage weight loss did not reach
    # a clear plateau. The Emax (-12.9%) extended beyond the observed
    # range, with an EC50 of 23.5 nmol/L (Figure 2A)." Figure 2A's blue
    # curve starts at 0 for eCavg = 0, so there is no baseline (E0) term.
    #
    # Bare emax, not lemax: the estimate is negative (a loss) and cannot
    # be log-transformed.
    emax <- -12.9 ; label("Maximum percent change from baseline in body weight at saturating semaglutide exposure (%)")  # Results 'Exposure and Weight Loss': Emax -12.9%, beyond the observed exposure range; no CI printed; Figure 2A blue curve
    lec50 <- log(23.5) ; label("Estimated average semaglutide concentration giving half the maximum body-weight change (nmol/L)")  # Results 'Exposure and Weight Loss': EC50 23.5 nmol/L; no CI printed; Figure 2A blue curve

    # No residual error was reported; fixed at 0 so the model is a
    # typical-value prediction.
    addSd <- fixed(0) ; label("Additive residual error on the percent body-weight change; not reported, set to 0 (%)")
  })

  model({
    ec50 <- exp(lec50)
    bwpctcfb <- emax * CAV / (ec50 + CAV)
    bwpctcfb ~ add(addSd)
  })
}
