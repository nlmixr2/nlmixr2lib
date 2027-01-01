Ye_2022_CC90001_pcjun <- function() {
  description <- paste(
    "Emax exposure-response model for target engagement of the oral c-Jun",
    "N-terminal kinase (JNK) inhibitor CC-90001 (BMS-986360) in healthy",
    "adult men (target-engagement part of trial NCT02321644). The endpoint",
    "is the optical density of phosphorylated c-Jun staining in epidermal",
    "keratinocyte nuclei of skin biopsies taken 8 h after a 2x minimum",
    "erythema dose of ultraviolet irradiation, at baseline and on the last",
    "day of each 6-day period of 60, 160 and 400 mg once daily (fixed",
    "sequence). Ye 2022 Equation 1:",
    "OD = (BASE + eta) * (1 + POST * FLAG - Emax * AUC / (EC50 + AUC)),",
    "with the period's CC-90001 AUC0-t supplied as the AUC_CC90001_LAST",
    "data column and FLAG (0 = baseline biopsy, 1 = on-treatment biopsy)",
    "as ON_TREATMENT. Emax (0.736, a fractional reduction of the baseline),",
    "EC50 (23,642.5 ng*h/mL), the between-participant SD of the baseline",
    "(7.4 OD units) and the residual SD (6.7 OD units) are printed in the",
    "Results; the typical baseline BASE (48.8) and the fractional",
    "post-dose time effect POST (0.105) are not printed and were digitised",
    "from the model-estimated mean curve of Figure 4B. Algebraic model, no",
    "PK layer and no time dimension. The concentration-QTcF model of the",
    "same paper is modellib('Ye_2022_CC90001_QTcF')."
  )
  reference <- paste(
    "Ye Y, Gaudy A, Thomas M, Reyes J, Burkhardt B, Horan G, Liu L, Chen J,",
    "Ghosh A, Carayannopoulos LN, Tatosian DA, Palmisano M. Safety,",
    "Pharmacokinetics, and Pharmacodynamics of CC-90001 (BMS-986360), a",
    "c-Jun N-terminal Kinase Inhibitor, in Phase 1 Studies in Healthy",
    "Participants. Clin Pharmacol Drug Dev. 2022;11(12):1394-1404.",
    "doi:10.1002/cpdd.1178"
  )
  vignette <- "Ye_2022_CC90001"
  units <- list(
    time = "n/a (static exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the AUC_CC90001_LAST covariate column)",
    concentration = "pcjun (optical density of phosphorylated c-Jun staining in UV-irradiated skin biopsies, arbitrary optical-density units as plotted in Ye 2022 Figure 4B)"
  )

  covariateData <- list(
    AUC_CC90001_LAST = list(
      description = "Observed plasma CC-90001 AUC from time 0 to the last measured time point (AUC0-t) on the last (6th) day of the dosing period that precedes the biopsy. Supplied as data: this model has no PK layer.",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Ye 2022 Statistical Analyses: the model relates observed optical",
        "density to 'day 6 AUC0-t'. In the fixed-sequence target-engagement",
        "study each dose level (60, 160, 400 mg once daily) was given for 6",
        "days, and Figure 4B plots each on-treatment biopsy against the AUC0-t",
        "of its own dose period (60 mg points near 2,000-3,500, 160 mg points",
        "near 5,000-14,000 and 400 mg points near 16,000-52,000 ng*h/mL).",
        "Noncompartmental AUC by WinNonlin. Set to 0 for the baseline biopsy",
        "(ON_TREATMENT = 0); the drug term then vanishes."
      ),
      source_name = "AUC0-t (day 6)"
    ),
    ON_TREATMENT = list(
      description = "Biopsy-timing indicator: 1 = on-treatment biopsy (2 h after a CC-90001 dose on day 6, 12 or 18), 0 = baseline (pre-treatment) biopsy.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (baseline biopsy)",
      notes = paste(
        "Ye 2022 Equation 1 FLAG variable ('0 for baseline, 1 for",
        "postdose'). Time-varying within a participant: each participant",
        "contributed one baseline biopsy and up to three on-treatment",
        "biopsies (one per dose period). Multiplies the fractional",
        "post-dose time effect cov_on_treatment_e0."
      ),
      source_name = "FLAG"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 15L,
    n_studies = 1L,
    age_range = "18-65 years (eligibility); mean (SD) 43.6 (12.5) years in the 16 enrolled participants",
    weight_range = "BMI 18-33 kg/m^2 (eligibility); mean (SD) BMI 27.4 (3.2) kg/m^2",
    sex_female_pct = 0,
    race_ethnicity = c(White = 100),
    disease_state = "healthy adults with Fitzpatrick skin type I (25%) or II (75%)",
    dose_range = "CC-90001 60 mg once daily for 6 days, then 160 mg once daily for 6 days, then 400 mg once daily for 6 days (fixed sequence, no washout), fasted",
    regions = "United States (TKL Research, Fair Lawn, New Jersey)",
    notes = paste(
      "Target-engagement (TE) part of NCT02321644 (Ye 2022 Methods 'Study",
      "Designs and Participants'; demographics Table S3, TE column: n = 16,",
      "100% male, 100% White, 6.3% Hispanic or Latino). The PD population was",
      "15 participants at baseline and 60 mg and 14 at 160 and 400 mg (Figure",
      "4 legend): one participant was excluded for a baseline optical density",
      ">4 SD below the others, and one discontinued on day 11 but kept the day-6",
      "biopsy. UV dose 2x the individually determined minimum erythema dose;",
      "biopsy 8 h after irradiation; quantitative image analysis (Aperio) of",
      "phosphorylated c-Jun optical density."
    )
  )

  paper_specific_compartments <- c("pcjun")

  ini({
    # Ye 2022 Equation 1 (display formula; the parentheses are explicit in
    # the article's MathML):
    #   OD_ij = (BASE + eta_i) * (1 + POST * FLAG - Emax * AUC0-t / (EC50 + AUC0-t))
    e0 <- 48.8
    label("Typical predose baseline optical density of phosphorylated c-Jun, BASE (unitless)") # not printed; digitised from Figure 4B: lower end of the model-mean step at AUC = 0 (48.78)
    cov_on_treatment_e0 <- 0.105
    label("Fractional post-dose time effect on the baseline, POST (fraction)") # not printed; digitised from Figure 4B: model-mean intercept 53.88 at AUC -> 0+ divided by BASE 48.78, minus 1
    lemax <- log(0.736)
    label("Maximum fractional reduction of the baseline by CC-90001, Emax (fraction)") # Results 'Pharmacodynamics': Emax = 73.6% (SEM 23.7%) reduction
    lec50 <- log(23642.5)
    label("Day-6 AUC0-t producing half of Emax, EC50 (ng*h/mL)") # Results 'Pharmacodynamics': EC50 = 23,642.5 (SEM 22,473.1) ng*h/mL

    # Results 'Pharmacodynamics': 'estimated between-participant variability
    # in baseline of 7.4' -- an SD in OD units, additive on BASE per Equation 1.
    etae0 ~ 54.76 # 7.4^2

    addSd <- 6.7
    label("Additive residual SD on the optical density (unitless)") # Results 'Pharmacodynamics': 'residual error of 6.7'
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    base_i <- e0 + etae0
    # Ye 2022 Equation 1
    pcjun <- base_i *
      (1 + cov_on_treatment_e0 * ON_TREATMENT -
        emax * AUC_CC90001_LAST / (ec50 + AUC_CC90001_LAST))

    pcjun ~ add(addSd)
  })
}
