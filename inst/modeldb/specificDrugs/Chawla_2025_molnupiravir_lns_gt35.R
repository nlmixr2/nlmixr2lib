Chawla_2025_molnupiravir_lns_gt35 <- function() {
  description <- paste(
    "Landmark logistic Emax exposure-response model for the probability of",
    "more than 35 low-frequency nucleotide substitution (LNS) errors per 10,000 nucleotides of SARS-CoV-2 RNA relative to baseline (variant allele frequency 0.4% to 10%), on Day 3 or Day 5, with molnupiravir in adults with COVID-19 from the phase 2",
    "parts of MOVe-IN and MOVe-OUT (Chawla 2025). logit(p) = E0 + Emax *",
    "AUC / (AUC50 + AUC) (Supplementary Methods equation 2), where AUC is the",
    "individual steady-state plasma beta-D-N4-hydroxycytidine (NHC) AUC0-12",
    "supplied in the AUC_NHC covariate column (post hoc from",
    "modellib('Bihorel_2023_molnupiravir')). No other covariate was tested.",
    "AUC50 = 3405 nM*h is printed (Table S5); E0 and Emax are not printed",
    "anywhere in the paper and were recovered by the maintainers from the",
    "fitted curve of Figure 1 middle panel ('>35 LNS errors') with AUC50 held at the printed",
    "value: E0 = logit of the curve's start at zero exposure (p = 0.268,",
    "at the placebo observation) and Emax by least squares on the traced",
    "curve above 15,000 nM*h (RMSE 0.015 probability units).",
    "No PK layer and no ODE; a placeholder residual is carried."
  )
  reference <- paste(
    "Chawla A, Birger R, Maas BM, Cao Y, Wan H, Strizki J, Fridman A,",
    "Paschke A, De Anda C, Gao W, Rizk ML, Painter W, Holman W, Sardella S,",
    "Kondragunta S, Painter G, Stone JA. Comparison of Molnupiravir",
    "Exposure-Response Relationships for Virology Response and Mechanism of",
    "Action Biomarkers With Clinical Outcomes in Treatment of COVID-19.",
    "Clin Transl Sci. 2025;18(4):e70184. doi:10.1111/cts.70184.",
    "Individual NHC exposures derive from the population PK model of",
    "Bihorel et al. (2023); see modellib('Bihorel_2023_molnupiravir')."
  )
  vignette <- "Chawla_2025_molnupiravir"
  units <- list(
    time = "n/a (static landmark exposure-response model; no time dimension)",
    dosing = "n/a (no dose events; NHC exposure enters through the AUC_NHC covariate)",
    concentration = "prob_lns_gt35 (probability of more than 35 LNS errors relative to baseline, 0-1; also logit_lns_gt35); AUC_NHC in nmol*h/L"
  )

  covariateData <- list(
    AUC_NHC = list(
      description = "Individual steady-state plasma beta-D-N4-hydroxycytidine (NHC) AUC over the 12 h dosing interval (AUC0-12)",
      units = "nmol*h/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Post hoc estimate from simulated Day 5 concentration profiles of the population PK model (Chawla 2025 Methods 'NHC PK Data'; modellib('Bihorel_2023_molnupiravir')). Placebo participants carry AUC_NHC = 0. Enters uncentred. No covariate other than exposure was assessed for the threshold models (Results).",
      source_name = "NHC AUC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = "247 participants with baseline and post-baseline LNS sequences (Table S3: MOVe-IN 105, MOVe-OUT 142)",
    n_studies = 2L,
    disease_state = "Adults with laboratory-confirmed COVID-19: hospitalised (MOVe-IN, treatment start within 10 days of symptom onset) and nonhospitalised (MOVe-OUT phase 2, within 7 days); next-generation sequencing required a viral load above 600 copies/mL",
    dose_range = "Placebo or molnupiravir 200, 400 or 800 mg orally every 12 hours for 5 days",
    regions = "Multinational",
    notes = paste(
      "Pooled phase 2 data from MOVe-IN (NCT04575584) and MOVe-OUT",
      "(NCT04575597), Day 3 and Day 5 (end of treatment) assessments. The",
      "observed responder counts by arm are in Table S3. The 35-error",
      "threshold is counted against the participant's baseline sequence."
    )
  )

  paper_specific_compartments <- c("prob_lns_gt35")

  ini({
    # Chawla 2025 Supplementary Methods equation 2: log(p / (1 - p)) = E0 + Emax * EXP / (EC50 + EXP).
    # Table S5 prints only AUC50 for this model; E0 and Emax were digitised from Figure 1 middle panel ('>35 LNS errors').
    logite0 <- -1.003; label("Logit of the response probability at zero NHC exposure, E0 (unitless)") # figure-derived: Figure 1 middle panel ('>35 LNS errors'), curve start at the placebo observation, p = 0.268 (not printed in the paper)
    emax <- 2.363; label("Maximal logit shift with NHC exposure, Emax (unitless)") # figure-derived: Figure 1 middle panel ('>35 LNS errors'), least squares on the traced curve above 15,000 nM*h with AUC50 fixed at Table S5 (not printed in the paper)
    lauc50 <- log(3405); label("NHC AUC0-12 giving half of the maximal logit shift, AUC50 (nmol*h/L)") # Chawla 2025 Table S5, '>35 LNS errors relative to baseline', Emax row, AUC50 = 3405 (SE 3502)
    addSd_prob_lns_gt35 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    auc50 <- exp(lauc50)

    logit_lns_gt35 <- logite0 + emax * AUC_NHC / (auc50 + AUC_NHC)
    prob_lns_gt35 <- expit(logit_lns_gt35)

    prob_lns_gt35 ~ add(addSd_prob_lns_gt35)
  })
}
