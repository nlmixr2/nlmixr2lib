Chawla_2025_molnupiravir_tesnv_gt6 <- function() {
  description <- paste(
    "Landmark logistic exposure-response model for the probability of",
    "more than 6 treatment-emergent single nucleotide variants (TESNV, variant allele frequency of 2% or more) per 10,000 nucleotides of SARS-CoV-2 RNA relative to baseline at any post-baseline visit, with molnupiravir in adults with COVID-19 from the phase 2",
    "parts of MOVe-IN and MOVe-OUT (Chawla 2025). A consistency check of",
    "the LNS analysis using a higher allele-frequency cut-off.",
    "logit(p) = E0 + Emax * AUC / (AUC50 + AUC) (Supplementary Methods equation 2), where AUC is the",
    "individual steady-state plasma beta-D-N4-hydroxycytidine (NHC) AUC0-12",
    "supplied in the AUC_NHC covariate column (post hoc from",
    "modellib('Bihorel_2023_molnupiravir')). The paper prints no parameter",
    "for this model; every value was recovered by the maintainers by",
    "least squares on the fitted curve of Figure S3 middle panel ('>6 mutations')",
    "(RMSE 0.004 probability units). No PK layer and no ODE; a",
    "placeholder residual is carried."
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
    concentration = "prob_tesnv_gt6 (probability of more than 6 TESNV relative to baseline, 0-1; also logit_tesnv_gt6); AUC_NHC in nmol*h/L"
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
    n_subjects = "up to 247 participants with baseline and post-baseline sequences in MOVe-IN and MOVe-OUT phase 2 (51 placebo shown in Figure S3; the TESNV analysis set is not otherwise reported)",
    n_studies = 2L,
    disease_state = "Adults with laboratory-confirmed COVID-19: hospitalised (MOVe-IN) and nonhospitalised (MOVe-OUT phase 2); next-generation sequencing required a viral load above 600 copies/mL",
    dose_range = "Placebo or molnupiravir 200, 400 or 800 mg orally every 12 hours for 5 days",
    regions = "Multinational",
    notes = paste(
      "Pooled phase 2 data from MOVe-IN (NCT04575584) and MOVe-OUT",
      "(NCT04575597). Figure S3 shows 51 placebo participants and about 20",
      "participants per exposure bin of the active arms."
    )
  )

  paper_specific_compartments <- c("prob_tesnv_gt6")

  ini({
    # Chawla 2025 Supplementary Methods equation 2: log(p / (1 - p)) = E0 + Emax * EXP / (EC50 + EXP). Results: the exposure relationship 'appeared to be saturating'.
    # No parameter is printed; all three values were digitised from Figure S3 middle panel ('>6 mutations').
    logite0 <- -2.814; label("Logit of the response probability at zero NHC exposure, E0 (unitless)") # figure-derived: Figure S3 middle panel ('>6 mutations'), least squares on the traced curve (not printed in the paper)
    emax <- 2.055; label("Maximal logit shift with NHC exposure, Emax (unitless)") # figure-derived: Figure S3 middle panel ('>6 mutations'), least squares on the traced curve (not printed in the paper)
    lauc50 <- log(2958); label("NHC AUC0-12 giving half of the maximal logit shift, AUC50 (nmol*h/L)") # figure-derived: Figure S3 middle panel ('>6 mutations'), least squares on the traced curve (not printed in the paper)
    addSd_prob_tesnv_gt6 <- fixed(0.001); label("Placeholder additive residual SD on the typical-value probability; the source likelihood is Bernoulli; no source residual (fraction)") # not from source; see vignette Assumptions and deviations
  })

  model({
    auc50 <- exp(lauc50)

    logit_tesnv_gt6 <- logite0 + emax * AUC_NHC / (auc50 + AUC_NHC)
    prob_tesnv_gt6 <- expit(logit_tesnv_gt6)

    prob_tesnv_gt6 ~ add(addSd_prob_tesnv_gt6)
  })
}
