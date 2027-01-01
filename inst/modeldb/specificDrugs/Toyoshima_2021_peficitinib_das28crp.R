Toyoshima_2021_peficitinib_das28crp <- function() {
  description <- paste(
    "Indirect-response exposure-response model for the 28-joint Disease",
    "Activity Score using C-reactive protein (DAS28-CRP) in Asian adults",
    "with rheumatoid arthritis treated with oral peficitinib or placebo",
    "(Toyoshima 2021, phase 2b RAJ1 and phase 3 RAJ3 / RAJ4). DAS28-CRP",
    "starts at the patient's observed baseline and turns over first-order;",
    "peficitinib inhibits its production by a fraction AUC / (EX50 + AUC)",
    "of the individual steady-state AUC(0-24) (Emax fixed to 1). A placebo",
    "effect PA * (1 - exp(-Kpl * t)) is added to the score. Baseline CRP",
    "and concomitant methotrexate lower EX50. Between-subject variability",
    "on EX50 (log-normal) and on PA (additive); additive residual error."
  )
  reference <- paste(
    "Toyoshima J, Shibata M, Kaibara A, Kaneko Y, Izutsu H, Nishimura T.",
    "Exposure-response modeling of peficitinib efficacy in patients with",
    "rheumatoid arthritis. Pharmacol Res Perspect. 2021;9(3):e00744.",
    "doi:10.1002/prp2.744. The AUC covariate comes from the companion",
    "population PK model (Toyoshima_2021_peficitinib; Br J Clin Pharmacol",
    "2021;87(4):2014-2022, doi:10.1111/bcp.14605)."
  )
  vignette <- "Toyoshima_2021_peficitinib_exposure_response"
  units <- list(
    time = "week",
    dosing = "mg (peficitinib, given to the companion PK model that supplies AUC_PEFICITINIB)",
    concentration = "das28 (DAS28-CRP score, unitless; not a drug concentration)"
  )
  compartmentData <- list(
    das28 = list(
      analyte = "DAS28-CRP score including the placebo effect",
      units = "(score)",
      specimen = "not applicable",
      verified = TRUE
    )
  )
  covariateData <- list(
    AUC_PEFICITINIB = list(
      description = "Individual steady-state AUC of peficitinib over the 24 h once-daily dosing interval",
      units = "ng*h/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Individual post hoc AUC24h at steady state from the companion",
        "population PK model (Toyoshima_2021_peficitinib; Methods 'Exposure",
        "parameters'). 0 for placebo. Time-fixed per treatment period; a",
        "placebo patient switched to peficitinib carries the new AUC from",
        "the switch onwards. Mean (SD) 251.9 (43.26), 507.4 (100.0), 1088",
        "(264.6) and 1702 (410.7) ng*h/mL at 25, 50, 100 and 150 mg once",
        "daily (Results 'Exposure parameters')."
      ),
      source_name = "AUC24h"
    ),
    SCORE_DAS28CRP = list(
      description = "Baseline 28-joint Disease Activity Score using C-reactive protein (DAS28-CRP)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject observed baseline value, time-fixed. It is BASE in",
        "Equation 8: the initial condition and the steady state of the",
        "untreated turnover. Not a covariate on any parameter. Study means",
        "5.28, 5.37 and 5.33 (Table 3)."
      ),
      source_name = "BASE"
    ),
    CRP = list(
      description = "Baseline C-reactive protein (standard assay)",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Per-subject baseline value, time-fixed. Power effect on EX50,",
        "centred at 25 mg/L (Equation 16; the mean baseline value quoted in",
        "Results). Study means 24.12, 23.86 and 25.3 mg/L, range 0-169.6",
        "(Table 3). Must be > 0: a negative exponent makes EX50 infinite at",
        "CRP = 0."
      ),
      source_name = "CRP"
    ),
    CONMED_MTX = list(
      description = "Concomitant methotrexate at baseline (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant methotrexate)",
      notes = paste(
        "EX50 multiplied by 0.653 on methotrexate (Equation 16). 0% of RAJ1,",
        "59.3% of RAJ3 and 99.0% of RAJ4 patients (Table 3)."
      ),
      source_name = "MTXCD"
    )
  )
  population <- list(
    species = "human",
    n_subjects = 1078L,
    n_studies = 3L,
    age_range = "20-86 years (study means 53-56.7)",
    weight_range = "29.9-117.4 kg (study means 56.7-58.7)",
    sex_female_pct = 74,
    race_ethnicity = c(Asian = 100),
    disease_state = paste(
      "Moderate-to-severe active rheumatoid arthritis: no concomitant DMARD",
      "(RAJ1), inadequate response to DMARDs (RAJ3) or to methotrexate on",
      "background methotrexate (RAJ4)"
    ),
    dose_range = paste(
      "Placebo or peficitinib 25, 50, 100 or 150 mg once daily for 12 weeks",
      "(RAJ1); placebo or 100 or 150 mg once daily for 52 weeks, placebo",
      "switched to 100 or 150 mg at week 12 or 28 (RAJ3, RAJ4)"
    ),
    regions = "Japan, Korea, Taiwan",
    notes = paste(
      "Table 1 and Table 3. 1106 patients dosed (281 + 307 + 518); the",
      "DAS28-CRP dataset held 11732 measurements from 1078 patients.",
      "Patients on etanercept in RAJ3 were excluded. Fit in NONMEM (FOCEI)."
    )
  )
  ini({
    pmax <- -0.782; label("Maximum placebo effect on DAS28-CRP, PA (unitless)") # Table 5 'PA' = -0.782 (RSE 5.5%)
    lkplacebo <- log(0.369); label("Rate constant of the placebo effect onset, Kpl (1/week)") # Table 5 'Placebo rate constant' = 0.369 (RSE 3.2%)
    lauc50 <- log(3630); label("Steady-state AUC24h giving half-maximal inhibition, EX50 (ng*h/mL)") # Table 5 'EX50 (ng/mL)' = 3630 (RSE 10.0%); Equation 16
    lkout <- log(0.0816); label("First-order turnover rate constant of DAS28-CRP, DKEQ (1/week)") # Table 5 'Production rate constant' = 0.0816 (RSE 1.3%)
    emax <- fixed(1); label("Maximum fractional inhibition of DAS28-CRP production (unitless)") # Methods: 'Emax was assumed to be 1'
    cov_crp_auc50 <- -0.218; label("Power exponent of baseline CRP on EX50 (1/25 mg/L)") # Table 5 'Covariate, CRP on Emax' = -0.218; Equation 16 places it on EX50
    cov_conmed_mtx_auc50 <- 0.653; label("Multiplier of EX50 with concomitant methotrexate (unitless)") # Table 5 'Covariate, concomitant MTX on Emax' = 0.653; Equation 16 places it on EX50

    etapmax ~ 1.04 # Table 5 'Random effect of IIV on PA' omega^2 = 1.04, additive on PA
    etalauc50 ~ 1.10 # Table 5 'Random effect of IIV on EX50' omega^2 = 1.10, log-normal

    addSd <- 0.538; label("Additive residual SD (unitless)") # Table 5 'Additive residual error' = 0.538, read as an SD (see vignette)
  })
  model({
    auc50 <- exp(lauc50 + etalauc50) * (CRP / 25)^cov_crp_auc50 *
      cov_conmed_mtx_auc50^CONMED_MTX
    pa <- pmax + etapmax
    kpbo <- exp(lkplacebo)
    kout <- exp(lkout)

    # Fraction of the production rate left by the drug (Equation 9).
    de <- emax * auc50 / (auc50 + AUC_PEFICITINIB)

    # Equation 8 gives the drug-driven score X with dX/dt = BASE * DKEQ * DE
    # - DKEQ * X, X(0) = BASE; Equation 10 adds PEFF = PA * (1 - exp(-Kpl *
    # t)). The state here is the observed sum das28 = X + PEFF, so its
    # derivative is dX/dt + dPEFF/dt with X = das28 - PEFF.
    peff <- pa * (1 - exp(-kpbo * t))
    das28(0) <- SCORE_DAS28CRP
    d/dt(das28) <- SCORE_DAS28CRP * kout * de - kout * (das28 - peff) +
      pa * kpbo * exp(-kpbo * t)

    das28 ~ add(addSd)
  })
}
