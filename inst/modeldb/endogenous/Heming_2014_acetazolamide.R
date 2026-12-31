Heming_2014_acetazolamide <- function() {
  description <- "Population pharmacodynamic model of the respiratory effect of acetazolamide in invasively mechanically ventilated decompensated COPD patients during weaning. Extends the Heming 2011 acetazolamide K-PD and serum bicarbonate turnover model by jointly linking serum bicarbonate to minute ventilation and arterial PaCO2 via power relationships, with covariates for SAPS II, serum chloride, systemic corticosteroids, furosemide daily dose, ventilator mode, and sex."
  reference <- paste(
    "Heming N, Urien S, Fulda V, Meziani F, Gacouin A, Clavel M, Planquette B, Faisy C.",
    "Population pharmacodynamic modeling and simulation of the respiratory effect of acetazolamide in decompensated COPD patients.",
    "PLoS One. 2014;9(1):e86313. doi:10.1371/journal.pone.0086313. PMID:24466018; PMCID:PMC3895035.",
    "Bicarbonate turnover and furosemide submodel inherited from Heming N, Faisy C, Urien S.",
    "Crit Care. 2011;15(5):R213; see modellib('Heming_2011_acetazolamide')."
  )
  vignette <- "Heming_2014_acetazolamide"
  units <- list(time = "day", dosing = "mg", concentration = "mmol/L")
  dosing <- "depot_kpd"

  covariateData <- list(
    SAPS_II = list(
      description = "Simplified Acute Physiology Score II at ICU admission",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on serum bicarbonate baseline: Bicar0 scaled by (SAPS_II/50)^-0.11, reference 50 points (Heming 2014 Table 1). Cohort median 47 (range 20-95) in Heming 2011 Table 1. Time-fixed per ICU admission.",
      source_name = "SAPS II"
    ),
    CHLORIDE = list(
      description = "Serum chloride concentration",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on serum bicarbonate baseline: Bicar0 scaled by (CHLORIDE/100)^-1.17, reference 100 mmol/L (Heming 2014 Table 1). Cohort median 96 mmol/L (range 69-108) in Heming 2011 Table 1.",
      source_name = "Chloride"
    ),
    CONMED_STEROID = list(
      description = "Concomitant systemic corticosteroid administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no systemic corticosteroid)",
      notes = "Multiplicative factor of 1.10 on serum bicarbonate baseline when systemic corticosteroid is coadministered during acetazolamide treatment (Heming 2014 Table 1). 10 of 68 patients (14.7%) in Heming 2011 Table 1. Time-fixed per subject.",
      source_name = "corticosteroid"
    ),
    DOSE_FUROSEMIDE_MGD = list(
      description = "Concomitant furosemide total daily dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Saturable reduction of the bicarbonate turnover-loss rate: kout scaled by [1 - DOSE_FUROSEMIDE_MGD/(DOSE_FUROSEMIDE_MGD + Furosemide50)] with Furosemide50 = 204 mg/day (Heming 2014 Table 1; functional form from Heming 2011). Zero when no furosemide is given. 32 of 68 patients (47.1%) received furosemide (Heming 2011 Table 1).",
      source_name = "furosemide"
    ),
    VENTILATION_VOLUME_ASSIST = list(
      description = "Volume-assist mechanical ventilation mode indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pressure-support ventilation)",
      notes = "Multiplicative factor of 0.92 on minute ventilation baseline MV0 when supported by volume-assist ventilation (1) versus pressure-support ventilation (0, reference) during weaning (Heming 2014 Table 1 and Eq. 2). 37 of 68 patients (54.4%) received volume-assist ventilation and 31 (45.6%) received pressure-support ventilation (Heming 2011 Table 1).",
      source_name = "volume-assist ventilation"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Multiplicative factor of 0.82 on minute ventilation baseline MV0 for female patients (Heming 2014 Table 1 and Eq. 2). 28 of 68 patients (41.1%) were female (Heming 2011 Table 1).",
      source_name = "gender = female"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Patient age",
      units = "years",
      type = "continuous",
      notes = "Screened in Heming 2014 Methods ('age, gender, body weight, FEV1, FEV1/FVC, SAPSII, length of stay in the ICU, ICU mortality, serum creatinine, protide, chloride and potassium, administration of corticosteroid, of furosemide, of beta2 agonists, type of ventilator mode') but not retained. Cohort median 74 years (range 44-99), Heming 2011 Table 1."
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened in Heming 2014 Methods but not retained. Cohort median 61.8 kg (range 34-142), Heming 2011 Table 1."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened in Heming 2014 Methods but not retained. Cohort median 64 umol/L (range 22-202), Heming 2011 Table 1."
    ),
    POT = list(
      description = "Serum potassium",
      units = "mmol/L",
      type = "continuous",
      notes = "Screened in Heming 2014 Methods but not retained. Cohort median 3.8 mmol/L (range 2.7-4.6), Heming 2011 Table 1."
    )
  )

  compartmentData <- list(
    depot_kpd = list(
      analyte = "acetazolamide",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    bicarbonate = list(
      analyte = "bicarbonate",
      units = "mmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 68L,
    n_studies = 1L,
    age_range = "44-99 years",
    age_median = "74 years",
    weight_range = "34-142 kg",
    weight_median = "61.8 kg",
    sex_female_pct = 41.1,
    disease_state = "Invasively mechanically ventilated decompensated COPD patients during weaning with metabolic alkalosis; treated with acetazolamide. Mean +/- SD minute ventilation 9.9 +/- 3.4 L/min, tidal volume 460 +/- 110 mL, respiratory rate 23 +/- 9 cycles/min; length of invasive mechanical ventilation mean 18 days (range 3-110). Pressure-support ventilation 45.6% (31/68), volume-assist ventilation 54.4% (37/68).",
    dose_range = "Acetazolamide 250 to 500 mg IV twice daily (delivered over a couple of minutes)",
    regions = "France (single 18-bed medical ICU, teaching hospital)",
    notes = "Observational retrospective single-centre cohort (October 2000 - October 2010), previously described in Heming 2011 (Crit Care 15:R213, Table 1). 619 time-respiratory observations (median 9 per patient, range 2-14), 207 time-serum HCO3- observations (median 3, range 1-6), and 207 time-PaCO2 observations (median 3, range 1-6). Final joint model fit in Monolix 3.1S Release 2 (Heming 2014 Table 1)."
  )

  paper_specific_compartments <- "bicarbonate"
  paper_specific_parameters <- c("bicar_mv", "lmv_paco2")

  ini({
    # Acetazolamide K-PD elimination rate. Half-life fixed at 6 h = 0.25 day
    # (Heming 2014 Methods and Table 1); kel = log(2)/0.25 = 2.7726 /day.
    lkel <- fixed(log(log(2) / 0.25))
    label("Acetazolamide K-PD elimination rate (1/day)") # Table 1 'Half life, day' = 0.25 (fixed)

    # Maximal fractional increase in bicarbonate elimination. Fixed at 1 because
    # Emax and A50 were not simultaneously identifiable (Heming 2014 Results and Table 1).
    lemax <- fixed(log(1))
    label("Maximal fractional increase in bicarbonate elimination Emax (unitless)") # Table 1 'Emax' = 1 (fixed)

    # Bicarbonate turnover-model structural parameters (Heming 2014 Table 1).
    lrbase <- log(35.4)
    label("Typical serum bicarbonate baseline Bicar0 (mmol/L)") # Table 1 'Bicar0, mmol l-1' = 35.4 (2% rse)
    lkout <- log(0.314)
    label("Typical bicarbonate turnover-loss rate kout (1/day)") # Table 1 'kout, day-1' = 0.314 (20% rse)
    led50 <- log(163)
    label("Acetazolamide amount for half-maximal effect A50 (mg)") # Table 1 'A50' = 163 (27% rse)
    led50_furosemide <- log(204)
    label("Furosemide daily dose halving kout Furosemide50 (mg/day)") # Table 1 'Furosemide50' = 204 (%rse not printed; re-estimated from 187 in Heming 2011)

    # Covariate effects on bicarbonate baseline Bicar0 (Heming 2014 Table 1).
    cov_saps_ii_rbase <- -0.11
    label("Power exponent of (SAPS_II/50) on Bicar0 (unitless)") # Table 1 'x by SAPS effect, [SAPS II/50]^-0.11' = -0.11 (41% rse)
    cov_steroid_rbase <- 1.10
    label("Multiplicative factor on Bicar0 if systemic corticosteroid present (unitless)") # Table 1 'x by corticosteroid effect, if present' = 1.10 (40% rse)
    cov_chloride_rbase <- -1.17
    label("Power exponent of (CHLORIDE/100) on Bicar0 (unitless)") # Table 1 'x by serum chloride effect, [Chloride/100]^-1.17' = -1.17 (18% rse)

    # Minute ventilation and PaCO2 structural and covariate parameters (Heming 2014 Table 1).
    lrbase_mv <- log(11.1)
    label("Typical minute ventilation baseline MV0 (L/min)") # Table 1 'MV0, l min-1' = 11.1 (5% rse)
    cov_ventilation_volume_assist_rbase_mv <- 0.92
    label("Multiplicative factor on MV0 during volume-assist ventilation (unitless)") # Table 1 'x by volume-assist ventilation effect, if present' = 0.92 (2% rse)
    cov_sexf_rbase_mv <- 0.82
    label("Multiplicative factor on MV0 for female sex (unitless)") # Table 1 'x by 0.82 if gender = female' = 0.82 (30% rse)
    bicar_mv <- 0.67
    label("Power exponent of [37.5/Bicar(t)] on minute ventilation BICAR.MV (unitless)") # Table 1 'x by serum bicarbonate effect, [37.5/Bicar(t)]^0.67' = 0.67 (14% rse)
    lrbase_paco2 <- log(54.4)
    label("Typical PaCO2 baseline PaCO20 (mmHg)") # Table 1 'PaCO20, mmHg' = 54.4 (2% rse)
    lmv_paco2 <- log(0.71)
    label("Power exponent of [MV0/MV(t)] on PaCO2 MV.PaCO2 (unitless)") # Table 1 'x by minute ventilation effect, [MV0/MV]^0.71' = 0.71 (21% rse)

    # Between-subject variability (exponential). Table 1 reports Monolix omega
    # estimates (SD of the log-normal random effect); encoded here as variances omega^2.
    etalrbase ~ 0.01 # Table 1 Bicar0 BSV omega = 0.10 (9% rse); var = 0.10^2
    etalkout ~ 0.990025 # Table 1 kout BSV omega = 0.995 (12% rse); var = 0.995^2
    etalrbase_mv ~ 0.050625 # Table 1 MV0 BSV omega = 0.225 (59% rse); var = 0.225^2
    etalrbase_paco2 ~ 0.010404 # Table 1 PaCO20 BSV omega = 0.102 (15% rse); var = 0.102^2
    etalmv_paco2 ~ 0.3136 # Table 1 MV.PaCO2 BSV omega = 0.56 (36% rse); var = 0.56^2

    # Residual variability (proportional error model for all three endpoints; Heming 2014 Table 1).
    propSd_bicar <- 0.044
    label("Proportional residual error on serum bicarbonate (fraction)") # Table 1 'Residual variability, proportional model; Bicar(t)' = 0.044 (8% rse)
    propSd_mv <- 0.16
    label("Proportional residual error on minute ventilation (fraction)") # Table 1 'Residual variability, proportional model; MV(t)' = 0.16 (3% rse)
    propSd_paco2 <- 0.12
    label("Proportional residual error on PaCO2 (fraction)") # Table 1 'Residual variability, proportional model; PaCO2(t)' = 0.12 (6% rse)
  })

  model({
    # Structural constants back-transformed to the natural scale.
    kel <- exp(lkel)
    emax <- exp(lemax)
    ed50 <- exp(led50)
    ed50_furosemide <- exp(led50_furosemide)

    # Covariate-adjusted individual bicarbonate baseline (mmol/L):
    # Bicar0 = 35.4 * (SAPS_II/50)^-0.11 * (CHLORIDE/100)^-1.17 * (1.10 if corticosteroid)
    rbase <- exp(lrbase + etalrbase) *
      (SAPS_II / 50)^cov_saps_ii_rbase *
      (CHLORIDE / 100)^cov_chloride_rbase *
      cov_steroid_rbase^CONMED_STEROID

    # Individual bicarbonate turnover-loss rate reduced by concomitant furosemide:
    # EFUR = 1 - DOSE_FUROSEMIDE_MGD / (DOSE_FUROSEMIDE_MGD + Furosemide50)
    kout <- exp(lkout + etalkout) *
      (1 - DOSE_FUROSEMIDE_MGD / (DOSE_FUROSEMIDE_MGD + ed50_furosemide))

    # Zero-order bicarbonate formation set to maintain drug-free equilibrium at Bicar0.
    kin <- rbase * kout

    # Acetazolamide K-PD body amount (mg), 1-compartment linear elimination (t1/2 = 0.25 day).
    d/dt(depot_kpd) <- -kel * depot_kpd

    # Acetazolamide stimulates first-order bicarbonate elimination (Heming 2014 Eq. 1).
    eacet <- 1 + emax * depot_kpd / (depot_kpd + ed50)

    # Serum bicarbonate turnover (mmol/L).
    d/dt(bicarbonate) <- kin - eacet * kout * bicarbonate
    bicarbonate(0) <- rbase

    # Minute ventilation (L/min) linked to serum bicarbonate (Heming 2014 Eq. 1 and Eq. 2).
    rbase_mv <- exp(lrbase_mv + etalrbase_mv)
    mv <- rbase_mv *
      cov_ventilation_volume_assist_rbase_mv^VENTILATION_VOLUME_ASSIST *
      cov_sexf_rbase_mv^SEXF *
      (37.5 / bicarbonate)^bicar_mv

    # Arterial PaCO2 (mmHg) linked to minute ventilation (Heming 2014 Eq. 1 and Eq. 2).
    # MV0 in [MV0/MV(t)] is the unadjusted baseline rbase_mv (verified against Figure 4B).
    mv_paco2 <- exp(lmv_paco2 + etalmv_paco2)
    rbase_paco2 <- exp(lrbase_paco2 + etalrbase_paco2)
    paco2 <- rbase_paco2 * (rbase_mv / mv)^mv_paco2

    bicar <- bicarbonate
    bicar ~ prop(propSd_bicar)
    mv ~ prop(propSd_mv)
    paco2 ~ prop(propSd_paco2)
  })
}
