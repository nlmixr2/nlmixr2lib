Heming_2011_acetazolamide <- function() {
  description <- "Population pharmacodynamic turnover model of serum bicarbonate response to acetazolamide in mechanically ventilated COPD patients during weaning. A one-compartment K-PD disposition for acetazolamide (elimination half-life fixed at 6 h) drives an indirect-response (turnover) model in which the drug amount stimulates first-order bicarbonate elimination; SAPS II, serum chloride and concomitant corticosteroids act on the bicarbonate baseline and concomitant furosemide reduces the turnover-loss rate."
  reference <- "Heming N, Faisy C, Urien S. Population pharmacodynamic model of bicarbonate response to acetazolamide in mechanically ventilated chronic obstructive pulmonary disease patients. Crit Care. 2011;15(5):R213. doi:10.1186/cc10448. PMID:21917139; PMCID:PMC3334757."
  vignette <- "Heming_2011_acetazolamide"
  units <- list(time = "day", dosing = "mg", concentration = "mmol/L")
  dosing <- "depot_kpd"

  covariateData <- list(
    SAPS_II = list(
      description = "Simplified Acute Physiology Score II at ICU admission",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the bicarbonate baseline: Bicar0 scaled by (SAPS_II/50)^-0.112, reference 50 points per Heming 2011 Results ('standardized to a SAPS II of 50'). Time-fixed per subject.",
      source_name = "SAPS II"
    ),
    CHLORIDE = list(
      description = "Serum chloride concentration",
      units = "mmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the bicarbonate baseline: Bicar0 scaled by (CHLORIDE/100)^-1.18, reference 100 mmol/L per Heming 2011 Results ('standardized to ... a serum chloride level of 100 mmol/L'). Cohort median 96 mmol/L (range 69-108), Table 1.",
      source_name = "chloride"
    ),
    CONMED_STEROID = list(
      description = "Concomitant systemic corticosteroid administration indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no systemic corticosteroid)",
      notes = "Multiplicative factor of 1.092 on the bicarbonate baseline when systemic corticosteroid is coadministered during acetazolamide treatment (Heming 2011 Table 2). 10 of 68 patients (14.7%), Table 1 'Systemic glucocorticoid'. Time-fixed per subject in this analysis.",
      source_name = "systemic glucocorticoid"
    ),
    DOSE_FUROSEMIDE_MGD = list(
      description = "Concomitant furosemide total daily dose",
      units = "mg/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Saturable reduction of the bicarbonate turnover-loss rate: kout scaled by [1 - DOSE_FUROSEMIDE_MGD/(DOSE_FUROSEMIDE_MGD + Fur50)] with Fur50 = 187 mg/day the dose halving kout (Heming 2011 Results). Zero when no furosemide is given (reference category). 32 of 68 patients (47.1%) received furosemide (Table 1); Figure 3B explores 20-160 mg/day.",
      source_name = "furosemide dosage"
    )
  )

  covariatesDataExcluded <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      notes = "Screened as a surrogate for total body water (the volume of distribution of bicarbonate) but not retained: Heming 2011 Discussion, 'Body weight as a substitute for total body water was not found to affect the response to ACET in our model.' Cohort median 61.8 kg (range 34-142), Table 1."
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      notes = "Screened but not a significant covariate: Heming 2011 Discussion, 'serum creatinine was not a significant covariate, probably because none of our patients had severe renal impairment.' Cohort median 64 umol/L (range 22-202), Table 1."
    ),
    POT = list(
      description = "Serum potassium",
      units = "mmol/L",
      type = "continuous",
      notes = "Listed among the serum electrolytes screened as covariates of interest (Methods / Abstract) but not retained in the final model. Cohort median 3.8 mmol/L (range 2.7-4.6), Table 1."
    )
  )

  compartmentData <- list(
    depot_kpd = list(analyte = "acetazolamide", units = "mg", specimen = "administration site", verified = TRUE),
    bicarbonate = list(analyte = "bicarbonate", units = "mmol/L", specimen = "serum", verified = TRUE)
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
    disease_state = "Invasively (mechanically) ventilated chronic obstructive pulmonary disease (COPD) patients during the weaning period, with metabolic alkalosis; treated with acetazolamide. SAPS II at ICU admission median 47 (range 20-95); baseline serum bicarbonate median 37.5 mmol/L (range 27-58); serum chloride median 96 mmol/L (range 69-108).",
    dose_range = "Acetazolamide 250 or 500 mg two times daily (nasogastric or intravenous; modelled as intravenous for all patients).",
    regions = "France (single tertiary-care medical ICU)",
    notes = "Observational retrospective single-centre study, 2000-2010; 207 serum bicarbonate observations (median 3 per patient, range 1-6). Baseline characteristics in Heming 2011 Table 1; parameter estimates in Table 2. Model fit in Monolix 3.1."
  )

  paper_specific_compartments <- "bicarbonate"

  ini({
    # Acetazolamide K-PD elimination rate. Half-life fixed at 6 h = 0.25 day
    # (Heming 2011 Methods, from the literature); kel = log(2)/0.25 = 2.7726 /day.
    lkel <- fixed(log(2.7726))
    label("Acetazolamide K-PD elimination rate (1/day)")

    # Bicarbonate turnover-model structural parameters (Heming 2011 Table 2,
    # final Monolix estimates; %rse in parentheses).
    lrbase <- log(35.5)
    label("Typical serum bicarbonate baseline Bicar0 (mmol/L)") # Table 2 'Bicar0, mmol/L' = 35.5 (2% rse)
    lkout <- log(0.395)
    label("Typical bicarbonate turnover-loss rate kout (1/day)") # Table 2 'kout' = 0.395 (17% rse); the table unit 'mmol/day' is a mislabel (kout is a first-order rate, 1/day, per Methods)
    lea50 <- log(117)
    label("Acetazolamide amount for half-maximal effect A50 (mg)") # Table 2 'A50' = 117 (18% rse); 'ACET dosage that induces 50% of the maximal effect'
    led50_furosemide <- log(187)
    label("Furosemide daily dose halving kout Fur50 (mg/day)") # Table 2 'Fur50' = 187 (21% rse); 'dose of furosemide that induces a 50% decrease of kout'

    # Maximal fractional increase in bicarbonate elimination. Fixed at 1
    # because Emax and A50 were not simultaneously identifiable (Heming 2011
    # Results: 'It was not possible to simultaneously determine the Emax and
    # A50 parameters. We therefore decided to assign Emax a value of 1.').
    # lemax = log(1) = 0.
    lemax <- fixed(0)
    label("Maximal fractional increase in bicarbonate elimination Emax (unitless)")

    # Covariate effects on the bicarbonate baseline Bicar0 (Heming 2011 Table 2).
    cov_saps_ii_rbase <- -0.112
    label("Power exponent of (SAPS_II/50) on Bicar0 (unitless)") # Table 2 'x SAPS II effect (SAPS II/50)' = -0.112 (39% rse)
    cov_chloride_rbase <- -1.18
    label("Power exponent of (CHLORIDE/100) on Bicar0 (unitless)") # Table 2 'x Serum chloride effect (chloride/100)' = -1.18 (17% rse)
    cov_steroid_rbase <- 1.092
    label("Multiplicative factor on Bicar0 if systemic corticosteroid present (unitless)") # Table 2 'x Corticosteroid effect, if present' = 1.092 (41% rse)

    # Between-subject variability (exponential). Table 2 reports Monolix omega
    # estimates (SD of the log-normal random effect) for Bicar0 and kout only;
    # encoded here as variances omega^2. BSVs were not estimable for the other
    # parameters.
    etalrbase ~ 0.010201 # Table 2 Bicar0 BSV omega = 0.101 (9% rse, shrinkage 0.04); var = 0.101^2
    etalkout ~ 0.627264 # Table 2 kout BSV omega = 0.792 (15% rse, shrinkage 0.27); var = 0.792^2

    # Residual variability (proportional error model; Heming 2011 Results).
    propSd <- 0.04
    label("Proportional residual error on serum bicarbonate (fraction)") # Table 2 'Residual variability' = 0.04 (8% rse)
  })

  model({
    # Fixed structural constants back-transformed to the natural scale.
    kel <- exp(lkel) # acetazolamide K-PD elimination rate (1/day)
    emax <- exp(lemax) # maximal fractional elimination increase (= 1)
    ea50 <- exp(lea50) # acetazolamide amount for half-maximal effect (mg)
    ed50_furosemide <- exp(led50_furosemide) # furosemide daily dose halving kout (mg/day)

    # Covariate-adjusted individual bicarbonate baseline (mmol/L):
    # Bicar0 = TV(Bicar0) * (SAPS II/50)^-0.112 * (chloride/100)^-1.18
    #          * (1.092 if systemic corticosteroid). Heming 2011 Table 2 / Results.
    rbase <- exp(lrbase + etalrbase) *
      (SAPS_II / 50)^cov_saps_ii_rbase *
      (CHLORIDE / 100)^cov_chloride_rbase *
      cov_steroid_rbase^CONMED_STEROID

    # Individual bicarbonate turnover-loss rate, reduced by concomitant
    # furosemide: kout = TV(kout) * [1 - DOSE_FUR/(DOSE_FUR + Fur50)].
    kout <- exp(lkout + etalkout) *
      (1 - DOSE_FUROSEMIDE_MGD / (DOSE_FUROSEMIDE_MGD + ed50_furosemide))

    # Zero-order bicarbonate formation set to hold the drug-free steady state
    # at the baseline: at A = 0, EACET = 1 and d/dt(bicarbonate) = 0 at rbase.
    kin <- rbase * kout

    # Acetazolamide K-PD body amount (mg); dose enters depot_kpd with
    # first-order loss (Heming 2011 Methods, dA/dt = -kelim*A, IV route).
    d/dt(depot_kpd) <- -kel * depot_kpd

    # Acetazolamide stimulates bicarbonate elimination (Heming 2011 Methods):
    # EACET = 1 + Emax * A(t) / (A(t) + A50).
    eacet <- 1 + emax * depot_kpd / (depot_kpd + ea50)

    # Serum bicarbonate turnover (mmol/L), with drug-stimulated loss:
    # d/dt(Bicar) = kin - EACET * kout * Bicar.
    d/dt(bicarbonate) <- kin - eacet * kout * bicarbonate
    bicarbonate(0) <- rbase

    Cc <- bicarbonate
    Cc ~ prop(propSd)
  })
}
