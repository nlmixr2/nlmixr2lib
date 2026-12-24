Mao_2013_levodopa_updrs3 <- function() {
  description <- paste(
    "Effect-compartment sigmoid Imax population PK/PD model for the UPDRS",
    "Part III (motor examination) score after oral levodopa given as",
    "extended-release carbidopa-levodopa capsules (IPX066) or",
    "immediate-release carbidopa-levodopa in advanced Parkinson's disease",
    "with motor fluctuations. updrs3 = E0 * (1 - Imax * Ce^gamma /",
    "(EC50^gamma + Ce^gamma)), with the maximum reduction a fraction of the",
    "estimated baseline and dCe/dt = keo * (Cp - Ce). One concentration-",
    "effect relationship serves both formulations and both study days. The",
    "model has no PK ODE: the observed plasma levodopa concentration",
    "CP_LEVODOPA_NGML is a required time-varying input."
  )
  reference <- paste(
    "Mao Z, Hsu A, Gupta S, Modi NB. Population pharmacodynamics of IPX066:",
    "an oral extended-release capsule formulation of carbidopa-levodopa, and",
    "immediate-release carbidopa-levodopa in patients with advanced",
    "Parkinson's disease. J Clin Pharmacol. 2013;53(5):523-531.",
    "doi:10.1002/jcph.63.",
    "Parameter estimates from Table 1 (UPDRS Part III); equations (1) and (3).",
    "Sister models from the same paper:",
    "modellib('Mao_2013_levodopa_tapping'),",
    "modellib('Mao_2013_levodopa_dyskinesia')."
  )
  vignette <- "Mao_2013_levodopa"

  depends <- c("CP_LEVODOPA_NGML")

  units <- list(
    time = "h",
    dosing = "N/A (PD-only; the plasma levodopa concentration is a required input covariate)",
    concentration = "ng/mL (CP_LEVODOPA_NGML input covariate and the effect compartment); the observation is the UPDRS Part III score in points"
  )

  paper_specific_compartments <- c("updrs3")

  compartmentData <- list(
    effect = list(
      analyte = "levodopa",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    CP_LEVODOPA_NGML = list(
      description = "Plasma levodopa concentration driving the effect compartment. Time-varying; supplied per record.",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Equation (1): 'ci(t) is the observed plasma LD concentration at time t for the i-th individual'. The source fitted the PD model to the observed levodopa concentrations, not to a PK model; supply measured or separately simulated concentrations, and set 0 before the first dose in a levodopa-free subject.",
      source_name = "ci(t)"
    )
  )

  covariatesDataExcluded <- list(
    FORM_LEVODOPA_ER = list(
      description = "Formulation indicator, IPX066 extended-release capsule versus immediate-release carbidopa-levodopa.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IR CD-LD)",
      notes = "Screened on Emax and EC50 and not retained ('Inclusion of treatment effects on Emax or EC50 resulted in no statistically significant decrease in the objective function', Discussion).",
      source_name = "treatment (IPX066 or IR CD-LD)"
    ),
    TREATMENT_DAY8 = list(
      description = "Treatment-day indicator, Day 8 (multiple dosing) versus Day 1 (single dose).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Day 1)",
      notes = "Examined (Methods, Covariate Model Selection); not in the final model (Table 1).",
      source_name = "treatment day (Day 1 or Day 8)"
    ),
    DIS_PD_HY = list(
      description = "Hoehn and Yahr stage.",
      units = "(categorical)",
      type = "categorical",
      reference_category = "n/a",
      notes = "Examined as a categorical covariate for UPDRS Part III (Methods, Covariate Model Selection); not in the final model (Table 1).",
      source_name = "Hoehn and Yahr stage"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    sex_female_pct = 22,
    race_ethnicity = c(White = 89),
    disease_state = "Advanced idiopathic Parkinson's disease with motor fluctuations on a stable carbidopa-levodopa regimen; 85% at Hoehn and Yahr stage 2 or 3.",
    dose_range = "Open-label randomised two-period crossover: IPX066 (extended-release CD-LD capsules, CD:LD 1:4) approximately every 6 h from a conversion table, and IR CD-LD at the prestudy regimen, 8 days each; mean daily levodopa 3054.4 mg (IPX066) and 816.7 mg (IR CD-LD).",
    regions = "Not stated (multicenter Phase 2 study; Hauser 2011 Mov Disord).",
    notes = "Demographics are reported only briefly ('predominantly male (78%) and white (89%), with 85% at Hoehn and Yahr Stage 2 or 3', Results); the full baseline table is in Hauser et al. 2011 (Mov Disord 26:2246-2252). UPDRS Part III (14 items) was assessed in clinic after a single dose (Day 1) and after multiple dosing (Day 8) of each treatment period."
  )

  ini({
    le0 <- log(31.8); label("Baseline UPDRS Part III score E0, score points (unitless)") # Table 1 'UPDRS Part III, E0' = 31.8 (95% CI 29.8, 34.0)
    limax <- log(0.63); label("Maximum fractional reduction of UPDRS Part III from baseline (fraction)") # Table 1 'Emax (% change from baseline)' = 63 (56, 70); Results 'maximum reduction ... was 63% of the baseline value'
    lec50 <- log(812); label("Effect-site levodopa concentration giving half of the maximum reduction, EC50 (ng/mL)") # Table 1 'UPDRS Part III, EC50 (ng/mL)' = 812 (672, 982)
    lke0 <- log(1.80); label("Effect-compartment equilibration rate constant keo (1/h)") # Table 1 'UPDRS Part III, keo (1/h)' = 1.80 (1.24, 2.59); half-life 0.39 h (Results)
    lhill <- log(2.5); label("Hill coefficient gamma of the sigmoid Imax (unitless)") # Table 1 'UPDRS Part III, gamma' = 2.5 (1.7, 3.5)

    # Exponential IIV on every parameter (Methods); Table 1 reports omega
    # (SD of the log parameter) x 100, so variance = (value / 100)^2.
    etale0 ~ 0.037249 # Table 1 'omega E0 (%)' = 19.3; 0.193^2
    etalimax ~ 0.308025 # Table 1 'omega log (Emax; %)' = 55.5; 0.555^2
    etalec50 ~ 1.0201 # Table 1 'omega log (EC50; %)' = 101; 1.01^2
    etalke0 ~ 0.815409 # Table 1 'omega log (keo; %)' = 90.3; 0.903^2
    etalhill ~ 0.732736 # Table 1 'omega log(gamma; %)' = 85.6; 0.856^2

    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)") # Methods: 'residual error was modeled as proportional'; no estimate in Table 1
  })

  model({
    e0 <- exp(le0 + etale0)
    imax <- exp(limax + etalimax)
    ec50 <- exp(lec50 + etalec50)
    ke0 <- exp(lke0 + etalke0)
    hill <- exp(lhill + etalhill)

    # Equation (1): biophase driven by the observed plasma levodopa concentration
    d/dt(effect) <- ke0 * (CP_LEVODOPA_NGML - effect)
    ce <- effect
    if (ce < 0) ce <- 0 # a non-integer Hill power of a round-off negative is NaN

    # Equation (3) with the drug term as a reduction: the paper prints
    # '1 + Emax ...' but tabulates Emax as a positive 63% and describes it as
    # the 'maximum reduction' of an 'inhibitory sigmoid Emax model' (Results).
    updrs3 <- e0 * (1 - imax * ce^hill / (ec50^hill + ce^hill))
    updrs3 ~ prop(propSd)
  })
}
