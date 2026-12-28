Mao_2013_levodopa_tapping <- function() {
  description <- paste(
    "Effect-compartment sigmoid Emax population PK/PD model for the finger",
    "tapping rate (taps/min, a surrogate of bradykinesia) after oral",
    "levodopa given as extended-release carbidopa-levodopa capsules (IPX066)",
    "or immediate-release carbidopa-levodopa in advanced Parkinson's disease",
    "with motor fluctuations. tapping = TAPPING_RATE_BL + Emax * Ce^gamma /",
    "(EC50^gamma + Ce^gamma), with the subject's observed baseline tapping",
    "rate as the baseline and dCe/dt = keo * (Cp - Ce). One concentration-",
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
    "Parameter estimates from Table 1 (tapping); equations (1) and (2).",
    "Sister models from the same paper:",
    "modellib('Mao_2013_levodopa_updrs3'),",
    "modellib('Mao_2013_levodopa_dyskinesia')."
  )
  vignette <- "Mao_2013_levodopa"

  depends <- c("CP_LEVODOPA_NGML")

  units <- list(
    time = "h",
    dosing = "N/A (PD-only; the plasma levodopa concentration is a required input covariate)",
    concentration = "ng/mL (CP_LEVODOPA_NGML input covariate and the effect compartment); the observation is a tapping rate in taps/min"
  )

  paper_specific_compartments <- c("tapping")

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
    ),
    TAPPING_RATE_BL = list(
      description = "Observed baseline (pre-dose) finger tapping rate of the subject, used as the model baseline.",
      units = "taps/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Equation (2): 'E0,i is the observed baseline tapping rate for the i-th subject'; it is data, not an estimated parameter, so Table 1 has no tapping E0 row. In Figure 1 the fitted IPX066 and IR CD-LD Day 1 profiles of one subject start from different baselines, so the baseline is taken per treatment period.",
      source_name = "E0,i"
    )
  )

  covariatesDataExcluded <- list(
    FORM_LEVODOPA_ER = list(
      description = "Formulation indicator, IPX066 extended-release capsule versus immediate-release carbidopa-levodopa.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (IR CD-LD)",
      notes = "Screened on Emax and EC50 and not retained ('no statistically significant effect was noted for Emax or EC50, hence a single model described the pharmacodynamics for both IPX066 and IR CD-LD', Results, Tapping).",
      source_name = "treatment (IPX066 or IR CD-LD)"
    ),
    TREATMENT_DAY8 = list(
      description = "Treatment-day indicator, Day 8 (multiple dosing) versus Day 1 (single dose).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Day 1)",
      notes = "Screened on Emax and EC50 and not retained (Results, Tapping).",
      source_name = "treatment day (Day 1 or Day 8)"
    ),
    DIS_PD_HY = list(
      description = "Hoehn and Yahr stage.",
      units = "(categorical)",
      type = "categorical",
      reference_category = "n/a",
      notes = "Examined as a categorical covariate for tapping rate (Methods, Covariate Model Selection); not in the final model (Table 1).",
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
    notes = "Demographics are reported only briefly ('predominantly male (78%) and white (89%), with 85% at Hoehn and Yahr Stage 2 or 3', Results); the full baseline table is in Hauser et al. 2011 (Mov Disord 26:2246-2252). Tapping was recorded every 30 min from 1 h pre-dose to 8 h post-dose on Day 1 and for 12 h on Day 8 of each period, with the most affected arm alternately tapping two keys 20 cm apart for 1 min."
  )

  ini({
    lemax <- log(93.7); label("Maximum increase in tapping rate Emax, taps per minute (1/min)") # Table 1 'Tapping, Emax (Taps/min)' = 93.7 (95% CI 84.4, 104)
    lec50 <- log(1590); label("Effect-site levodopa concentration giving half of Emax, EC50 (ng/mL)") # Table 1 'Tapping, EC50 (ng/mL)' = 1590 (1210, 2080); Results text 1590 (abstract prints 1530)
    lke0 <- log(1.17); label("Effect-compartment equilibration rate constant keo (1/h)") # Table 1 'Tapping, keo (1/h)' = 1.17 (0.87, 1.54); half-life 0.59 h (Results)
    lhill <- log(1.53); label("Hill coefficient gamma of the sigmoid Emax (unitless)") # Table 1 'Tapping, gamma' = 1.53 (1.27, 1.86)

    # Exponential IIV; Table 1 reports omega (SD of the log parameter) x 100,
    # so variance = (value / 100)^2 (see vignette).
    etalemax ~ 0.692224 # Table 1 'omega log(Emax) (%)' = 83.2; 0.832^2
    etalke0 ~ 0.426409 # Table 1 'omega log(keo) (%)' = 65.3; 0.653^2
    etalhill ~ 1.2769 # Table 1 'omega log(gamma) (%)' = 113; 1.13^2

    propSd <- fixed(0); label("Proportional residual error; magnitude not reported (fraction)") # Methods: 'residual error was modeled as proportional'; no estimate in Table 1
  })

  model({
    emax <- exp(lemax + etalemax)
    ec50 <- exp(lec50)
    ke0 <- exp(lke0 + etalke0)
    hill <- exp(lhill + etalhill)

    # Equation (1): biophase driven by the observed plasma levodopa concentration
    d/dt(effect) <- ke0 * (CP_LEVODOPA_NGML - effect)
    ce <- effect
    if (ce < 0) ce <- 0 # a non-integer Hill power of a round-off negative is NaN

    # Equation (2): additive sigmoid Emax on the observed baseline
    tapping <- TAPPING_RATE_BL + emax * ce^hill / (ec50^hill + ce^hill)
    tapping ~ prop(propSd)
  })
}
