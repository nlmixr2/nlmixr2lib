Morrison_2021_methotrexate <- function() {
  description <- paste(
    "Empirical kinetic model of total methotrexate polyglutamate (MTXglu)",
    "concentration in red blood cells of adults with rheumatoid arthritis",
    "taking weekly oral methotrexate, used to study the effect of missed doses",
    "(Morrison 2021). While weekly dosing continues the red-cell level rises to",
    "a maximum, y = a * (1 - exp(-b * t)) (Equation 1); when doses are missed",
    "or stopped it decays first-order, y = c * exp(-d * t) (Equation 2). The",
    "paper's resumption rule (restart Equation 1 from the time that reproduces",
    "the current level) makes the two equations exactly the switched ODE",
    "d/dt(rbc_mtx) = kacc_rbc * (emax_rbc - rbc_mtx) on treatment and",
    "-keff_rbc * rbc_mtx off treatment, switched by the time-varying",
    "ON_TREATMENT covariate (one record per week). Typical values only: the",
    "paper reports median and range but no variability model."
  )
  reference <- paste(
    "Morrison A, Stauffer ME, Kaufman AS. Effect of Missed Doses on the",
    "Therapeutic Effect of Methotrexate for Rheumatoid Arthritis: A",
    "Pharmacokinetic Modeling Study. Open Access Rheumatol. 2021;13:267-274.",
    "doi:10.2147/OARRR.S329178. Parameter sources: Dalrymple JM et al.",
    "Arthritis Rheum. 2008;58(11):3299-3308 (elimination half-life and",
    "ranges); de Rotte MC et al. Ann Rheum Dis. 2015;74(2):408-414",
    "(MTX-R cohort medians to which a and t1/2(a) were fitted)."
  )
  vignette <- "Morrison_2021_methotrexate"
  units <- list(
    time = "week",
    dosing = "none (weekly methotrexate enters through the ON_TREATMENT switch)",
    concentration = "nmol/L"
  )

  dosing <- character(0)

  compartmentData <- list(
    rbc_mtx = list(
      analyte = "methotrexate polyglutamates (total, MTXglu1-5)",
      units = "nmol/L",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list(
    ON_TREATMENT = list(
      description = "Time-varying weekly adherence indicator: 1 = the weekly oral methotrexate dose for this week was taken, 0 = it was missed (or methotrexate was stopped).",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Morrison 2021 Methods, 'MTXglu Levels with Missed Doses of MTX': doses are taken at the beginning of each week and the level is read at the end of the week. Give one record per week at the START of the week (t = w - 1 for week w) carrying that week's value; rxode2's default last-observation-carried-forward covariate interpolation then applies it over (w - 1, w]. A dose 'missed at week w' in the paper is ON_TREATMENT = 0 on the record at t = w - 1. The active arm corresponds to the dosing in the source cohorts (MTX-R mean 15 mg/week; Dalrymple 2008 median final dose 15 mg/week); the model has no dose term.",
      source_name = "(dosing pattern; Equation 1 vs Equation 2)"
    ),
    BL_MTX_RBC = list(
      description = "Red-cell MTXglu concentration at time 0 (initial condition of rbc_mtx).",
      units = "nmol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Morrison 2021 Table 1 parameter c, 'Starting MTXglu concentration'. Use 0 for a patient initiating methotrexate (Figures 1, 3-5). For the paper's discontinuation-at-steady-state scenario (Figure 2) the authors used c = 0.9 * a = 146.7 nmol/L (Methods, 'Exponential Decay'). Morrison 2021 assumes the Dalrymple 2008 denominator of 8 x 10^12 red blood cells corresponds to 1 L.",
      source_name = "c"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 102L,
    n_studies = 2L,
    age_range = "adults (not reported in Morrison 2021)",
    disease_state = "Rheumatoid arthritis, starting or stopping weekly oral methotrexate",
    dose_range = "Oral methotrexate weekly; MTX-R mean (SD) 15 (2) mg/week; Dalrymple 2008 median starting 10 mg/week titrated to median 15 mg/week; Dalrymple 2008 discontinuation cohort median 12.5 mg/week (range 7.5-20)",
    regions = "Rotterdam, the Netherlands (MTX-R derivation cohort); Dalrymple 2008 site not stated in Morrison 2021",
    notes = "No individual data were fitted. a and t1/2(a) were curve-fitted in SigmaPlot 12 to the median red-cell MTXglu levels at weeks 12, 24 and 36 of the 102-patient MTX-R derivation cohort (de Rotte 2015). The elimination half-life and all lower/upper limits come from Dalrymple 2008 (10 patients initiating MTX for 40 weeks; 10 patients stopping MTX). Missed-dose patterns were taken from the MEMS heat map of the 60-patient NDB adherence study for selected patients (006, 0011, 0017, 0021, 0027, 0034, 008)."
  )

  paper_specific_parameters <- c("lkacc_rbc")

  ini({
    lemax_rbc <- log(163)
    label("Maximum red-cell MTXglu concentration under continued weekly dosing, a (nmol/L)") # Table 1, 'Maximum MTXglu concentration' a, median 163 nmol/L (curve fit to MTX-R)
    lkacc_rbc <- log(log(2) / 6.5)
    label("On-treatment accumulation rate constant, b = LN(2)/t1/2(a) (1/week)") # Table 1, 'Accumulation half-life' t1/2(a), median 6.5 weeks (curve fit to MTX-R); b = log(2)/6.5, printed 0.107
    lkeff_rbc <- fixed(log(log(2) / 3.1))
    label("Off-treatment elimination rate constant, d = -LN(0.5)/t1/2(e) (1/week)") # Table 1, 'Elimination half-life' t1/2(e), median 3.1 weeks (Dalrymple 2008, taken as reported); d = log(2)/3.1, printed 0.22

    addSd_Crbc_mtx <- fixed(0)
    label("Additive residual SD on red-cell MTXglu; none in this deterministic model (nmol/L)") # not reported; the model is a deterministic median-curve calculation
  })

  model({
    emax_rbc <- exp(lemax_rbc)
    kacc_rbc <- exp(lkacc_rbc)
    keff_rbc <- exp(lkeff_rbc)

    rbc_mtx(0) <- BL_MTX_RBC

    # Equation 1, y = a * (1 - exp(-b * x)), is the solution from y(0) = 0 of
    # dy/dx = b * (a - y). On resuming dosing the paper re-enters Equation 1 at
    # the x that reproduces the current level, which is the same as continuing
    # this ODE from the current state. Equation 2, y = c * exp(-d * x), is the
    # solution of dy/dx = -d * y from the level c reached when dosing stopped.
    d/dt(rbc_mtx) <- ON_TREATMENT * kacc_rbc * (emax_rbc - rbc_mtx) -
      (1 - ON_TREATMENT) * keff_rbc * rbc_mtx

    Crbc_mtx <- rbc_mtx
    Crbc_mtx ~ add(addSd_Crbc_mtx)
  })
}
