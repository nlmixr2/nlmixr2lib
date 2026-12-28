Megarbane_2007_insulin <- function() {
  description <- paste0(
    "Toxicokinetic/toxicodynamic (TK/TD) model of intentional insulin ",
    "overdose in six severely insulin-poisoned adults (Megarbane 2007). ",
    "Exogenous plasma insulin declines mono-exponentially (first-order) ",
    "with a terminal half-life of 3.8 h (non-compartmental analysis; ",
    "Figure 4), and the glucose infusion rate (GIR) required to maintain ",
    "euglycaemia follows a maximum-effect (Emax) function of the plasma ",
    "insulin concentration, GIR = Emax * Cc / (EC50 + Cc), with Emax ",
    "29.5 g/h and EC50 46 mIU/L (Table 2 medians; Figure 5). The central ",
    "compartment carries the measured plasma insulin concentration ",
    "directly (unit volume): the paper characterises insulin disposition ",
    "by a non-compartmental half-life only, with no volume or clearance, ",
    "so no structural PK layer is fitted and the concentration state is ",
    "dosed in mIU/L. Typical-value model: the six per-patient Emax, EC50 ",
    "and half-life estimates are reported only as medians, so no ",
    "inter-individual variability is available and the residual-error ",
    "magnitudes are placeholders. Plasma insulin concentration (Cc) and ",
    "glucose infusion rate (GIR) are separate outputs."
  )
  reference <- paste(
    "Megarbane B, Deye N, Bloch V, Sonneville R, Collet C, Launay JM,",
    "Baud FJ. Intentional overdose with insulin: prognostic factors and",
    "toxicokinetic/toxicodynamic profiles.",
    "Crit Care. 2007;11(5):R115. doi:10.1186/cc6168."
  )
  vignette <- "Megarbane_2007_insulin"
  units <- list(
    time = "h",
    dosing = "mIU/L",
    concentration = "mIU/L"
  )

  compartmentData <- list(
    central = list(
      analyte = "insulin",
      units = "mIU/L",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "16-60 years",
    disease_state = paste(
      "intentional (self-poisoning) insulin overdose; the six TK/TD",
      "patients comprised three nondiabetic, two type 1 diabetic and one",
      "type 2 diabetic subject (subset of a 25-patient ICU cohort)"
    ),
    dose_range = "100-1,500 IU self-injected insulin (rapid-, intermediate- or slow-acting)",
    regions = "France (single ICU, 1999-2005)",
    notes = paste(
      "Six deliberately insulin-poisoned patients in whom exogenous",
      "insulin could be isolated (type 1 diabetics with no insulin",
      "re-administration, or nondiabetic/type 2 patients with plasma",
      "insulin > 20 mU/L and suppressed C-peptide < 0.5 ng/mL).",
      "Per-patient Emax, EC50 and terminal half-life in Table 2; model",
      "typical values are the reported medians. Glucose infusion rate was",
      "titrated to keep blood glucose at 10-12 mmol/L."
    )
  )

  ini({
    # Terminal half-life of exogenous insulin: median 3.8 h (Table 2 T1/2
    # median; Figure 4 first-order decline). kel = log(2) / 3.8 = 0.182 /h.
    lkel <- log(log(2) / 3.8)
    label("First-order elimination rate of exogenous plasma insulin (1/h)")
    # Table 2 / abstract: Emax (maximum measured glucose infusion rate)
    # median 29.5 (17.5 to 41.1) g/h.
    lemax <- log(29.5)
    label("Maximum glucose infusion rate, Emax (g/h)")
    # Table 2 / abstract: EC50 (insulin concentration at half-maximal GIR)
    # median 46 (35 to 161) mIU/L.
    lec50 <- log(46)
    label("Plasma insulin concentration at half-maximal GIR, EC50 (mIU/L)")

    # Residual error not reported (six per-patient fits summarised as
    # medians, R^2 0.70-0.98); placeholder magnitudes, not paper-derived.
    propSd <- fixed(0.1)
    label("Proportional residual error on plasma insulin; placeholder (fraction)")
    addSd_GIR <- fixed(2)
    label("Additive residual error on glucose infusion rate; placeholder (g/h)")
  })

  model({
    kel <- exp(lkel)
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Exogenous plasma insulin, first-order mono-exponential decline
    # (Figure 4). Unit-volume central compartment: the state holds the
    # measured concentration (mIU/L), dosed as the initial insulin level.
    d/dt(central) <- -kel * central

    Cc <- central
    # Glucose infusion rate as an Emax function of insulin concentration
    # (Figure 5; E = Emax * C / (EC50 + C), plain Emax, no baseline).
    GIR <- emax * Cc / (ec50 + Cc)

    Cc ~ prop(propSd)
    GIR ~ add(addSd_GIR)
  })
}
