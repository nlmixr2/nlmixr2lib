Kobuchi_2020_oxaliplatin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Semi-mechanism-based pharmacokinetic-toxicodynamic",
    "model of oxaliplatin-induced acute (cold) and chronic (mechanical)",
    "allodynia in male Wistar rats given 3, 5 or 8 mg/kg intravenously once",
    "weekly for four weeks (Kobuchi 2020). PK: two-compartment model with",
    "linear elimination (V, ke, k12, k21; per kg body weight). Acute",
    "neuropathy: acetone-test paw withdrawal count = a decaying",
    "animal-handling term plus an indirect-response state whose production",
    "is increased additively by a sigmoid Emax function of plasma",
    "oxaliplatin. Chronic neuropathy: von Frey paw withdrawal threshold",
    "driven by a sigmoid Emax inhibition of production into a five-stage",
    "transit chain. CAUTION: with the published Table 2 values the acute",
    "placebo arm falls to 0.38 withdrawals by day 28 where the paper's own",
    "Figures 4 and 6 show about 1.5, and the chronic arm is more potent at",
    "1-3 mg/kg than Figure 7; values are encoded as printed and the gap is",
    "quantified in the vignette. The two toxicodynamic components are a",
    "record of the publication and are not for prediction; the PK component",
    "reproduces the paper."
  )
  reference <- paste(
    "Kobuchi S, Shimizu R, Ito Y. Semi-Mechanism-Based Pharmacokinetic-",
    "Toxicodynamic Model of Oxaliplatin-Induced Acute and Chronic Neuropathy.",
    "Pharmaceutics. 2020;12(2):125. doi:10.3390/pharmaceutics12020125",
    "(PMCID PMC7076355).",
    sep = " "
  )
  vignette <- "Kobuchi_2020_oxaliplatin_rat"
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "ug/mL",
    pwr = "count (mean paw withdrawals per acetone application)",
    pwt = "g (von Frey filament force)"
  )

  covariateData <- list()

  # The acute-neuropathy indirect-response state and the chronic-neuropathy
  # paw withdrawal threshold are endpoint-specific states of this paper with
  # no reusable canonical counterpart.
  paper_specific_compartments <- c("pwr_drug", "pwt")

  compartmentData <- list(
    central = list(analyte = "oxaliplatin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "oxaliplatin", units = "mg/kg", specimen = "tissue", verified = TRUE),
    pwr_drug = list(
      analyte = "drug-driven acetone-test paw withdrawal count",
      units = "count",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect1 = list(
      analyte = "von Frey threshold transit stage 1",
      units = "g",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect2 = list(
      analyte = "von Frey threshold transit stage 2",
      units = "g",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect3 = list(
      analyte = "von Frey threshold transit stage 3",
      units = "g",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect4 = list(
      analyte = "von Frey threshold transit stage 4",
      units = "g",
      specimen = "not applicable",
      verified = TRUE
    ),
    effect5 = list(
      analyte = "von Frey threshold transit stage 5",
      units = "g",
      specimen = "not applicable",
      verified = TRUE
    ),
    pwt = list(analyte = "von Frey paw withdrawal threshold", units = "g", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "rat (Wistar)",
    n_subjects = 36,
    n_studies = 1,
    sex = "male",
    sex_female_pct = 0,
    age_range = "10 weeks at the start of the study",
    weight_range = "300-360 g (PK study)",
    disease_state = "Healthy (no tumour); oxaliplatin-induced peripheral neuropathy",
    dose_range = paste(
      "PK study: single 3, 5 or 8 mg/kg intravenous injection into the",
      "jugular vein. TD study: saline or 3, 5 or 8 mg/kg intravenously once",
      "weekly for four weeks."
    ),
    regions = "Japan",
    notes = paste(
      "Section 2.1: 15 rats in the PK study (5 per dose; plasma sampled at",
      "3-120 min after the first dose only, intact oxaliplatin by LC-MS/MS)",
      "and 21 rats in the TD study (Figures 4-5: 4 saline, 4 at 3 mg/kg, 6 at",
      "5 mg/kg, 7 at 8 mg/kg), assessed by the acetone test and the von Frey",
      "filament test on Monday, Wednesday and Friday of each week. Two-stage",
      "fit in Phoenix NLME 8.1 (FOCE-ELS): PK first, then the TD models with",
      "the PK parameters fixed."
    )
  )

  ini({
    # Table 1 'Fixed effect parameters'. Volume is per kg body weight (the
    # dose is in mg/kg); the rate constants are printed in 1/h and are
    # converted to the model's day time unit in model().
    lvc <- log(357.8); label("Central volume V (mL/kg)") # Table 1: V = 357.8 mL/kg (CV% 15.7)
    lkel <- log(3.4); label("Elimination rate constant ke (1/h)") # Table 1: ke = 3.4 1/h (CV% 15.1)
    lk12 <- log(2.6); label("Central-to-peripheral rate constant k12 (1/h)") # Table 1: k12 = 2.6 1/h (CV% 34.2)
    lk21 <- log(1.1); label("Peripheral-to-central rate constant k21 (1/h)") # Table 1: k21 = 1.1 1/h (CV% 30.1)

    # Table 2, acute neuropathy (acetone test). Eq. 1-5.
    lrbase_pwr <- fixed(log(3.1)); label("Baseline acetone-test paw withdrawal count x0,acute (count)") # Table 2: x0,acute = 3.1 times (Fix); Section 2.2.3
    lkdecay_pwr <- fixed(log(0.08)); label("Decay rate constant of the animal-handling effect khandling (1/day)") # Table 2: khandling = 0.08 1/day (Fix); Section 2.2.3
    lkin_pwr <- log(0.004); label("Zero-order production rate of the acute response kin,acute (count/day)") # Table 2: kin,acute = 0.004 times/day (CV% 47.2)
    lkout_pwr <- log(0.06); label("First-order loss rate of the acute response kout,acute (1/day)") # Table 2: kout,acute = 0.06 1/day (CV% 24.2)
    lemax_pwr <- log(10.1); label("Maximum oxaliplatin stimulation of acute-response production Emax,acute (count/day)") # Table 2: Emax,acute = 10.1 times/day (CV% 20.5)
    lec50_pwr <- log(0.36); label("Plasma oxaliplatin at half-maximal acute effect EC50,acute (ug/mL)") # Table 2: EC50,acute = 0.36 ug/mL (CV% 11.3)
    hill_pwr <- fixed(6); label("Hill coefficient of the acute effect gamma,acute (unitless)") # Table 2: gamma,acute = 6 (Fix); Section 2.2.3

    # Table 2, chronic neuropathy (von Frey test). Eq. 6-11; the number of
    # transit stages (n = 5) is fixed structure.
    lrbase_pwt <- fixed(log(8)); label("Baseline von Frey paw withdrawal threshold x0,chronic (g)") # Table 2: x0,chronic = 8 g (Fix); Section 2.2.4
    lkin_pwt <- log(2.7); label("Zero-order production rate of the threshold cascade kin,chronic (g/day)") # Table 2: kin,chronic = 2.7 g/day (CV% 0.66)
    lemax_pwt <- log(168.0); label("Maximum fractional oxaliplatin inhibition of threshold production Emax,chronic (unitless)") # Table 2: Emax,chronic = 168.0 (CV% 0.67)
    lec50_pwt <- log(0.43); label("Plasma oxaliplatin at half-maximal chronic effect EC50,chronic (ug/mL)") # Table 2: EC50,chronic = 0.43 ug/mL (CV% 0.67)
    hill_pwt <- fixed(4); label("Hill coefficient of the chronic effect gamma,chronic (unitless)") # Table 2: gamma,chronic = 4 (Fix); Section 2.2.4

    # Inter-individual variability (exponential; Sections 2.2.2 and 2.2.4).
    # The tables print omega in percent; read as omega x 100, so
    # omega^2 = (pct / 100)^2, the convention used for the same group's
    # Phoenix NLME tables in Kobuchi_2021_oxaliplatin_rat and
    # Kobuchi_2025_dapagliflozin. The acute model carries no IIV (Section 3.2).
    etalvc ~ 0.179776 # Table 1: omega V = 42.4%; 0.424^2
    etalkel ~ 0.164836 # Table 1: omega ke = 40.6%; 0.406^2
    etalk12 ~ 0.294849 # Table 1: omega k12 = 54.3%; 0.543^2
    etalk21 ~ 0.8281 # Table 1: omega k21 = 91.0%; 0.910^2
    etalkin_pwt ~ 0.063504 # Table 2: omega kin,chronic = 25.2%; 0.252^2
    etalec50_pwt ~ 0.079524 # Table 2: omega EC50,chronic = 28.2%; 0.282^2

    propSd <- 0.219; label("Proportional residual error on plasma oxaliplatin (fraction)") # Table 1: sigma C = 21.9% (proportional; Section 2.2.2)
    propSd_pwr <- 0.321; label("Proportional residual error on the acetone-test withdrawal count (fraction)") # Table 2: xacute proportional error = 32.1%
    addSd_pwt <- 1.3; label("Additive residual error on the von Frey withdrawal threshold (g)") # Table 2: xchronic additive error = 1.3 g
  })
  model({
    # PK (Table 1), rate constants converted from 1/h to 1/day.
    vc <- exp(lvc + etalvc)
    kel <- exp(lkel + etalkel) * 24
    k12 <- exp(lk12 + etalk12) * 24
    k21 <- exp(lk21 + etalk21) * 24

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg/kg divided by mL/kg is mg/mL; x 1000 gives ug/mL.
    Cc <- 1000 * central / vc

    # Acute neuropathy, Eq. 1-5. The handling term decays from the start of
    # the study (t = 0); the drug-driven state starts at zero (Eq. 3).
    rbase_pwr <- exp(lrbase_pwr)
    kdecay_pwr <- exp(lkdecay_pwr)
    kin_pwr <- exp(lkin_pwr)
    kout_pwr <- exp(lkout_pwr)
    emax_pwr <- exp(lemax_pwr)
    ec50_pwr <- exp(lec50_pwr)
    eff_pwr <- emax_pwr * Cc^hill_pwr / (ec50_pwr^hill_pwr + Cc^hill_pwr)
    d/dt(pwr_drug) <- kin_pwr + eff_pwr - kout_pwr * pwr_drug
    handling_pwr <- rbase_pwr * exp(-kdecay_pwr * t)
    pwr <- pwr_drug + handling_pwr

    # Chronic neuropathy, Eq. 6-11: production into the first of five
    # transit stages is inhibited by (1 - E); every stage starts at the
    # baseline threshold, its drug-free steady state.
    rbase_pwt <- exp(lrbase_pwt)
    kin_pwt <- exp(lkin_pwt + etalkin_pwt)
    kout_pwt <- kin_pwt / rbase_pwt
    emax_pwt <- exp(lemax_pwt)
    ec50_pwt <- exp(lec50_pwt + etalec50_pwt)
    eff_pwt <- emax_pwt * Cc^hill_pwt / (ec50_pwt^hill_pwt + Cc^hill_pwt)
    d/dt(effect1) <- kin_pwt * (1 - eff_pwt) - kout_pwt * effect1
    d/dt(effect2) <- kout_pwt * (effect1 - effect2)
    d/dt(effect3) <- kout_pwt * (effect2 - effect3)
    d/dt(effect4) <- kout_pwt * (effect3 - effect4)
    d/dt(effect5) <- kout_pwt * (effect4 - effect5)
    d/dt(pwt) <- kout_pwt * (effect5 - pwt)
    effect1(0) <- rbase_pwt
    effect2(0) <- rbase_pwt
    effect3(0) <- rbase_pwt
    effect4(0) <- rbase_pwt
    effect5(0) <- rbase_pwt
    pwt(0) <- rbase_pwt

    Cc ~ prop(propSd)
    pwr ~ prop(propSd_pwr)
    pwt ~ add(addSd_pwt)
  })
}
