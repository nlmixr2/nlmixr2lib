vandenBerg_2026_polymyxinB_AbaumanniiBV562 <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female CD-1; thigh infection with",
    "Acinetobacter baumannii BV562, polymyxin B MIC 0.5 mg/L). Polymyxin",
    "B PK/PD model from the dose-response study of van den Berg 2026",
    "(Figure 1). The one-compartment subcutaneous PK model of",
    "vandenBerg_2026_polymyxinB, at its typical values, gives the unbound",
    "AUC over the first 24 h of treatment (fAUC0-24, unbound fraction 0.2);",
    "a variable-slope (four-parameter) sigmoid Emax model of fAUC0-24/MIC",
    "then gives the change in thigh bacterial burden between the start of",
    "treatment and 24 h (dlog10cfu, log10 cfu per thigh; positive = net",
    "growth). The observed output log_cfu adds that change to the",
    "start-of-therapy burden (6.28 log10 cfu per thigh, the shared cohort",
    "average). The index is meant to be read at t = 24 h; before 24 h it",
    "reflects only the exposure accumulated so far. The paper prints R^2",
    "(0.8169) and the fAUC/MIC targets for stasis (1.0), 1-log10 kill",
    "(1.0) and 2-log10 kill (1.1) (Table 2) but no Emax coefficients.",
    "The maintainers fixed the upper plateau to the control growth read",
    "from Figure 1 (+2.0 log10 cfu, shared across strains) and solved the",
    "lower plateau, the EC50 and the Hill coefficient so the curve",
    "reproduces the three Table 2 fAUC/MIC targets of this strain exactly.",
    "For this strain the published stasis and 1-log10 kill targets both round to fAUC/MIC 1.0, so the Hill coefficient is only bounded below; it was capped at 20 (a near-vertical step at fAUC/MIC about 1), reproducing the step shape drawn in Figure 1 and the stasis and 2-log10 kill targets. No residual error was reported, so addSd is held at 0."
  )
  reference <- paste(
    "van den Berg S, Pieren M, Sassen SDT, de Jong WAM, Boonman CSC, Dale",
    "GE, Muller AE. The pharmacodynamics of polymyxin B in Acinetobacter",
    "baumannii in murine thigh and lung infection models. J Antimicrob",
    "Chemother. 2026;81(4):dkag097. doi:10.1093/jac/dkag097"
  )
  vignette <- "vandenBerg_2026_polymyxinB"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "mg/L (Cc); log10 cfu per thigh (log_cfu)"
  )

  paper_specific_compartments <- c("auc_0_24_unbound")

  compartmentData <- list(
    depot = list(analyte = "polymyxin B (B1 + B2)", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "polymyxin B (B1 + B2)", units = "mg/kg", specimen = "plasma", verified = TRUE),
    auc_0_24_unbound = list(analyte = "polymyxin B (B1 + B2)", units = "mg*h/L", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, outbred, female; neutropenic)",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = "7-8 weeks",
    weight_range = "24.8 +/- 1.7 g",
    sex_female_pct = 100,
    organism = "Acinetobacter baumannii BV562; polymyxin B MIC 0.5 mg/L by broth microdilution",
    disease_state = paste(
      "Neutropenic (cyclophosphamide) mice infected intramuscularly in each",
      "thigh with about 2 x 10^5 cfu, treated from 2 h after infection"
    ),
    dose_range = "1-32 mg/kg subcutaneously every 12 h for 24 h (total daily dose 2-64 mg/kg)",
    regions = "The Netherlands (Erasmus MC, Rotterdam)",
    notes = paste(
      "Thigh-infected neutropenic mice, dose levels with three mice each;",
      "bacterial burden counted at the start of treatment (t = 0, three",
      "mice) and 24 h after the first dose (individual mice). The drug",
      "effect is Delta log10 cfu (t = 0 mean minus t = 24 h). The fAUC/MIC",
      "index was computed from the typical population PK with an unbound",
      "fraction of 0.2; all eight strains share a polymyxin B MIC of 0.5",
      "mg/L."
    )
  )

  ini({
    # Population PK (Table 1), typical values for a virtual 1 kg mouse. The
    # authors computed the PK/PD index from the typical PK, so no
    # between-subject variability is carried here.
    lka <- log(7.57)
    label("Absorption rate constant ka (1/h)") # Table 1 'ka (h-1)' = 7.57
    lvc <- log(1.64)
    label("Apparent central volume of distribution Vc/F (L/kg)") # Table 1 'Vc (L/kg/F)' = 1.64
    lcl <- log(0.27)
    label("Apparent clearance CL/F (L/h/kg)") # Table 1 'CL (L/kg/h/F)' = 0.27

    # Unbound fraction and isolate MIC, both measured inputs to the index.
    fu <- fixed(0.2)
    label("Unbound fraction of polymyxin B in mouse plasma (fraction)") # Methods, 20% unbound fraction used for fAUC
    mic <- fixed(0.5)
    label("Broth-microdilution MIC of A. baumannii BV562 (mg/L)") # Methods, all eight strains MIC 0.5 mg/L

    # Variable-slope sigmoid Emax of fAUC0-24/MIC (GraphPad Prism 9.5.1).
    # Upper plateau e0 fixed to control growth read from Figure 1 (+2.0
    # log10 cfu, shared); lower plateau, ec50 and Hill solved to reproduce
    # the Table 2 targets of this strain (stasis 1.0, 1-log10 kill
    # 1.0, 2-log10 kill 1.1).
    le0 <- log(2.000)
    label("24 h change in thigh burden without drug, upper plateau e0 (log10 CFU)") # Figure 1 control growth (digitised; +2.0, shared)
    lemax <- log(4.8461)
    label("Span from upper to lower plateau, emax (log10 CFU)") # Figure 1 + Table 2, solved to reproduce targets (lower plateau -2.846)
    lec50 <- log(1.0178)
    label("fAUC0-24/MIC at half the maximum effect, ec50 (unitless)") # Table 2, solved to reproduce targets
    lhill <- log(20.000)
    label("Hill coefficient of the fAUC0-24/MIC effect curve (unitless)") # Table 2, solved to reproduce targets

    # Bacterial burden at the start of therapy, the shared average across
    # strains (the paper gives only the pooled mean and a range, not a
    # per-strain value); it anchors the absolute burden but not the change.
    log10_cfu0 <- fixed(6.28)
    label("Bacterial burden at the start of therapy; per thigh (log10 CFU)") # Results, average 1.9e6 cfu/thigh; log10(1.9e6)

    # The paper reports R^2 and targets only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per thigh (log10 CFU)") # not reported
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    kel <- cl / vc

    e0 <- exp(le0)
    emax <- exp(lemax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    Cc <- central / vc

    # Unbound AUC over the first 24 h after the first dose; the state is
    # constant after 24 h, so the index holds its 24 h value from then on.
    d/dt(auc_0_24_unbound) <- fu * Cc * (t < 24)
    aucmic_unbound <- auc_0_24_unbound / mic

    # Change in log10 cfu per thigh from the start of treatment to 24 h;
    # e0 at zero exposure, approaching e0 - emax at high exposure. The
    # observed output adds this change to the start-of-therapy burden.
    dlog10cfu <- e0 - emax * aucmic_unbound^hill / (aucmic_unbound^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
