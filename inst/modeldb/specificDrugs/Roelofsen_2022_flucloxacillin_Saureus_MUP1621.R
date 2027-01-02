Roelofsen_2022_flucloxacillin_Saureus_MUP1621 <- function() {
  description <- paste(
    "Preclinical (mouse, neutropenic female CD-1; thigh infection with",
    "Staphylococcus aureus MUP1621, flucloxacillin MIC 0.25 mg/L). Sigmoid",
    "maximum-effect (Emax) exposure-response model from the dose-response",
    "study of Roelofsen 2022 (Figure 1A). The response Cc is the signed",
    "change in thigh bacterial burden between the start of treatment and",
    "24 h (change in log10 CFU per thigh; positive = net growth, negative",
    "= net kill), driven by the PK/PD index %fT > 0.25xMIC (percentage of",
    "the 24 h interval the unbound flucloxacillin concentration exceeds",
    "0.25x the MIC), supplied as the covariate FTMIC_FLUCLOX. The curve is",
    "Cc = e0 + (emax - e0) * FTMIC^hill / (FTMIC^hill + ec50^hill), e0 the",
    "drug-free 24 h change and emax the change at saturating exposure. The",
    "unbound exposure comes from the mouse population PK model",
    "modellib('Roelofsen_2022_flucloxacillin_mouse'). Roelofsen 2022",
    "reports only R^2 (0.9072) and the Table 2 %fT > 0.25xMIC crossings",
    "(stasis 11.42 and 1-log kill 12.41); the maintainers solved EC50 and",
    "the Hill coefficient from the printed crossings with the upper and",
    "lower plateaus digitised from the Figure 1A panel, and the recovered",
    "curve reproduces the Table 2 crossings. No residual error was",
    "reported, so addSd is held at 0. MUP1621 had the lowest S. aureus fit",
    "quality (R^2 0.9072). Its three printed crossings (stasis 11.42,",
    "1-log 12.41, 2-log 30.60 %fT > 0.25xMIC) are not simultaneously",
    "consistent with any single sigmoid: the stasis-to-1-log step is steep",
    "(about 1 %fT unit) while the 1-log-to-2-log step spans 18 units. The",
    "drawn curve of Figure 1A reaches its lower plateau near -2.2 by about",
    "15 %fT, so the packaged curve reproduces the stasis and 1-log",
    "crossings and the digitised plateaus; it crosses -2 log10 at about",
    "14.7 %fT, and the printed 2-log value of 30.60 is not reproducible",
    "(see vignette Errata)."
  )
  reference <- paste(
    "Roelofsen EE, de Winter BCM, van der Spek H, Snijders S, Koch BCP,",
    "van den Berg S, Muller AE. Pharmacodynamics of Flucloxacillin in a",
    "Neutropenic Murine Thigh Infection Model: A Piece of the Puzzle",
    "towards Evidence-Based Dosing. Antibiotics (Basel). 2022;11(8):1049.",
    "doi:10.3390/antibiotics11081049"
  )
  vignette <- "Roelofsen_2022_flucloxacillin"
  units <- list(
    time = "h",
    dosing = "percent (flucloxacillin %fT > MIC PK/PD index, supplied as a covariate)",
    concentration = "log10 CFU (observation: signed 24 h change in bacterial burden per thigh)"
  )

  depends <- c("FTMIC_FLUCLOX")

  covariateData <- list(
    FTMIC_FLUCLOX = list(
      description = "Flucloxacillin percentage-of-interval-above-threshold PK/PD index",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Percentage of the 24 h dosing interval during which the UNBOUND",
        "flucloxacillin concentration exceeds the efficacy threshold for this",
        "isolate, which is 0.25x the MIC (flucloxacillin MIC 0.25 mg/L). On",
        "the PERCENT scale (0-100); the fitted EC50 is on the same scale.",
        "Computed from the mouse population PK model",
        "(Roelofsen_2022_flucloxacillin_mouse) using the non-linear plasma",
        "protein binding fu = 0.0005 * Ctotal + 0.0409. Supply as an",
        "event-table column."
      ),
      source_name = "FTMIC_FLUCLOX (%fT > 0.25xMIC)"
    )
  )

  population <- list(
    species = "mouse (CD-1, outbred, female; neutropenic)",
    n_studies = 1L,
    age_range = "7-8 weeks",
    weight_range = "25 +/- 5 g at infection",
    sex_female_pct = 100,
    organism = "Staphylococcus aureus MUP1621 (flucloxacillin MIC 0.25 mg/L, broth microdilution)",
    disease_state = paste(
      "Neutropenic (cyclophosphamide) mice infected intramuscularly in each",
      "thigh with about 10^8 CFU/mL and treated from 2 h after infection;",
      "bacterial burden counted at the start of treatment and after 24 h.",
      "Dosing regimens of 2-64 mg/kg every 2 h (and, for selected isolates,",
      "every 4 h and every 6 h) spanned a range of %fT > 0.25xMIC exposures."
    ),
    regions = "The Netherlands (Erasmus MC / EDC, Rotterdam)",
    notes = paste(
      "Dose-response fit with a variable-slope sigmoid Emax model in",
      "GraphPad Prism 7.0 (Roelofsen 2022 Figure 1A; R^2 0.9072). MUP1621",
      "had the lowest S. aureus fit quality (R^2 0.9072). Its three printed",
      "crossings (stasis 11.42, 1-log 12.41, 2-log 30.60 %fT > 0.25xMIC) are",
      "not simultaneously consistent with any single sigmoid: the",
      "stasis-to-1-log step is steep (about 1 %fT unit) while the",
      "1-log-to-2-log step spans 18 units. The drawn curve of Figure 1A",
      "reaches its lower plateau near -2.2 by about 15 %fT, so the packaged",
      "curve reproduces the stasis and 1-log crossings and the digitised",
      "plateaus; it crosses -2 log10 at about 14.7 %fT, and the printed",
      "2-log value of 30.60 is not reproducible (see vignette Errata)."
    )
  )

  ini({
    # Sigmoid Emax exposure-response, Roelofsen 2022 Figure 1A. The paper prints
    # only R^2 and the Table 2 %fT > 0.25xMIC crossings; EC50 and the Hill
    # coefficient were solved from those crossings and the upper/lower
    # plateaus digitised from the Figure 1A panel. e0 (upper) and emax (lower)
    # are signed 24 h changes in log10 CFU and stay on the natural scale;
    # EC50 and the Hill coefficient are positive and carried as logs.
    e0 <- 2
    label("Change in log10 CFU per thigh over 24 h at zero exposure e0 (log10 CFU)") # Table 2, 'Staphylococcus aureus MUP1621', %fT > 0.25xMIC: stasis 11.42, 1-log 12.41 (2-log n.a.): upper plateau (digitised)
    emax <- -2.2
    label("Change in log10 CFU per thigh over 24 h at saturating exposure emax; negative = kill (log10 CFU)") # Table 2, 'Staphylococcus aureus MUP1621', %fT > 0.25xMIC: stasis 11.42, 1-log 12.41 (2-log n.a.): lower plateau (digitised)
    lec50 <- log(11.51)
    label("%fT > 0.25xMIC at half the maximal effect EC50 (%)") # Table 2, 'Staphylococcus aureus MUP1621', %fT > 0.25xMIC: stasis 11.42, 1-log 12.41 (2-log n.a.) (solved)
    lhill <- log(12.168)
    label("Hill coefficient of the %fT > 0.25xMIC effect curve (unitless)") # Table 2, 'Staphylococcus aureus MUP1621', %fT > 0.25xMIC: stasis 11.42, 1-log 12.41 (2-log n.a.) (solved)

    # Roelofsen 2022 reports R^2 only, no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change in log10 CFU per thigh; not reported (log10 CFU)") # Roelofsen 2022 reports R^2 only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index driving the sigmoid, supplied as the already-computed
    # percentage of the 24 h interval above threshold (see covariateData).
    t_above_mic_unbound <- FTMIC_FLUCLOX

    # Signed change in log10 CFU per thigh between the start of treatment
    # and 24 h (Roelofsen 2022 Figure 1A y-axis): e0 at zero exposure,
    # approaching emax at saturating exposure.
    Cc <- e0 + (emax - e0) * t_above_mic_unbound^hill / (t_above_mic_unbound^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
