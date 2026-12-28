Tsuji_2011_vancomycin_CAMRSA20_high <- function() {
  description <- "In vitro (community-associated clinical isolate USA400/Canadian-MRSA-7, CA-MRSA 20, agr dysfunctional). Static-concentration time-kill sigmoid Emax exposure-response model for the bactericidal activity of vancomycin against CA-MRSA 20 (strain USA400/Canadian-MRSA-7), fit at a high initial inoculum of approximately 10^8 CFU/mL. Tsuji 2011 Equation 2 parameterises the effect as E = E0 - Emax * (C:MIC)^H / (EC50^H + (C:MIC)^H), where E is the Log Ratio Change (Equation 1: log10 of the ratio of viable count at 24 h to the count at 0 h; positive = net growth, negative = net kill), E0 is that change in the drug-free control (bacterial growth), Emax is the maximal reduction in log10 CFU/mL, C:MIC is the static vancomycin concentration divided by the isolate MIC, EC50 is the C:MIC giving half-maximal effect and H is the Hill (sigmoidicity) constant. Parameters (Figure 2, panel H): E0 = 1.16, Emax = 2.41 log10 CFU/mL, EC50 = 7.56 (C:MIC), H = 3.12 (R2 = 0.994). There is NO PK component: vancomycin was held at fixed multiples of each isolate MIC in a 24 h static time-kill assay, so exposure enters as the externally supplied covariate CONC_VANCOMYCIN_MGL (the applied concentration in mg/L), which the model divides by the fixed strain mic parameter (1 mg/L) to form the C:MIC on which Equation 2 is parameterised. The parameters are single maximum-likelihood nonlinear-regression estimates with no reported variance components or residual error, so there are no eta parameters and addSd is FIXED at 0; the model is for typical-value simulation. Sibling models from the same paper: Tsuji_2011_vancomycin_HAMRSA7_low, Tsuji_2011_vancomycin_HAMRSA7_high, Tsuji_2011_vancomycin_HAMRSA9_low, Tsuji_2011_vancomycin_HAMRSA9_high, Tsuji_2011_vancomycin_CAMRSA26_low, Tsuji_2011_vancomycin_CAMRSA26_high, Tsuji_2011_vancomycin_CAMRSA20_low."
  reference <- paste(
    "Tsuji BT, McGain C, Rybak MJ, et al.",
    "Impact of accessory gene regulator (agr) dysfunction on vancomycin pharmacodynamics among",
    "Canadian community and health-care associated methicillin-resistant Staphylococcus aureus.",
    "Ann Clin Microbiol Antimicrob. 2011;10:20.",
    "doi:10.1186/1476-0711-10-20. PMCID: PMC3120648.",
    "Model equation: Equations 1-2. Parameter estimates: Figure 2, panel H.",
    sep = " "
  )
  vignette <- "Tsuji_2011_vancomycin"

  units <- list(
    time = "h",
    dosing = "mg/L (applied vancomycin concentration, supplied as a covariate; divided by mic to form C:MIC)",
    concentration = "log10 CFU/mL (observation: Log Ratio Change, the 24 h change in bacterial count)"
  )

  depends <- c("CONC_VANCOMYCIN_MGL")

  covariateData <- list(
    CONC_VANCOMYCIN_MGL = list(
      description = "Applied (static) vancomycin concentration in the time-kill broth, driving the bactericidal effect; divided by the strain mic parameter in model() to form the C:MIC on which Equation 2 is parameterised.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Tsuji 2011 held vancomycin at fixed multiples of each isolate's own MIC (0, 0.25, 1, 4, 16 and 64 x MIC) in a 24 h static time-kill assay. The MIC of this isolate (CA-MRSA 20) was 1 mg/L (Results), so the tested concentrations were 0, 0.25, 1, 4, 16 and 64 mg/L. In the protein-free Brain Heart Infusion broth the total applied concentration is effectively the unbound concentration. The model forms C:MIC = CONC_VANCOMYCIN_MGL / mic; set to 0 for the drug-free growth control so the sigmoid term vanishes and the predicted Log Ratio Change reduces to E0.",
      source_name = "vancomycin concentration at 0-64 x MIC (Tsuji 2011 Time Kill Experiments; Figure 1)"
    )
  )

  population <- list(
    species = "in vitro (CA-MRSA 20, methicillin-resistant Staphylococcus aureus)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    organism = "CA-MRSA 20, a community-associated (USA400/Canadian-MRSA-7) methicillin-resistant Staphylococcus aureus isolate, agr dysfunctional (delta-haemolysin non-producing)",
    system = "Static-concentration time-kill assay in Brain Heart Infusion broth at 35 C with constant shaking; vancomycin at 0, 0.25, 1, 4, 16 and 64 x MIC against a high initial inoculum of approximately 10^8 CFU/mL; viable counts at 0, 4, 8 and 24 h, in duplicate",
    mic_values = c(`CA-MRSA 20` = "1 mg/L"),
    starting_inoculum = "approximately 10^8 CFU/mL",
    concentration_range = "0 (growth control) and 0.25, 1, 4, 16, 64 x MIC",
    disease_state = "not applicable (in vitro)",
    notes = "Four MRSA strains were selected from 40 Canadian Nosocomial Infection Surveillance Program isolates for vancomycin time-kill experiments: two community-associated (CA-MRSA 26, agr functional, USA300; CA-MRSA 20, agr dysfunctional, USA400) and two healthcare-associated (HA-MRSA 7, agr functional; HA-MRSA 9, agr dysfunctional; both USA100). agr function was assessed by delta-haemolysin production. Each strain was tested at a low (10^6 CFU/mL) and a high (10^8 CFU/mL) initial inoculum and fit separately, giving eight independent Hill fits (Figure 2, panels A-H). This file is the high-inoculum fit of CA-MRSA 20."
  )

  ini({
    # =================================================================
    # Tsuji 2011 Figure 2, panel H -- static sigmoid Emax model
    # Equation 2:  E = E0 - Emax * (C:MIC)^H / (EC50^H + (C:MIC)^H)
    # E is the Log Ratio Change (Equation 1), the 24 h change in log10
    # CFU/mL relative to the starting inoculum. E0 (control growth) is
    # positive; Emax is the maximal reduction (subtracted), so the
    # saturating effect is E0 - Emax. E0 stays on the natural scale
    # (a signed log10 difference); Emax and EC50 are positive and
    # carried as logs; H was fit on the natural scale by Systat.
    # These are single nonlinear-regression estimates (R2 = 0.994); the
    # paper reports no SE or variance components.
    e0 <- 1.16
    label("Log Ratio Change over 24 h in the drug-free control E0 (log10 CFU/mL)")  # Tsuji 2011 Figure 2 panel H, E0 = 1.16
    lemax <- log(2.41)
    label("Log maximal reduction in bacterial count Emax over 24 h (log10 CFU/mL)")  # Tsuji 2011 Figure 2 panel H, Emax = 2.41
    lec50 <- log(7.56)
    label("Log C:MIC producing half the maximal effect EC50 (unitless)")  # Tsuji 2011 Figure 2 panel H, EC50 = 7.56
    hill <- 3.12
    label("Hill (sigmoidicity) constant H of the C:MIC-effect curve (unitless)")  # Tsuji 2011 Figure 2 panel H, H = 3.12

    # Strain MIC used to form C:MIC from the applied concentration. Fixed
    # (a measured susceptibility, not an estimate); exposed so a user can
    # re-target the model to an isolate of different susceptibility.
    mic <- fixed(1)
    label("MIC of vancomycin for this strain (mg/L)")  # Tsuji 2011 Results: MIC of CA-MRSA 20 = 1 mg/L

    # Residual error. Tsuji 2011 reports no residual SD for the sigmoid
    # fits (point estimates only), so it is held at zero for
    # typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the Log Ratio Change; 0; not reported in Tsuji 2011 (log10 CFU/mL)")  # Tsuji 2011: no residual error reported
  })

  model({
    emax <- exp(lemax)
    ec50 <- exp(lec50)

    # Vancomycin PD index driving the sigmoid: the applied concentration
    # expressed as a multiple of the strain MIC (Figure 2 x-axis).
    cmic <- CONC_VANCOMYCIN_MGL / mic

    # Tsuji 2011 Equation 2. Cc is the Log Ratio Change (24 h change in
    # log10 CFU/mL): it equals e0 at zero exposure and approaches
    # e0 - emax at saturating exposure.
    Cc <- e0 - emax * cmic^hill / (ec50^hill + cmic^hill)
    Cc ~ add(addSd)
  })
}
