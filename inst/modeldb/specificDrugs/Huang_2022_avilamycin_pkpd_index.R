Huang_2022_avilamycin_pkpd_index <- function() {
  description <- paste0(
    "Veterinary (pig). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of avilamycin, an orthosomycin feed antibiotic, against Clostridium ",
    "perfringens type A strain HS42 incubated for 24 h in ileal content collected through a ",
    "T-shaped ileal cannula from pigs after a single 4 mg/kg oral dose. Huang 2022 section 2.5.5 ",
    "prints E = E0 - PDmax * C^N / (C^N + EC50^N), where E is the SIGNED change in log10 CFU/mL ",
    "over the 24 h incubation (positive = net growth, negative = net kill), E0 is the change in ",
    "drug-free ileal content, PDmax is the maximal effect relative to E0, and C is the PK/PD index ",
    "(AUC0-24h/MIC)ex (h). Table 5: E0 = 2.53 log10 CFU/mL, PDmax = 6.91 log10 CFU/mL, ",
    "EC50 = 24.99 h, N = 3.76. Solving E = 0, -3 and -4 returns the paper's own targets ",
    "21.60, 36.15 and 53.24 h, and the curve reproduces the Table 4 observed effects (2.27 at ",
    "10.56 h, -2.92 at 35.52 h, -4.37 at saturation). The index is formed as AUC_AVILAMYCIN / mic ",
    "with the HS42 MIC of 0.25 ug/mL, measured in both fluid thioglycollate medium and ileal ",
    "content; in the ex vivo design each ileal-content sample holds one concentration for the ",
    "whole 24 h incubation, so AUC_AVILAMYCIN = 24 h times that concentration (Table 4 prints ",
    "14,044.80 h = 146.30 ug/mL * 24 h / 0.25 ug/mL). The bacterial density bact (CFU/mL) is ",
    "integrated as d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) changes by exactly ",
    "E across each 24 h window. There is no PK component: Huang 2022 analysed the ileal-content ",
    "concentrations non-compartmentally in WinNonlin (plasma was below the limit of detection) ",
    "and published no structural PK model, so exposure enters as the covariate AUC_AVILAMYCIN. ",
    "Neither between-animal variability nor a residual error magnitude was reported, so there ",
    "are no etas and addSd is fixed at 0; the model is intended for typical-value simulation."
  )
  reference <- paste(
    "Huang A, Luo X, Xu Z, Huang L, Wang X, Xie S, Pan Y, Fang S, Liu Z, Yuan Z, Hao H. (2022).",
    "Optimal Regimens and Clinical Breakpoint of Avilamycin Against Clostridium perfringens",
    "in Swine Based on PK-PD Study.",
    "Frontiers in Pharmacology 13:769539.",
    "doi:10.3389/fphar.2022.769539. PMCID: PMC8908370.",
    "Sigmoid Emax equation (section 2.5.5) and Table 5; MIC of strain HS42 from section 3.2.1;",
    "ex vivo inoculum and indices from Table 4.",
    sep = " "
  )
  vignette <- "Huang_2022_avilamycin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (avilamycin ex vivo AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_AVILAMYCIN")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Clostridium perfringens type A strain HS42 (ex vivo, in pig ileal content)",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_AVILAMYCIN = list(
      description = "Avilamycin area under the ileal-content concentration-time curve over the 24 h ex vivo exposure window (AUC0-24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Huang 2022 section 2.5.5 defines the sigmoid Emax driver C as the ex vivo ",
        "(AUC0-24h/MIC)ex (h). Each ileal-content sample, collected through a T-shaped ileal ",
        "cannula 0-36 h after a single 4 mg/kg oral dose, holds one concentration for the 24 h ",
        "incubation, so AUC0-24h = 24 * C (C in ug/mL): every row of Table 4 satisfies ",
        "(AUC0-24h/MIC)ex = 24 * Cex / 0.25. Total (not unbound) ileal-content concentration. ",
        "Set to 0 for drug-free control content so the sigmoid term vanishes and the predicted ",
        "24 h change reduces to e0."
      ),
      source_name = "AUC0-24h (numerator of the PK/PD index (AUC0-24h/MIC)ex, Huang 2022 section 2.5.5, Tables 4 and 5)"
    )
  )

  population <- list(
    species = "pig (crossbred Duroc x Large White x Landrace, weaned, castrated; ex vivo ileal content)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = NA_character_,
    weight_range = "15 +/- 2 kg",
    sex_female_pct = 0,
    disease_state = "Healthy pigs with a T-shaped ileal cannula (ileal-content donors); ex vivo challenge with C. perfringens",
    dose_range = "Single oral dose of avilamycin 4 mg/kg after a 36 h fast",
    regions = "China (Huazhong Agricultural University, Wuhan)",
    organism = "Clostridium perfringens type A strain HS42, a pathogenic pig isolate (beta2 toxin) chosen by mouse virulence test with an MIC near the wild-type cutoff; avilamycin MIC 0.25 ug/mL in fluid thioglycollate medium and in ileal content",
    notes = paste0(
      "Ex vivo time-kill: HS42 at about 10^5.37 CFU/mL (Table 4 'Count 0 h') incubated in ",
      "ileal-content samples taken 0-36 h after the dose and counted at 24 h. Ileal-content NCA ",
      "(Table 3, mean +/- SD, n = 6): Cmax 146.30 +/- 13.41 ug/mL, Tmax 4 h, terminal half-life ",
      "3.27 +/- 1.08 h, AUC0-24h 428.62 +/- 14.23 h*ug/mL, MRT0-24h 5.25 h, CL/F 0.01 L/h/kg; ",
      "plasma concentrations were below the 0.05 ug/mL limit of detection. MIC distribution of ",
      "120 clinical isolates (Figure 1): 0.015-256 ug/mL, MIC50 0.06 and MIC90 128 ug/mL, ",
      "wild-type cutoff 0.25 ug/mL. Ileal-content binding 0.35 (fu = 0.65) by equilibrium ",
      "dialysis. Table 5 parameters are reported as mean +/- SD. Monte Carlo simulation ",
      "(Crystal Ball, 10,000 pigs, log-normal AUC0-24h) gave a PK/PD cutoff of 8 ug/mL; the ",
      "clinical breakpoint was set at 0.25 ug/mL and the therapeutic dose at 5.2 mg/kg feed ",
      "(0.13 mg/kg body weight) every 12 h."
    )
  )

  ini({
    # Huang 2022 section 2.5.5, as printed:
    #   E = E0 - PDmax * C^N / (C^N + EC50^N)
    # E0 is the 24 h change in drug-free ileal content and PDmax the maximal
    # effect relative to E0 (an increment, hence the canonical limax), so the
    # saturating change is E0 - PDmax = -4.38 log10 CFU/mL. E is signed, so
    # e0 stays on the natural scale.
    #
    # Check against Table 5's own targets: E = 0, -3, -4 solve to
    # C = 21.60, 36.15, 53.25 h (published 21.60, 36.15, 53.24 h).
    e0 <- 2.53
    label("Change in C. perfringens count over 24 h in drug-free ileal content E0 (log10 CFU/mL)") # Huang 2022 Table 5, E0 = 2.53 +/- 0.02 Log10 CFU/mL
    limax <- log(6.91)
    label("Maximal reduction of the 24 h change relative to E0, PDmax (log10 CFU/mL)") # Huang 2022 Table 5, PDmax = 6.91 +/- 0.01 Log10 CFU/mL
    lec50 <- log(24.99)
    label("(AUC0-24h/MIC)ex producing half the maximal effect EC50 (h)") # Huang 2022 Table 5, EC50 = 24.99 +/- 0.21 h
    lhill <- log(3.76)
    label("Hill coefficient N, steepness of the (AUC0-24h/MIC)ex effect curve (unitless)") # Huang 2022 Table 5, Slope (N) = 3.76 +/- 0.08

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.25)
    label("Avilamycin MIC against C. perfringens HS42 (ug/mL)") # Huang 2022 section 3.2.1: MIC of HS42 0.25 ug/mL in FT medium and in ileal content

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(5.37)
    label("log10 starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # Huang 2022 Table 4, column 'Count 0 h (log10 CFU/mL)' = 5.37 for every sample

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Huang 2022 (log10 CFU/mL)") # Huang 2022 Table 5 reports parameter SDs only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index (AUC0-24h/MIC)ex (h)
    aucmic <- AUC_AVILAMYCIN / mic

    # Huang 2022 section 2.5.5: signed 24 h change in log10 CFU/mL.
    effect <- e0 - imax * aucmic^hill / (aucmic^hill + ec50^hill)

    # Spread the 24 h change uniformly so log10(bact) moves by exactly
    # `effect` over each 24 h window:
    #   d(log10 N)/dt = effect / 24  =>  dN/dt = ln(10) * (effect / 24) * N
    d/dt(bact) <- log(10) * (effect / 24) * bact
    bact(0) <- 10^log10_cfu0

    # log10 CFU/mL with a 1 CFU/mL floor so the log stays finite.
    log_cfu <- log10(bact + 1)
    log_cfu ~ add(addSd)
  })
}
