Cao_2015_marbofloxacin_aucmic <- function() {
  description <- paste0(
    "Veterinary (calf). In vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of intramuscular marbofloxacin against Pasteurella multocida CVCC1669 ",
    "(type B, serotype 2) inoculated into subcutaneous tissue cages in calves, with the PK/PD ",
    "index AUC0-24h/MIC in tissue-cage fluid as the driver. Cao 2015 fits ",
    "E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N) in WinNonlin, where E is the SIGNED change ",
    "in log10 CFU/mL in tissue-cage fluid over the 24 h after dosing (positive = net growth, ",
    "negative = net kill) and Ce is the index. The paper's Emax is the change in saline-treated ",
    "cages (+0.74) and its E0 the maximal antibacterial effect (-3.57), the reverse of the usual ",
    "naming, so this file maps the paper's Emax onto the canonical `e0` (effect at zero exposure) ",
    "and the paper's E0 onto the canonical `emax` and writes the algebraically identical ",
    "E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N); no value is altered. EC50 = 18.60 h (Table 2) ",
    "and N = 1.92 (Results text; Table 2 prints only the AUC0-24h/MPC slope 1.85). Solving E = -3 ",
    "gives AUC0-24h/MIC = 49.55 h against the published 3-log10-reduction target of 50.65 h. The ",
    "index is formed as AUC_MARBOFLOXACIN / mic with the tissue-cage-fluid MIC 0.075 ug/mL; ",
    "AUC_MARBOFLOXACIN is the total (bound + unbound) marbofloxacin AUC0-24h in tissue-cage fluid ",
    "from non-compartmental analysis. The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) changes by exactly E across each ",
    "24 h window, starting from the 8.12 log10 CFU/mL measured at the time of dosing. There is no ",
    "PK component: Cao 2015 analysed tissue-cage-fluid concentrations non-compartmentally and ",
    "published no structural PK model. Neither between-animal variability nor a residual error ",
    "magnitude was reported, so there are no etas and addSd is fixed at 0. The companion model ",
    "Cao_2015_marbofloxacin_aucmpc is the paper's parallel fit against AUC0-24h/MPC."
  )
  reference <- paste(
    "Cao C, Qu Y, Sun M, Qiu Z, Huang X, Huai B, Lu Y, Zeng Z. (2015).",
    "In vivo antimicrobial activity of marbofloxacin against Pasteurella multocida",
    "in a tissue cage model in calves.",
    "Frontiers in Microbiology 6:759.",
    "doi:10.3389/fmicb.2015.00759. PMCID: PMC4513234.",
    "Sigmoid Emax equation (Methods, PK/PD Analysis), Table 2 and Results",
    "(Magnitudes of PK/PD Parameters).",
    sep = " "
  )
  vignette <- "Cao_2015_marbofloxacin"
  units <- list(
    time = "h",
    dosing = "h*ug/mL (marbofloxacin AUC0-24h in tissue-cage fluid, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_MARBOFLOXACIN")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Pasteurella multocida CVCC1669 (type B, serotype 2), in vivo in calf tissue-cage fluid",
      units = "CFU/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_MARBOFLOXACIN = list(
      description = "Marbofloxacin area under the tissue-cage-fluid concentration-time curve over the 24 h after an intramuscular dose (AUC0-24h), total drug",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Cao 2015 calculated AUC0-24h for each tissue cage non-compartmentally (WinNonlin 6.2) ",
        "from total marbofloxacin concentrations in tissue-cage fluid sampled 0-48 h after single ",
        "intramuscular doses of 0.3-2.8 mg/kg, and divided it by the tissue-cage-fluid MIC to form ",
        "the index. Per-cage values are not tabulated; Figure 5A spans AUC0-24h/MIC 0 to about ",
        "155 h, that is AUC0-24h 0 to about 11.6 h*ug/mL. Set to 0 for the saline control so the ",
        "sigmoid term vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC24h (numerator of the PK/PD index AUC24h/MIC, Cao 2015 Methods and Table 2)"
    )
  )

  population <- list(
    species = "calf (Luxi Yellow cattle; in vivo subcutaneous tissue-cage infection)",
    n_subjects = 18L,
    n_studies = 1L,
    age_range = "about 8 months",
    weight_range = "145 +/- 24 kg (mean +/- SD)",
    sex_female_pct = 100,
    disease_state = paste0(
      "Healthy calves with two subcutaneously implanted tissue cages (34 mL wiffle balls), each ",
      "infected with about 5 x 10^6 CFU P. multocida 24 h before dosing; counts reached ",
      "8.12 +/- 0.31 log10 CFU/mL at the time of dosing"
    ),
    dose_range = "Single intramuscular marbofloxacin 0 (saline), 0.3, 0.5, 0.8, 1.0, 1.3, 1.6, 2.0 or 2.8 mg/kg; two calves (four cages) per dose group",
    regions = "China (South China Agricultural University, Guangzhou)",
    organism = paste0(
      "Pasteurella multocida CVCC1669 (type B, serotype 2), originally isolated from a calf that ",
      "died of haemorrhagic septicaemia in the United States. Marbofloxacin MIC 0.075 ug/mL and ",
      "MPC 0.3 ug/mL (MPC/MIC = 4); the MIC was determined in tissue-cage fluid and did not change ",
      "in isolates recovered 24 h after treatment"
    ),
    notes = paste0(
      "Four cages in three calves were excluded because of haemorrhage, leaving about 32 cages ",
      "in the PK/PD analysis (Figure 5). Protein binding was 40 +/- 7% in tissue-cage fluid and ",
      "52 +/- 4% in serum, independent of concentration over 0.05-2 ug/mL (Table 1); the index is ",
      "on total drug. Bacteria were counted at 0, 3, 6, 9 and 24 h after dosing (Figure 2; limit of ",
      "detection 400 CFU/mL). AUC0-24h/MIC gave the best correlation with the 24 h change ",
      "(R^2 = 0.8514) versus Cmax/MIC (0.6802) and %T>MIC (0.3942)."
    )
  )

  ini({
    # Cao 2015 Methods (PK/PD Analysis), as printed:
    #   E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N)
    # with Emax defined as 'the change in the infected tissue-cage between
    # 0 and 24 h after the treatment of saline' and E0 as 'the maximum
    # change after i.m administration which represents the maximum
    # antibacterial effect'. Table 2 gives Emax = +0.74 and E0 = -3.57, and
    # Figure 5A starts near +0.7 and plateaus near -3.5.
    #
    # Canonical roles used in this file:
    #   e0   <- paper Emax = +0.74  (effect at zero exposure)
    #   emax <- paper E0   = -3.57  (maximal drug effect)
    # and model() writes E = e0 - (e0 - emax) * Ce^N / (Ce^N + EC50^N).
    # E is signed, so e0 and emax stay on the natural scale.
    #
    # Check against the paper's own target: E = -3 solves to
    # AUC0-24h/MIC = 49.55 h (published 50.65 h, Table 2 and Results).
    e0 <- 0.74
    label("Change in P. multocida count over 24 h in saline-treated cages (log10 CFU/mL)") # Cao 2015 Table 2, 'Emax' = 0.74 Log10(CFU/ml) (the saline-control change; Methods definition)
    emax <- -3.57
    label("Maximal change in P. multocida count over 24 h; negative = reduction (log10 CFU/mL)") # Cao 2015 Table 2, 'E0' = -3.57 Log10(CFU/ml) (the maximum antibacterial effect; Methods definition)
    lec50 <- log(18.60)
    label("AUC0-24h/MIC producing half the maximal effect EC50 (h)") # Cao 2015 Table 2, 'AUC24h/MIC EC50 (h)' = 18.60
    lhill <- log(1.92)
    label("Hill coefficient N, steepness of the AUC0-24h/MIC effect curve (unitless)") # Cao 2015 Results (Magnitudes of PK/PD Parameters): slope of the AUC24h/MIC ratio = 1.92

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.075)
    label("Marbofloxacin MIC against P. multocida CVCC1669 in tissue-cage fluid (ug/mL)") # Cao 2015 Results (In Vitro Susceptibility Testing): MIC 0.075 ug/mL, determined in TCF by broth microdilution (Methods)

    # Experimental design input: mean count at the time of dosing.
    log10_cfu0 <- fixed(8.12)
    label("log10 P. multocida density in tissue-cage fluid at the time of dosing (log10 CFU/mL)") # Cao 2015 Results (Tissue-Cage Infection Model): 8.12 +/- 0.31 log CFU/mL 24 h after inoculation

    # No residual SD is reported for the sigmoid Emax fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Cao 2015 (unitless)") # Cao 2015 reports only R^2 = 0.8514 for the AUC24h/MIC relationship (Figure 3A)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC0-24h/MIC (h)
    aucmic <- AUC_MARBOFLOXACIN / mic

    # Cao 2015 sigmoid Emax with canonical parameter roles: signed 24 h
    # change in log10 CFU/mL, e0 at zero exposure and emax at saturation.
    effect <- e0 - (e0 - emax) * aucmic^hill / (aucmic^hill + ec50^hill)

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
