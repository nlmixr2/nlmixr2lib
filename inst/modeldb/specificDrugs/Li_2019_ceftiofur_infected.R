Li_2019_ceftiofur_infected <- function() {
  description <- paste0(
    "Preclinical (pig, Duroc x Landrace x Yorkshire crossbred). Ex vivo sigmoid Emax PK/PD-integration ",
    "model for the antibacterial effect of ceftiofur sodium (measured as its active metabolite ",
    "desfuroylceftiofur, DFC) against Haemophilus parasuis strain SW124 (serotype 4) incubated for 24 h ",
    "in plasma sampled from H. parasuis-INFECTED pigs after a single 10 mg/kg intramuscular dose. ",
    "Li 2019 fitted the Hill equation in WinNonlin with Ce = AUC24h/MIC (h) and E = the signed change ",
    "in log10 CFU/mL over the 24 h incubation (positive = net growth, negative = net kill). The printed ",
    "equation E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N) gives E = Emax at zero exposure, which ",
    "contradicts the drawn curve of Figure 7 (it starts at E0 = +2.12 and levels off at Emax = -6.54), ",
    "so the fit is encoded as E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N); with Table 2 values this ",
    "form matches the drawn Figure 7 curve to a median 0.01 log10. Parameters from Li 2019 Table 2, ",
    "column 'Infected pigs': Emax = -6.543 log10 CFU, EC50 = 241.774 h, E0 = 2.120 log10 CFU, N = 2.171. ",
    "Table 2 also prints the AUC24h/MIC targets for E = 0, -3 and -4 (36.006, 71.637, 90.619 h); these ",
    "are exactly one quarter of the values the fitted curve gives (143.9, 286.5, 362.3 h), which the ",
    "vignette documents. The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) changes by exactly E over each 24 h ",
    "window. There is NO PK component: Li 2019 Table 1 reports only ka, AUC, AUMC, MRT, Cmax, Tmax, ",
    "half-lives, Vd/F and CL/F for its WinNonlin two-compartment fit (no intercompartmental clearance ",
    "or peripheral volume), so exposure enters as the covariate AUCMIC_CEFTIOFUR. That covariate carries ",
    "the AUC24h/MIC RATIO because none of the paper's printed MICs reproduces its own index axis (see ",
    "the covariate notes). Neither between-animal variability nor a residual error magnitude was ",
    "reported, so there are no etas and addSd is fixed at 0. Sibling model: Li_2019_ceftiofur_healthy ",
    "(the healthy-pig plasma fit of the same experiment)."
  )
  reference <- paste(
    "Li X-D, Chi S-Q, Wu L-Y, Liu C, Sun T, Hong J, Chen X, Chen X-G, Wang G-S, Yu D-J. (2019).",
    "PK/PD modeling of Ceftiofur Sodium against Haemophilus parasuis infection in pigs.",
    "BMC Veterinary Research 15:272. doi:10.1186/s12917-019-2008-4. PMCID: PMC6676638.",
    "Model equation: Methods, 'Data processing and the establishment of a PK/PD model';",
    "parameter values: Table 2, column 'Infected pigs'; fitted curve and data: Figure 7.",
    sep = " "
  )
  vignette <- "Li_2019_ceftiofur"

  units <- list(
    time = "h",
    dosing = "h (ceftiofur AUC24h/MIC index, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUCMIC_CEFTIOFUR")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(analyte = "Haemophilus parasuis strain SW124", units = "CFU/mL", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    AUCMIC_CEFTIOFUR = list(
      description = "Ceftiofur (as desfuroylceftiofur) PK/PD index: area under the plasma concentration-time curve over 24 h divided by the MIC (AUC24h/MIC); in the ex vivo design, 24 h times the static plasma-sample concentration divided by the MIC",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Li 2019 defines the Hill-equation driver Ce as AUC24h/MIC, 'the product of the culture time ",
        "and diluted concentration ... divided by the MIC measured in vitro', and reports EC50 and the ",
        "Table 2 targets in those units (h). It is carried as a ratio because the printed MICs do not ",
        "reconstruct the index axis of Figures 6 and 7: pairing the digitised Figure 2 DFC means of ",
        "infected pigs at 18, 24, 36 and 48 h with the matching Figure 7 points (identified by their ",
        "24 h kill in Figure 5) gives 24 h x C / index = 0.086-0.091 ug/mL, whereas the paper prints ",
        "0.003125 ug/mL (Abstract; 0.03125 in the Results text) in TSB and 0.00625 ug/mL in plasma, and ",
        "the dilution of the plasma is not stated. Set to 0 for drug-free control plasma so the sigmoid ",
        "term vanishes and the predicted 24 h change reduces to e0."
      ),
      source_name = "AUC24 h/MIC (Li 2019 Methods, 'Data processing and the establishment of a PK/PD model'; Table 2; x-axis of Figures 6 and 7)"
    )
  )

  population <- list(
    species = "pig (Duroc x Landrace x Yorkshire three-way crossbred, ex vivo plasma)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "14.96 +/- 0.47 kg mean body weight (all 20 piglets)",
    sex_female_pct = NA_real_,
    organism = "Haemophilus parasuis standard strain SW124 (serotype 4; China Institute of Veterinary Drug Control). Ceftiofur MIC 0.003125 ug/mL in TSB (Abstract; printed 0.03125 in the Results text), MBC 0.0125 ug/mL, MPC 0.032 ug/mL; in plasma medium MIC 0.00625 and MBC 0.025 ug/mL",
    system = "Ex vivo time-kill: H. parasuis (1.0 x 10^5 CFU/mL per Methods; the t = 0 points of Figures 4 and 5 sit at about 6.4 log10 CFU/mL) incubated for 24 h at 37 C in heat-inactivated, filtered plasma sampled at 0-48 h after the dose; counts at 0, 1, 2, 4, 8, 12 and 24 h",
    disease_state = "Experimental H. parasuis infection (Glasser's disease): 1 mL of about 3.0 x 10^9 CFU/mL injected intraperitoneally 4 h before dosing; fever, vomiting, dyspnoea, lameness and ataxia",
    dose_range = "single intramuscular dose of ceftiofur sodium 10 mg/kg, 4 h after the bacterial challenge",
    regions = "China (Fujian Agriculture and Forestry University, Fuzhou)",
    notes = paste0(
      "Twenty piglets were randomised to a control (healthy, n = 8) group and test (n = 6 x 2) groups. ",
      "Plasma DFC by HPLC at 0, 0.25, 0.67, 1, 1.5, 2, 3, 5, 7, 10, 14, 18, 24, 36 and 48 h. Table 1 ",
      "non-compartmental-style summaries for infected pigs (WinNonlin two-compartment fit, mean +/- SD): ",
      "ka 0.537 1/h, AUC 126.498 h*ug/mL, Cmax 11.504 ug/mL, Tmax 2.226 h, T1/2ke 11.247 h, Vd/F 1.649 L/kg, ",
      "CL/F 79.837 mL/h/kg; not significantly different from healthy pigs. The paper's recommended doses ",
      "for infected pigs are 0.599, 1.191 and 1.507 mg/kg for bacteriostatic, bactericidal (E = -3) and ",
      "eradication (E = -4) effects."
    )
  )

  ini({
    # Li 2019 Methods, 'Data processing and the establishment of a PK/PD
    # model', printed: E = Emax - (Emax - E0) * Ce^N / (Ce^N + EC50^N).
    # With the Table 2 values that form starts at Emax (-6.543) at zero
    # exposure; Figure 7 draws the fitted curve starting at E0 (+2.12) and
    # levelling off at Emax, so the canonical form below is used:
    #   E = e0 + (emax - e0) * Ce^N / (Ce^N + EC50^N)
    # e0 and emax are signed log10 CFU/mL changes and stay on the natural
    # scale.
    e0 <- 2.120
    label("Change in H. parasuis count in drug-free plasma over 24 h E0 (log10 CFU/mL)") # Li 2019 Table 2, Infected pigs, E0 (lg CFU) = 2.120

    emax <- -6.543
    label("Change in H. parasuis count over 24 h at saturating exposure Emax (log10 CFU/mL)") # Li 2019 Table 2, Infected pigs, Emax (lg CFU) = -6.543

    lec50 <- log(241.774)
    label("AUC24h/MIC producing half the maximum effect EC50 (h)") # Li 2019 Table 2, Infected pigs, EC50 (h) = 241.774

    lhill <- log(2.171)
    label("Hill coefficient N of the AUC24h/MIC effect curve (unitless)") # Li 2019 Table 2, Infected pigs, N = 2.171

    # Experimental design input, not an estimate.
    log10_cfu0 <- fixed(6.4)
    label("log10 starting bacterial density in the ex vivo plasma incubation (log10 CFU/mL)") # Digitised by the maintainers from the t = 0 points of Li 2019 Figures 4 and 5 (6.36); Methods state 1.0 x 10^5 CFU/mL

    # No residual SD is reported for the Hill-equation fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; 0; not reported in Li 2019 (unitless)") # Li 2019 Table 2 reports point estimates only
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Signed 24 h change in log10 CFU/mL: e0 at zero exposure, emax at
    # saturating exposure.
    effect <- e0 + (emax - e0) * AUCMIC_CEFTIOFUR^hill / (AUCMIC_CEFTIOFUR^hill + ec50^hill)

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
