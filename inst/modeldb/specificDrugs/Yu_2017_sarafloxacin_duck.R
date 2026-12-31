Yu_2017_sarafloxacin_duck <- function() {
  description <- paste0(
    "Veterinary (Muscovy duck). Ex vivo inhibitory sigmoid Emax PK/PD-integration model for the ",
    "antibacterial effect of sarafloxacin against avian pathogenic Escherichia coli O78 incubated ",
    "for 24 h in serum collected from healthy Muscovy ducks after a single 10 mg/kg oral dose. ",
    "Yu 2017 Methods ('PK/PD integration and modeling', eq. 3) writes ",
    "E = Emax - (Emax - E0) * C^N / (C^N + EC50^N), where E is the SIGNED change in log10 CFU/mL ",
    "over the 24 h incubation (positive = net growth, negative = net kill) and C is the PK/PD ",
    "index AUC0-24h/MIC (h). In the Methods equation Emax is the drug-free change and E0 is the ",
    "maximal kill, whereas Table 5 swaps those two labels back and reports Log E0 = 3.58 ",
    "(drug-free control growth) and Log E0 - Log Emax = 8.31 (total span from control growth to ",
    "maximal kill, giving a saturating plateau of -4.73 log10 CFU/mL), together with EC50 = 27.5 h ",
    "and Slope (N) = 3.42. This file encodes the algebraically identical inhibitory form ",
    "E = e0 - imax * C^hill / (C^hill + ec50^hill) with e0 = 3.58 and imax = 8.31 so every ",
    "estimated parameter in ini() matches Table 5 verbatim. The parameterisation reproduces ",
    "Table 5's bacteriostatic (E = 0: 25.35 vs 25.4 h) and bactericidal (E = -3: 40.64 vs 40.6 h) ",
    "targets to within 0.2%; see the vignette for the eradication row (94.5 h corresponds to ",
    "E = -4.61, the empirical LOD plateau of Figure 4, whereas E = -4 solves to 54.51 h). ",
    "The index is formed as AUC_SARAFLOXACIN / mic with the E. coli O78 serum MIC of 0.25 ug/mL ",
    "(Table 3; confirmed by Table 4 ratios and Figure 4 x-axis extent). In the ex vivo design each ",
    "serum sample holds one static concentration C for the 24 h incubation, so ",
    "AUC_SARAFLOXACIN = 24 * C. The bacterial density bact (CFU/mL) is integrated as ",
    "d/dt(bact) = ln(10) * (E / 24) * bact so that log10(bact) changes by exactly E across each ",
    "24 h window. There is no PK component: Yu 2017 analysed serum concentrations ",
    "non-compartmentally only (WinNonlin 5.1, Table 1), so exposure enters as the covariate ",
    "AUC_SARAFLOXACIN. Neither between-animal variance components nor a residual error SD was ",
    "reported, so there are no etas and addSd is fixed at 0 (typical-value simulation only)."
  )
  reference <- paste(
    "Yu Y, Zhou YF, Sun J, Shi W, Liao XP, Liu YH. (2017).",
    "Pharmacokinetic and pharmacodynamic modeling of sarafloxacin against avian pathogenic",
    "Escherichia coli in Muscovy ducks.",
    "BMC Veterinary Research 13:47.",
    "doi:10.1186/s12917-017-0964-0. PMID: 28183350. PMCID: PMC5301423.",
    "Model equation: Methods, 'PK/PD integration and modeling' (eq. 3).",
    "Parameter estimates: Table 5. Serum MIC: Table 3. Non-compartmental PK: Table 1.",
    "PK/PD integration ratios: Table 4. Fitted curve: Figure 4.",
    sep = " "
  )
  vignette <- "Yu_2017_sarafloxacin_duck"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (sarafloxacin ex vivo serum AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation)"
  )

  depends <- c("AUC_SARAFLOXACIN")
  paper_specific_compartments <- c("bact")

  compartmentData <- list(
    bact = list(
      analyte = "Escherichia coli O78 (ex vivo, in Muscovy duck serum)",
      units = "CFU/mL",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_SARAFLOXACIN = list(
      description = "Sarafloxacin area under the serum concentration-time curve over the 24 h exposure window (AUC0-24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Yu 2017 Methods ('PK/PD integration and modeling') drives the sigmoid Emax model with ",
        "C = AUC0-24h/MIC (h). In the ex vivo design each serum sample collected 0-24 h after a ",
        "single 10 mg/kg oral dose holds one concentration C (ug/mL) for the 24 h incubation, so ",
        "AUC0-24h = 24 * C. At the 0.5 h peak ex vivo sample (2.22 ug/mL, Results 'Time-killing ",
        "curves'), 24 * 2.22 / 0.25 = 213.1 h, matching the Figure 4 x-axis extent (up to ~235 h ",
        "across individual ducks). Set to 0 for drug-free control serum so the sigmoid term ",
        "vanishes and the predicted 24 h change equals e0."
      ),
      source_name = "AUC0-24h (numerator of the PK/PD index AUC0-24h/MIC, Yu 2017 Methods eq. 3, Tables 4-5, Figure 4)"
    )
  )

  population <- list(
    species = "duck (Muscovy, healthy; ex vivo serum)",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "100-120 days",
    weight_range = "2.4-2.6 kg",
    sex_female_pct = NA_real_,
    disease_state = "Healthy Muscovy ducks (serum donors); ex vivo challenge with avian pathogenic E. coli O78",
    dose_range = "Single oral (crop) dose of 10 mg/kg BW sarafloxacin (5% soluble powder) in the ex vivo PD arm (n = 12); a parallel i.v. arm (n = 12, 2.5% solution into the left brachial vein at 10 mg/kg BW) supplied reference PK and bioavailability",
    regions = "China (South China Agricultural University, Guangzhou)",
    organism = "Avian pathogenic Escherichia coli (APEC) O78 strain (phylogenetic group B2, isolated from duck colibacillosis); sarafloxacin MIC 0.125 ug/mL and MBC 0.25 ug/mL in Mueller-Hinton broth, MIC 0.25 ug/mL and MBC 0.5 ug/mL in duck serum, MPC 1 ug/mL in MHB (Table 3). E. coli ATCC 25922 used for quality control",
    notes = paste0(
      "24 healthy Muscovy ducks in total (two groups of 12, i.v. and p.o., fasted 12 h pre- and ",
      "6 h post-dose). Only the p.o. arm (n = 12) supplied serum at 0, 0.5, 1, 2, 4, 6, 8, 12 ",
      "and 24 h (mean concentrations 0, 2.22, 1.68, 1.32, 0.75, 0.37, 0.27, 0.13 and 0.04 ug/mL) ",
      "for the ex vivo time-kill assay and sigmoid Emax fit. Serum NCA (Table 1, mean +/- SD): ",
      "p.o. Cmax 2.03 +/- 0.73 ug/mL, Tmax 0.44 +/- 0.16 h, t1/2beta 8.21 +/- 2.31 h, AUC0-24h ",
      "8.26 +/- 1.08 ug*h/mL (Abstract: 8.37 +/- 0.29), CL/F 1.21 +/- 0.17 L/kg/h, Vz/F 14.1 +/- ",
      "3.55 L/kg, F 97.6 +/- 5.32%; i.v. t1/2beta 6.11 +/- 1.97 h, AUC0-24h 8.43 +/- 1.06 ug*h/mL ",
      "(Abstract: 8.57 +/- 0.59), CL 1.18 +/- 0.16 L/kg/h, Vz 10.4 +/- 3.32 L/kg. In vitro plasma ",
      "protein binding (Table 2): 56.1%, 37.4% and 24.5% at 0.1, 1 and 10 ug/mL (mean 39.3%, ",
      "fu = 0.607). Discussion daily oral doses for bacteriostatic, bactericidal and eradication ",
      "effects (at MHB MIC 0.125 ug/mL): 6.30, 10.1 and 23.6 mg/kg BW."
    )
  )

  ini({
    # =================================================================
    # Yu 2017 Table 5 -- ex vivo inhibitory sigmoid Emax model
    # =================================================================
    # Methods ('PK/PD integration and modeling', eq. 3) writes:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # where Emax is the drug-free 24 h log10 CFU/mL change and E0 is
    # the maximal kill. Table 5 swaps those labels back and tabulates:
    #   Log E0              = 3.58 +/- 0.27  (control 24 h growth)
    #   Log E0 - Log Emax   = 8.31 +/- 0.28  (total span; plateau -4.73)
    #   AUC0-24 h/MIC EC50  = 27.5 +/- 1.86 h
    #   Slope(N)            = 3.42 +/- 0.15
    # Encoding with canonical e0 = 3.58 and imax = 8.31 in
    #   effect = e0 - imax * C^hill / (C^hill + ec50^hill)
    # is algebraically identical to eq. 3 and preserves every Table 5
    # value verbatim. e0 is a signed log10 change and stays on the
    # natural scale; imax and ec50 are strictly positive (log scale);
    # hill stays bare on its natural scale because Yu 2017 estimated
    # Slope(N) directly in WinNonlin 5.1 (not on the log scale).
    e0 <- 3.58
    label("Change in E. coli O78 count over 24 h in drug-free serum (log10 CFU/mL)") # Yu 2017 Table 5, 'Log E 0' = 3.58 +/- 0.27 CFU/mL (control 24 h change)
    limax <- log(8.31)
    label("Maximal antibacterial effect span from control growth to maximum kill (log10 CFU/mL)") # Yu 2017 Table 5, 'Log E 0 - Log E max' = 8.31 +/- 0.28 CFU/mL (implies lower plateau -4.73)
    lec50 <- log(27.5)
    label("AUC0-24h/MIC producing half the maximal antibacterial effect EC50 (h)") # Yu 2017 Table 5, 'AUC0-24 h/MIC EC50' = 27.5 +/- 1.86 h
    hill <- 3.42
    label("Hill coefficient N, steepness of the AUC0-24h/MIC effect curve (unitless)") # Yu 2017 Table 5, 'Slope(N)' = 3.42 +/- 0.15 (estimated on natural scale in WinNonlin 5.1)

    # Measured susceptibility of the challenge strain, not estimated.
    # Serum MIC (0.25 ug/mL), not MHB MIC (0.125 ug/mL), is the index
    # denominator: Table 4 PO Cmax/MIC = 2.03/0.25 = 8.12, PO AUC/MIC =
    # 8.37/0.25 = 33.48 (33.5), and Figure 4 extends to ~235 h
    # (24 * 2.22 / 0.25 = 213.1 h at the mean 0.5 h serum sample).
    mic <- fixed(0.25)
    label("Sarafloxacin MIC against E. coli O78 in duck serum (ug/mL)") # Yu 2017 Table 3, 'In serum / MIC' = 0.25 ug/mL

    # Experimental design input, not estimated. The 24 h change E is
    # independent of log10_cfu0.
    log10_cfu0 <- fixed(6)
    label("Starting bacterial density in the ex vivo incubation (log10 CFU/mL)") # Yu 2017 Methods ('Time-killing curves'): initial bacterial counts about 10^6 CFU/mL

    # No residual SD is reported for the PK/PD-integration fit.
    addSd <- fixed(0)
    label("Additive residual SD on log10 CFU/mL; not reported in Yu 2017 (log10 CFU/mL)") # Yu 2017 Table 5 reports mean +/- SD of the parameter estimates only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)

    # PK/PD index AUC0-24h/MIC (h)
    aucmic <- AUC_SARAFLOXACIN / mic

    # Yu 2017 inhibitory sigmoid Emax equation: signed 24 h change in
    # log10 CFU/mL, equal to e0 at zero exposure and approaching
    # e0 - imax (-4.73) at saturating exposure.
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
