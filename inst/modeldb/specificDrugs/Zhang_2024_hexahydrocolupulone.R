Zhang_2024_hexahydrocolupulone <- function() {
  description <- paste0(
    "Preclinical (broiler chicken, ex vivo ileal content; Clostridium perfringens). ",
    "Inhibitory sigmoid Imax PK/PD-index model for the antibacterial effect of ",
    "hexahydrocolupulone (a hydrogenated hop beta-acid derivative) against ",
    "Clostridium perfringens (pooled across ATCC 13124, GDZ21C61W, and GDZ21C222W) ",
    "in filtered ileal content of Sanhuang broiler chickens after oral administration. ",
    "The model predicts Cc, the SIGNED 24 h change in bacterial count in log10 CFU/mL ",
    "(positive = net growth, negative = net kill), as a function of the PK/PD index ",
    "X = AUC0-24h/MIC (h), supplied via the covariate AUCMIC_HEXAHYDROCOLUPULONE: ",
    "Cc = e0 - imax * ce^hill / (ic50^hill + ce^hill). ",
    "Three parameters come directly from Zhang 2024 Table 4: e0 = 2.10 log10 CFU/mL ",
    "(24 h growth in drug-free ileal content), imax = 6.97 log10 CFU/mL (maximum ",
    "inhibition span, yielding a saturating asymptote e0 - imax = -4.87 log10 CFU/mL), ",
    "and ic50 = 43.54 h (R^2 > 0.98). Section 2.7 prints the equation without a Hill ",
    "exponent (hyperbolic Imax, N = 1) and Table 4 omits N, but the literal N = 1 curve ",
    "misses Table 4's three published PK/PD targets (36.79, 52.67, and 62.71 h for ",
    "bacteriostatic E = 0, bactericidal E = -3, and bacterial elimination E = -4) by ",
    "-49%, +125%, and +387% (giving 18.77, 118.75, and 305.28 h) and contradicts the ",
    "steep transition plotted in Figure 6. Independent inversion of Table 4's three ",
    "targets gives N = 4.993, 5.270, and 5.338, and nonlinear least squares yields ",
    "hill = 5.2176 (encoded as lhill = fixed(log(5.2176))), which reproduces all three ",
    "targets within 0.9% (37.06, 52.77, and 63.24 h) and matches Figure 6. ",
    "There is NO PK component: Zhang 2024 analysed ileal-content concentrations after ",
    "single oral doses of 10, 20, and 40 mg/kg non-compartmentally in Phoenix WinNonlin ",
    "8.4 (Table 3) and published no structural PK model. Exposure is carried as the ",
    "already-formed ratio AUCMIC_HEXAHYDROCOLUPULONE because Figure 6 pools three strains, ",
    "two of which have no reported MIC, and ATCC 13124's ileal-content MIC is reported ",
    "conflictingly (16 mg/L in Table 1 / Results 3.1 vs 32 mg/L in Discussion). ",
    "Neither between-strain variability nor residual SD was reported, so no eta ",
    "parameters are present and addSd is FIXED at 0; the model is intended for ",
    "deterministic typical-value simulation."
  )
  reference <- paste(
    "Zhang W, Lu Y, Ma M, Yang J, Huang H, Peng X, Zeng Z, Zeng D. (2024).",
    "Ex vivo pharmacokinetic/pharmacodynamic of hexahydrocolupulone against",
    "Clostridium perfringens in broiler chickens.",
    "Frontiers in Veterinary Science 11:1362292.",
    "doi:10.3389/fvets.2024.1362292. PMCID: PMC11097972.",
    "Model equation: Section 2.7 (p. 3). Parameter estimates and PK/PD targets:",
    "Table 4 (p. 5). Fitted curve: Figure 6 (p. 6). Non-compartmental ileal PK:",
    "Table 3 (p. 4).",
    sep = " "
  )
  vignette <- "Zhang_2024_hexahydrocolupulone"

  units <- list(
    time = "h",
    dosing = "h (hexahydrocolupulone AUC0-24h/MIC index in ileal content, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation: signed 24 h change in bacterial count)"
  )

  depends <- c("AUCMIC_HEXAHYDROCOLUPULONE")

  covariateData <- list(
    AUCMIC_HEXAHYDROCOLUPULONE = list(
      description = "Hexahydrocolupulone PK/PD index in broiler chicken ileal content: area under the concentration-time curve over 0-24 h divided by the ileal-content MIC of the test Clostridium perfringens isolate (AUC0-24h/MIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Carried as an already-formed ratio rather than as an absolute AUC divided by a fixed ",
        "model `mic` parameter because Zhang 2024 Figure 6 pools ex vivo ileal-content time-kill ",
        "data across three C. perfringens strains (ATCC 13124, GDZ21C61W, and GDZ21C222W): the ",
        "individual ileal-content MICs of GDZ21C61W and GDZ21C222W are never reported, and the ",
        "ileal-content MIC of ATCC 13124 is internally contradictory (16 mg/L in Table 1 and ",
        "Results 3.1 vs 32 mg/L in Discussion). Across 26 C. perfringens isolates, the mean +/- SD ",
        "MIC was 4.75 +/- 2.63 mg/L in MH broth and 26.46 +/- 16.27 mg/L in ileal content ",
        "(ileal content/MH ratio 5.57, p < 0.01; Table 2). Set to 0 for drug-free control ",
        "samples so the inhibitory sigmoid term vanishes and the predicted 24 h change reduces ",
        "to e0."
      ),
      source_name = "AUC0-24h/MIC / X (Zhang 2024 Section 2.7, Table 4, and Figure 6)"
    )
  )

  population <- list(
    species = "broiler chicken (Sanhuang, two-week-old; ex vivo ileal content against Clostridium perfringens)",
    n_subjects = 144L,
    n_studies = 1L,
    age_range = "two-week-old after 7-day acclimation",
    weight_range = "50 +/- 5 g (mean +/- SD)",
    organism = "Clostridium perfringens: 26 isolates for susceptibility testing (standard strain ATCC 13124 plus 25 broiler-chicken isolates from Guangdong Province, 2021-2023; MH broth MIC 2-16 mg/L, mean 4.75 +/- 2.63 mg/L; ileal-content MIC 8-64 mg/L, mean 26.46 +/- 16.27 mg/L, ileal/MH ratio 5.57; Table 2). Three strains (ATCC 13124, GDZ21C61W, and GDZ21C222W) were pooled in the ex vivo time-kill PK/PD integration (Figures 4 and 6)",
    system = "Ex vivo time-kill assay in filtered, high-speed-centrifuged ileal content collected at 0.083-12 h after a single 20 mg/kg oral gavage of hexahydrocolupulone (98.6%), incubated anaerobically at 37 C for 24 h (counts at 0, 1, 2, 4, 8, 12, and 24 h; LOD 50 CFU/mL; Section 2.5)",
    disease_state = "healthy broiler chickens (ex vivo model of C. perfringens necrotic enteritis)",
    dose_range = "10, 20, and 40 mg/kg single oral gavage (n = 48 chickens per dose group; 4 euthanised per time point at 12 sampling times from 0.083 to 24 h; Section 2.6). Ex vivo time-kill samples came from the 20 mg/kg group (Section 2.5)",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Ileal-content PK was analysed non-compartmentally in Phoenix WinNonlin 8.4 (Table 3: AUClast 478.99, 779.48, and 3121.41 ug*h/g; Cmax 291.42, 440.88, and 3519.50 ug/g; Tmax 1.38, 1.50, and 1 h; T1/2 0.97, 1.57, and 3.45 h at 10, 20, and 40 mg/kg; Discussion quotes Cl/F = 28.01 +/- 9.06 mL/kg/h). The pooled ex vivo PK/PD relationship was fitted in Phoenix WinNonlin 8.4 (Section 2.7, Table 4, Figure 6, R^2 > 0.98)."
  )

  ini({
    # =================================================================
    # Zhang 2024 Table 4 -- inhibitory sigmoid Imax PK/PD-index model
    # =================================================================
    # Section 2.7 prints the hyperbolic equation E = E0 - Imax * X / (IC50 + X)
    # without a Hill exponent, and Table 4 prints only E0, Imax, and IC50.
    # However, both Table 4's three published PK/PD targets (36.79, 52.67,
    # and 62.71 h for E = 0, -3, and -4) and the steep transition plotted
    # in Figure 6 require an unprinted Hill exponent N ~= 5.22.
    #
    # e0 is a signed log10 CFU/mL change and stays on the natural scale;
    # imax (positive inhibition span), ic50, and hill are strictly positive
    # and are carried on the log scale.
    e0 <- 2.10
    label("Change in log10 CFU/mL over 24 h in drug-free ileal-content control E0 (log10 CFU/mL)") # Zhang 2024 Table 4, row 'E0' = 2.10 log10 CFU/mL
    limax <- log(6.97)
    label("Log maximum inhibition of bacterial growth over 24 h Imax (log10 CFU/mL)") # Zhang 2024 Table 4, row 'Imax' = 6.97 log10 CFU/mL
    lic50 <- log(43.54)
    label("Log AUC0-24h/MIC producing 50% of maximal antibacterial inhibition IC50 (h)") # Zhang 2024 Table 4, row 'IC50' = 43.54 h

    # Non-paper-derived parameter: Hill exponent N was omitted from both
    # Section 2.7's printed equation and Table 4. Back-solving N from Table 4's
    # three targets independently yields 4.993 (E = 0, X = 36.79 h),
    # 5.270 (E = -3, X = 52.67 h), and 5.338 (E = -4, X = 62.71 h);
    # nonlinear least squares on E(X) yields N = 5.2176 (SSE = 0.0044,
    # reproducing all three targets within 0.9% and matching Figure 6).
    lhill <- fixed(log(5.2176))
    label("Log Hill coefficient N; not published, back-solved from Table 4 targets (unitless)") # Maintainer back-solve from Zhang 2024 Table 4 targets (36.79, 52.67, 62.71 h); absent from text, Table 4, Figure 6, and supplement

    # =================================================================
    # Residual error
    # =================================================================
    # Zhang 2024 reports R^2 > 0.98 only (Figure 6 and Discussion), with no
    # residual SD and no parameter standard errors, so addSd is held at 0
    # for deterministic typical-value simulation.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; not published in Zhang 2024 (log10 CFU/mL)") # Zhang 2024 Table 4 and Figure 6 report R^2 > 0.98 only
  })

  model({
    imax <- exp(limax)
    ic50 <- exp(lic50)
    hill <- exp(lhill)

    # PK/PD index driving the inhibitory sigmoid, supplied as an already-formed
    # AUC0-24h/MIC ratio (see covariateData notes).
    ce <- AUCMIC_HEXAHYDROCOLUPULONE

    # Inhibitory sigmoid Imax equation (Zhang 2024 Section 2.7 with back-solved
    # Hill exponent matching Table 4 targets and Figure 6). Cc is the SIGNED
    # 24 h change in log10 CFU/mL (positive = net growth, negative = net kill):
    # it equals e0 (2.10) at zero exposure and approaches e0 - imax (-4.87) at
    # saturating exposure.
    Cc <- e0 - imax * ce^hill / (ic50^hill + ce^hill)
    Cc ~ add(addSd)
  })
}
