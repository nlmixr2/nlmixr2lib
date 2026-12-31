Elazab_2021_spiramycin <- function() {
  description <- paste0(
    "Ex vivo (chicken plasma). Inhibitory sigmoid Emax PK/PD-integration model for the ",
    "anti-mycoplasmal effect of spiramycin against Mycoplasma synoviae strain MS WVU-1853 ",
    "incubated for 24 h in plasma sampled from healthy Hubbard broiler chickens after a single ",
    "17 mg/kg oral dose. Elazab 2021 Eq 2: E = E0 - Emax * C^gamma / (C^gamma + EC50^gamma), ",
    "where E is the signed change in log10 CFU/mL over the 24 h incubation (negative = ",
    "reduction) and C is the PK/PD index AUC24h/MIC (h). Parameters from Elazab 2021 Table 2: ",
    "E0 = 0.32 log10 CFU/mL, Emax = 10.13 log10 CFU/mL, EC50 = 1241.46 h. Table 2 prints no ",
    "row for the Hill coefficient gamma; the value 0.638 was digitised by the maintainers from ",
    "the fitted curve of Elazab 2021 Figure 4 and agrees with the gamma implied by each of the ",
    "three Table 2 target indices for E = -2, -3 and -4 (185, 405 and 780 h). The index is ",
    "formed in model() as AUC_SPIRAMYCIN / mic with the strain MIC of 0.0625 ug/mL; in the ex ",
    "vivo design each plasma sample holds one fixed concentration C for 24 h, so ",
    "AUC_SPIRAMYCIN = 24 * C. The output Cc is the predicted 24 h change E itself. No PK ",
    "model: the plasma concentrations were analysed only non-compartmentally (WinNonlin, ",
    "Table 1), so exposure enters as a covariate. Neither between-animal variability nor a ",
    "residual error was reported, so there are no etas and addSd is fixed at 0."
  )
  reference <- paste(
    "Elazab ST, Elshater NS, Hashem YH, Al-Atfeehy NM, Lee E-B, Park S-C, Hsu WH.",
    "Pharmacokinetic/Pharmacodynamic Modeling of Spiramycin against Mycoplasma synoviae",
    "in Chickens. Pathogens. 2021;10(10):1238. doi:10.3390/pathogens10101238.",
    "PMID: 34684187. PMCID: PMC8538818.",
    sep = " "
  )
  vignette <- "Elazab_2021_spiramycin"

  units <- list(
    time = "h",
    dosing = "h*ug/mL (spiramycin plasma AUC over a 24 h window, supplied as a covariate)",
    concentration = "log10 CFU/mL (observation; the change in the M. synoviae count over the 24 h incubation)"
  )

  depends <- c("AUC_SPIRAMYCIN")

  covariateData <- list(
    AUC_SPIRAMYCIN = list(
      description = "Spiramycin plasma area under the concentration-time curve over a 24 h exposure window (AUC24h); in the ex vivo design this is the static sample concentration times 24 h",
      units = "h*ug/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste0(
        "Elazab 2021 Section 4.10: 'The AUC24h values were determined by multiplying the plasma ",
        "spiramycin concentration at each time point of collection after oral administration by ",
        "the incubation period (24 h)'. The ex vivo plasma concentrations (Section 2.3) were 0 ",
        "to 4.78 ug/mL, i.e. AUC24h 0 to 114.72 h*ug/mL and AUC24h/MIC 0 to 1835.52 h, which ",
        "matches the Figure 4 axis. Set to 0 for drug-free control plasma so the sigmoid term ",
        "vanishes and the prediction equals e0."
      ),
      source_name = "AUC24h (numerator of the PK/PD index AUC24h/MIC, Elazab 2021 Section 4.10 and Table 2)"
    )
  )

  population <- list(
    species = "ex vivo (plasma from healthy broiler chickens) challenged with Mycoplasma synoviae",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "about 4 weeks old",
    weight_range = "1-1.5 kg",
    sex_female_pct = 50,
    disease_state = "Healthy plasma donors; M. synoviae strain MS WVU-1853 (spiramycin MIC 0.0625 ug/mL) added to the plasma ex vivo",
    dose_range = "Single oral (crop gavage) spiramycin dose of 17 mg/kg in the plasma donors",
    regions = "Egypt (Mansoura University)",
    organism = "Mycoplasma synoviae reference strain MS WVU-1853; spiramycin MIC 0.0625 ug/mL in mycoplasma medium",
    notes = paste0(
      "Hubbard broiler chickens of both sexes. The oral PK group (n = 6; 3 female, 3 male) ",
      "supplied plasma at 0, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 15, 24 and 36 h after the dose ",
      "(mean spiramycin 0 to 4.78 ug/mL). Each plasma sample was inoculated with M. synoviae ",
      "(about 10^7 CFU/mL) and incubated 24 h; the model is fitted to the 14 mean 24 h changes ",
      "(Figure 4). Plasma protein binding 34.6%. The study also includes IV/oral plasma PK in 12 ",
      "chickens (non-compartmental, Table 1) and a tissue residue study in 42 chickens (Table 3), ",
      "neither of which yields a structural model. Table 2 targets: AUC24h/MIC = 10 h ",
      "(bacteriostatic, E = 0), 185 h (E = -2), 405 h (E = -3) and 780 h (elimination, E = -4)."
    )
  )

  ini({
    # Elazab 2021 Eq 2: E = E0 - Emax * C^gamma / (C^gamma + EC50^gamma).
    # E0 is the 24 h change in the drug-free control (signed, natural
    # scale); Emax is the positive amplitude, so E falls from +0.32 towards
    # 0.32 - 10.13 = -9.81 (the Table 2 'Emax-E0' row, 9.81 in magnitude).
    e0 <- 0.32
    label("Change in M. synoviae count over 24 h in drug-free plasma E0 (log10 CFU/mL)") # Elazab 2021 Table 2, E0 = 0.32 +/- 0.06
    limax <- log(10.13)
    label("Log maximal reduction in M. synoviae count over 24 h Emax (log10 CFU/mL)") # Elazab 2021 Table 2, Emax = 10.13 +/- 0.97
    lec50 <- log(1241.46)
    label("Log AUC24h/MIC producing half the maximal effect EC50 (h)") # Elazab 2021 Table 2, EC50 = 1241.46 +/- 355.73 h
    # Not printed in Table 2. Digitised by the maintainers from the fitted
    # 'Predicted' curve of Elazab 2021 Figure 4 with E0, Emax and EC50 held at
    # the Table 2 values (gamma = 0.638); inverting the Table 2 targets gives
    # 0.638 (E = -2 at 185 h), 0.641 (E = -3 at 405 h) and 0.638 (E = -4 at
    # 780 h).
    lhill <- log(0.638)
    label("Log Hill coefficient gamma of the AUC24h/MIC effect curve (unitless)") # Digitised by the maintainers from Elazab 2021 Figure 4; not in Table 2

    # Measured property of the challenge strain, not an estimate.
    mic <- fixed(0.0625)
    label("Spiramycin MIC against M. synoviae MS WVU-1853 (ug/mL)") # Elazab 2021 Section 2.3, MIC = 0.0625 ug/mL

    # Elazab 2021 reports R^2 = 0.9628 for the AUC24h/MIC fit and no residual SD.
    addSd <- fixed(0)
    label("Additive residual SD on the 24 h change; not reported in Elazab 2021 (log10 CFU/mL)") # Elazab 2021 Discussion reports R2 = 0.9628 only
  })

  model({
    imax <- exp(limax)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # PK/PD index AUC24h/MIC (h)
    aucmic <- AUC_SPIRAMYCIN / mic

    # Signed 24 h change in log10 CFU/mL (negative = reduction)
    Cc <- e0 - imax * aucmic^hill / (aucmic^hill + ec50^hill)
    Cc ~ add(addSd)
  })
}
