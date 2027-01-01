Huang_2022_acetylkitasamycin_piglet <- function() {
  description <- paste(
    "Preclinical (piglet, weaned binary hybrid castrated). Two-compartment PK",
    "model with first-order intragastric absorption for total acetylkitasamycin",
    "in pulmonary epithelial lining fluid (PELF), coupled to an ex vivo",
    "inhibitory sigmoid Emax PK/PD-integration model against Streptococcus suis",
    "serotype 2 strain HB1607 (Huang 2022). Six healthy piglets (20 +/- 2 kg)",
    "received a single intragastric dose of 50 mg/kg acetylkitasamycin; PELF",
    "samples were collected by bronchoalveolar lavage over 0-96 h and corrected",
    "for dilution by the plasma-to-BALF urea ratio. Total PELF concentrations",
    "were fitted in WinNonlin 5.2 to a two-compartment first-order absorption",
    "model (Table 5, 'Total' column: alpha = 0.27 1/h, beta = 0.016 1/h,",
    "T1/2,01 = 2.54 h, T1/2,10 = 7.25 h, CL/F = 202.49 mL/h/kg), from which the",
    "canonical clearance/volume parameters (ka, CL/F, Vc/F, Q/F, Vp/F) are",
    "uniquely determined algebraically. Volumes and clearances are apparent",
    "(per kg body weight) because oral bioavailability F was not estimated.",
    "The 0-24 h PELF AUC accumulator (auc_elf_0_24) divided by the HB1607 MIC",
    "(1 ug/mL in both MHB and PELF) drives the inhibitory sigmoid Emax model",
    "E = E0 - PDmax * (AUC24h/MIC)^N / ((AUC24h/MIC)^N + EC50^N) (Table 6:",
    "E0 = 3.28, PDmax = 7.58 log10 CFU/mL, EC50 = 67.18 h, N = 1.77), returning",
    "the 24 h signed change in bacterial load (dlog10cfu, negative = kill),",
    "meant to be read at t = 24 h. Protein binding in PELF was treated as",
    "negligible (fu = 1). Individual component columns of Table 5 (A6A7, A5',",
    "A4A5, A1A3, A13 in PELF; A5' and A4A5 in plasma) are documented in the",
    "vignette rather than packaged separately because the bulk mixture's",
    "component mass fractions were not reported and only total PELF enters the",
    "PK/PD integration. Neither between-animal variance components nor a",
    "residual error SD were reported, so no eta parameters are present and",
    "propSd is held at 0 for deterministic typical-value simulation."
  )
  reference <- paste(
    "Huang A, Mao F, Huang L, Xie S, Pan Y, Qu W, Cheng G, Liu Z, Yuan Z,",
    "Peng D, Hao H. PK-PD Modeling and Optimal Dosing Regimen of",
    "Acetylkitasamycin against Streptococcus suis in Piglets.",
    "Antibiotics (Basel). 2022;11(2):283.",
    "doi:10.3390/antibiotics11020283. PMID: 35203885. PMCID: PMC8868236.",
    "PK structure and parameters: Section 2.4.2, Section 3.2, Table 5 ('Total'",
    "PELF column), and Figure 4. Ex vivo inhibitory sigmoid Emax model:",
    "Section 2.5, Section 3.3, and Table 6. MIC: Section 3.1.2. Dosage",
    "calculation: Section 2.6 and Section 3.4.",
    sep = " "
  )
  vignette <- "Huang_2022_acetylkitasamycin_piglet"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL (Cc); log10 CFU/mL (dlog10cfu)"
  )

  paper_specific_compartments <- c("auc_elf_0_24")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "acetylkitasamycin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "acetylkitasamycin",
      units = "mg/kg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "acetylkitasamycin",
      units = "mg/kg",
      specimen = "epithelial lining fluid",
      verified = TRUE
    ),
    auc_elf_0_24 = list(
      analyte = "acetylkitasamycin",
      units = "h*ug/mL",
      specimen = "epithelial lining fluid",
      verified = TRUE
    )
  )

  population <- list(
    species = "pig (weaned binary hybrid castrated healthy piglets)",
    n_subjects = 6L,
    n_studies = 1L,
    weight_range = "20 +/- 2 kg (mean +/- SD)",
    sex_female_pct = 0,
    organism = paste(
      "Streptococcus suis serotype 2 strain HB1607 (selected from 110 Chinese",
      "field isolates, 55 susceptible with MIC <= 16 ug/mL, MIC50 1.21 ug/mL,",
      "MIC90 6.94 ug/mL); HB1607 acetylkitasamycin MIC 1 ug/mL in both MHB and",
      "PELF, MBC 2 ug/mL in MHB and 4 ug/mL in PELF, MPC 5 ug/mL in MHB"
    ),
    disease_state = "Healthy piglets (in vivo PK and ex vivo PELF time-kill against S. suis HB1607)",
    dose_range = "Single intragastric dose of 50 mg/kg b.w. acetylkitasamycin (fasted 12 h)",
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste(
      "Six weaned binary hybrid castrated piglets (20 +/- 2 kg) fasted 12 h",
      "before a single 50 mg/kg intragastric dose of acetylkitasamycin (five",
      "main components: A6A7, A5', A4A5, A1A3, A13; purity >= 90%). Blood",
      "sampled at 0.5-96 h and bronchoalveolar lavage (50 mL saline into right",
      "middle lung lobe under atropine 0.05 mg/kg IM + propofol 9-15 mg/kg IV",
      "anesthesia) at 0, 0.5, 1, 2, 4, 6, 8, 10, 12, 24, 36, 48, 72 and 96 h;",
      "PELF concentration derived by the urea dilution method. Total PELF",
      "concentrations were fitted to a two-compartment first-order absorption",
      "model in WinNonlin 5.2 (Table 5: Cmax 9.84 +/- 0.39 ug/mL, Tmax 4.27",
      "+/- 0.19 h, AUC 248.58 +/- 21.17 h*ug/mL, CL/F 202.49 +/- 15.69",
      "mL/h/kg). Ex vivo time-kill curves in PELF samples (starting inoculum",
      "10^6 CFU/mL) were fitted to an inhibitory sigmoid Emax model (Table 6)",
      "yielding AUC24h/MIC targets of 57.65 h (E = 0, bacteriostasis), 163.56 h",
      "(E = -3, bactericidal) and 407.12 h (E = -4, eradication), corresponding",
      "to calculated doses of 11.67, 33.12 and 82.44 mg/kg and a recommended",
      "regimen of 33.12 mg/kg every 12 h for 3 days."
    )
  )

  ini({
    # =====================================================================
    # Two-compartment oral PK parameters in PELF (Huang 2022 Table 5,
    # 'Acetylkitasamycin (PELF) -> Total' column, n = 6, mean +/- SD)
    # =====================================================================
    # WinNonlin 5.2 reports macro-constants and half-lives:
    #   alpha   = 0.27  +/- 0.03  1/h
    #   beta    = 0.016 +/- 0.03  1/h
    #   T1/2,01 = 2.54  +/- 0.09  h   -> ka  = ln(2) / 2.54 = 0.272893 1/h
    #   T1/2,10 = 7.25  +/- 0.78  h   -> k10 = ln(2) / 7.25 = 0.095606 1/h
    #   CL/F    = 202.49 +/- 15.69 mL/h/kg = 0.20249 L/h/kg
    # From the two-compartment macro-to-micro identities:
    #   k21  = alpha * beta / k10          = 0.045185 1/h
    #   k12  = alpha + beta - k10 - k21    = 0.145208 1/h
    #   Vc/F = (CL/F) / k10                = 2.11795  L/kg
    #   Q/F  = k12 * (Vc/F)                = 0.30754  L/h/kg
    #   Vp/F = (Q/F) / k21                 = 6.80630  L/kg
    lka <- log(log(2) / 2.54)
    label("Apparent first-order absorption rate constant into PELF, ka = ln(2)/T1/2,01 (1/h)") # Huang 2022 Table 5, PELF Total, T1/2,01 = 2.54 +/- 0.09 h
    lcl <- log(202.49 / 1000)
    label("Apparent clearance from PELF, CL/F (L/h/kg)") # Huang 2022 Table 5, PELF Total, CL/F = 202.49 +/- 15.69 mL/h/kg (= 0.20249 L/h/kg)
    lvc <- log(2.11795)
    label("Apparent central volume of distribution in PELF, Vc/F = (CL/F)/k10 (L/kg)") # Derived from Huang 2022 Table 5, PELF Total: CL/F = 0.20249 L/h/kg and T1/2,10 = 7.25 +/- 0.78 h (k10 = ln(2)/7.25 = 0.095606 1/h)
    lq <- log(0.30754)
    label("Apparent inter-compartmental clearance, Q/F = k12 * Vc/F (L/h/kg)") # Derived from Huang 2022 Table 5, PELF Total: alpha = 0.27 1/h, beta = 0.016 1/h, T1/2,10 = 7.25 h (k12 = 0.145208 1/h)
    lvp <- log(6.80630)
    label("Apparent peripheral volume of distribution, Vp/F = (Q/F)/k21 (L/kg)") # Derived from Huang 2022 Table 5, PELF Total: alpha = 0.27 1/h, beta = 0.016 1/h, T1/2,10 = 7.25 h (k21 = 0.045185 1/h)

    # =====================================================================
    # Minimum inhibitory concentration (measured experimental input)
    # =====================================================================
    mic <- fixed(1)
    label("Acetylkitasamycin MIC against Streptococcus suis HB1607 in PELF and MHB (ug/mL)") # Huang 2022 Section 3.1.2: MICs of acetylkitasamycin in MHB and PELF against S. suis HB1607 were 1 ug/mL

    # =====================================================================
    # Ex vivo inhibitory sigmoid Emax PD parameters in PELF
    # (Huang 2022 Section 2.5 and Table 6, 'Calculated PD Target' column)
    # =====================================================================
    # Printed equation (Section 2.5):
    #   E = E0 - PDmax * C^N / (C^N + EC50^N),  where C = AUC24h/MIC (h).
    # E0 is signed (positive = 24 h drug-free growth) and stays on the natural
    # scale; PDmax maps to canonical imax (log-transformed); EC50 is
    # log-transformed; Hill coefficient N was estimated on the natural scale in
    # WinNonlin (reported as 1.77 +/- 0.34) and is carried as bare hill.
    e0 <- 3.28
    label("Change in S. suis count over 24 h at zero exposure, E0 (log10 CFU/mL)") # Huang 2022 Table 6, E0 = 3.28
    limax <- log(7.58)
    label("Maximum antibacterial reduction over 24 h, PDmax (log10 CFU/mL)") # Huang 2022 Table 6, PDmax = 7.58
    lec50 <- log(67.18)
    label("PELF AUC24h/MIC producing 50% of maximum effect, EC50 (h)") # Huang 2022 Table 6, EC50 = 67.18 +/- 8.32
    hill <- 1.77
    label("Hill sigmoidicity coefficient of the AUC24h/MIC effect curve, N (unitless)") # Huang 2022 Table 6, N = 1.77 +/- 0.34 (estimated on natural scale in WinNonlin)

    # =====================================================================
    # Residual error (not reported in Huang 2022)
    # =====================================================================
    propSd <- fixed(0)
    label("Proportional residual SD on PELF concentration; not reported in Huang 2022 (fraction)") # Huang 2022 Table 5 reports WinNonlin means +/- SD across n = 6 piglets, no residual error model
  })

  model({
    # 1. PK structural parameters (typical values; no IIV reported)
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)

    # 2. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 3. PD structural parameters
    imax <- exp(limax)
    ec50 <- exp(lec50)

    # 4. ODE system (mg/kg in compartments; Cc in (mg/kg)/(L/kg) = mg/L = ug/mL)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total acetylkitasamycin concentration in PELF (ug/mL = mg/L)
    Cc <- central / vc

    # 5. 0-24 h PELF AUC accumulator (h*ug/mL); constant after 24 h
    d/dt(auc_elf_0_24) <- Cc * (t < 24)

    # Guard against tiny negative numerical undershoot before non-integer Hill power
    auc_mic <- max(auc_elf_0_24, 0) / mic

    # 6. Ex vivo inhibitory sigmoid Emax equation (Huang 2022 Section 2.5, Table 6):
    #    signed 24 h change in S. suis HB1607 load in PELF (log10 CFU/mL;
    #    positive = net growth, negative = net kill), meant to be read at t = 24 h.
    dlog10cfu <- e0 - imax * auc_mic^hill / (auc_mic^hill + ec50^hill)

    # 7. Observation and error model
    Cc ~ prop(propSd)
  })
}
