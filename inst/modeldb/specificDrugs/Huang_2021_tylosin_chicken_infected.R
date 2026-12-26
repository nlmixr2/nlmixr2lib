Huang_2021_tylosin_chicken_infected <- function() {
  description <- paste0(
    "Preclinical (chicken, white-feather broiler, Mycoplasma gallisepticum-",
    "infected). Two-compartment oral pharmacokinetic model for tylosin in ",
    "lung tissue of M. gallisepticum-infected broiler chickens given a ",
    "single 25 mg/kg intragastric dose (Huang 2021 Table 2, 'Infected group' ",
    "column), coupled with the ex vivo inhibitory sigmoid Emax ",
    "pharmacodynamic model against M. gallisepticum strain M17 (MIC = 2 ",
    "ug/mL) in infected chicken lung tissue (Table 4, 'Infected group' ",
    "column). This is the primary cohort used by Huang 2021 to derive the ",
    "PK-PD cutoff (COPD = 1 ug/mL) and therapeutic dosing regimen (45.88 ",
    "mg/kg q24h for 3 days; Table 5). Both components were fitted by ",
    "least-squares regression in WinNonlin 5.2.1. The PK model is ",
    "parameterised in micro-constants (K01 = 0.51, K10 = 0.26, K12 = 0.21, ",
    "K21 = 0.06 1/h) and apparent central lung volume V1/F = 1.58 L/kg ",
    "(printed as Vd/F in Table 2; K10 * V1/F = 0.411 L/h/kg against printed ",
    "CL/F = 0.41 L/h/kg), reproducing the published Tmax (2.10 vs 2.11 h), ",
    "Cmax (6.13 vs 6.17 ug/g), AUC0-inf (60.86 vs 60.95 h*ug/g; printed ",
    "under the label AUC24h) and terminal half-life (22.16 vs 21.74 h). ",
    "The ex vivo observation `effect` is the signed 24 h change in log10 CCU ",
    "of M. gallisepticum incubated in a lung-tissue sample drawn at the ",
    "current time, driven by (AUC24h/MIC)ex = 24 * Cc / MIC via ",
    "E = e0 - (e0 - emax) * idx^N / (idx^N + EC50^N), where Huang 2021 swaps ",
    "the plateau names ('Emax' = 2.20 for drug-free control growth, 'E0' = ",
    "-4.53 for maximal kill); canonical roles are used here (e0 = 2.20, ",
    "emax = -4.53, EC50 = 27.68 h, N = 1.99), reproducing all three Table 4 ",
    "targets (19.25, 51.19 and 95.26 h for E = 0, -3 and -4) and all three ",
    "Table 5 doses (17.25, 45.88 and 85.37 mg/kg) exactly. No between-animal ",
    "variability or residual error magnitude was reported (destructive ",
    "sampling, n = 4 birds per time point), so no etas are present and ",
    "addSd / addSd_effect are held at 0 for typical-value simulation. The ",
    "sibling healthy-chicken model is packaged as ",
    "Huang_2021_tylosin_chicken_healthy."
  )
  reference <- paste(
    "Huang A, Wang S, Guo J, Gu Y, Li J, Huang L, Wang X, Tao Y, Liu Z,",
    "Yuan Z, Hao H. (2021). Prudent Use of Tylosin for Treatment of",
    "Mycoplasma gallisepticum Based on Its Clinical Breakpoint and Lung",
    "Microbiota Shift. Frontiers in Microbiology 12:712473.",
    "doi:10.3389/fmicb.2021.712473. PMID: 34566919. PMCID: PMC8458857.",
    "PK parameters: Table 2 ('Infected group'). Observed lung tissue",
    "concentrations: Table 1 and Figure 5. Ex vivo PK-PD equation:",
    "Materials and Methods ('PK-PD Integration Analysis'). Ex vivo PD",
    "parameters and targets: Table 4 ('Infected group'); ex vivo time-kill",
    "curves: Figure 4; dose calculation: Table 5.",
    sep = " "
  )
  vignette <- "Huang_2021_tylosin_chicken"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/g"
  )

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "tylosin",
      units = "mg/kg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "tylosin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "tylosin",
      units = "mg/kg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "chicken (white-feather broiler)",
    n_subjects = 56L,
    n_studies = 1L,
    age_range = "3 weeks at acquisition, adapted 1 week before PK dosing (4 weeks at dosing)",
    disease_state = "Experimental Mycoplasma gallisepticum strain M17 respiratory infection (1 mL intratracheal inoculation of 1 x 10^9 CCU for 7 days; confirmed by clinical respiratory signs and positive PCR)",
    dose_range = "25 mg/kg body weight tylosin tartrate (raw powder >= 98%) as a single intragastric gavage dose",
    organism = "Mycoplasma gallisepticum clinical isolate M17 (selected from 111 Chinese field isolates as the most virulent MIC90 strain; tylosin MIC = 2 ug/mL, MBC = 4 ug/mL in FM-4 broth, MPC = 5.12 ug/mL)",
    design = "Destructive sampling: 4 infected chickens sacrificed at each of 14 nominal time points (0, 0.33, 0.67, 1, 1.5, 2, 3, 4, 6, 8, 12, 24, 36 and 48 h post-dose; 56 infected birds total)",
    bioanalysis = "HPLC-UV at 282 nm (Agilent SB-Aq C18, 250 x 4.6 mm, 5 um); lung tissue LOD 0.018 ug/g, LOQ 0.061 ug/g, linear 0.1-10 ug/g (R^2 = 0.9998), recovery 85.37-92.43%, inter-day RSD 1.85-2.98%",
    regions = "China (Huazhong Agricultural University, Wuhan, Hubei)",
    notes = paste0(
      "IACUC approval HZAUSW-2018-052 (Huazhong Agricultural University). ",
      "This is the primary cohort selected by Huang 2021 for PK-PD ",
      "integration, COPD Monte Carlo simulation (Crystal Ball, 10,000 trials; ",
      "COPD = 1 ug/mL) and regimen calculation (Table 5: preventive 17.25, ",
      "therapeutic 45.88, eradication 85.37 mg/kg using CL/F = 0.41 L/h/kg, ",
      "MIC = 2 ug/mL and reported fu = 0.915). Lung protein binding by ",
      "equilibrium dialysis was 9.47% (free fraction reported as 91.5%). ",
      "Table 2 Infected group summary (mean +/- SD): T1/2K01 1.36 +/- 0.63 h, ",
      "T1/2alpha 1.40 +/- 0.66 h, T1/2beta 21.74 +/- 0.47 h, Tmax 2.11 +/- ",
      "0.27 h, Cmax 6.17 +/- 0.31 ug/g, AUC (printed as AUC24h) 60.95 +/- ",
      "0.97 h*ug/g, CL/F 0.41 +/- 0.25 L/h/kg, Vd/F 1.58 +/- 0.36 L/kg. The ",
      "healthy-chicken model is packaged separately as ",
      "Huang_2021_tylosin_chicken_healthy."
    )
  )

  ini({
    # =================================================================
    # Two-compartment oral lung-tissue PK -- Huang 2021 Table 2,
    # 'Infected group' column (WinNonlin 5.2.1 Model 11 micro-constants)
    # =================================================================
    # Note on Vd/F: Table 2's row 'Vd/F' is the central apparent volume
    # V1/F of WinNonlin's two-compartment oral model (not Vz/F), confirmed
    # across all columns by CL/F = K10 * V1/F (0.26 * 1.58 = 0.411 vs
    # printed 0.41 L/h/kg) and exact reproduction of Cmax (6.13 vs 6.17
    # ug/g), Tmax (2.10 vs 2.11 h) and AUC0-inf (60.86 vs 60.95 h*ug/g).
    lka <- log(0.51)
    label("Oral absorption rate constant K01 (1/h)") # Huang 2021 Table 2, Infected group, K01 = 0.51 +/- 0.33 1/h
    lkel <- log(0.26)
    label("Central elimination rate constant K10 (1/h)") # Huang 2021 Table 2, Infected group, K10 = 0.26 +/- 0.12 1/h
    lk12 <- log(0.21)
    label("Central-to-peripheral distribution rate constant K12 (1/h)") # Huang 2021 Table 2, Infected group, K12 = 0.21 +/- 0.11 1/h
    lk21 <- log(0.06)
    label("Peripheral-to-central distribution rate constant K21 (1/h)") # Huang 2021 Table 2, Infected group, K21 = 0.06 +/- 0.05 1/h
    lvc <- log(1.58)
    label("Apparent central lung-tissue volume of distribution V1/F (L/kg)") # Huang 2021 Table 2, Infected group, Vd/F = 1.58 +/- 0.36 L/kg

    # =================================================================
    # Ex vivo inhibitory sigmoid Emax PD -- Huang 2021 Table 4,
    # 'Infected group' column (WinNonlin 5.2.1)
    # =================================================================
    # Huang 2021 Methods ('PK-PD Integration Analysis') writes:
    #   E = Emax - (Emax - E0) * C^N / (C^N + EC50^N)
    # where E is the signed 24 h change in log10 CCU of M. gallisepticum
    # M17 incubated in infected lung tissue and C is (AUC24h/MIC)ex (h).
    # In Table 4 the authors invert the plateau labels relative to
    # canonical usage: printed 'Emax' (+2.20) is the drug-free control
    # growth (C = 0) and printed 'E0' (-4.53) is the saturating maximal
    # kill (C -> Inf). Canonical roles are assigned here:
    #   e0   <- Table 4 'Emax' = +2.20 (effect at zero exposure)
    #   emax <- Table 4 'E0'   = -4.53 (maximal antibacterial effect)
    # Only the names move; inverting the curve at E = 0, -3 and -4 returns
    # 19.25, 51.19 and 95.26 h, matching Table 4 to two decimal places.
    # Both plateaus are signed log10 fold changes and remain on the natural scale.
    e0 <- 2.20
    label("Change in M. gallisepticum count over 24 h in drug-free lung tissue, log10 CCU (unitless)") # Huang 2021 Table 4, Infected group, 'Emax' = 2.20 Log10CCU (zero-exposure control growth)
    emax <- -4.53
    label("Maximal change in M. gallisepticum count over 24 h, log10 CCU; negative = kill (unitless)") # Huang 2021 Table 4, Infected group, 'E0' = -4.53 Log10CCU (saturating antibacterial kill)
    lec50 <- log(27.68)
    label("Ex vivo AUC24h/MIC producing half the maximal effect EC50 (h)") # Huang 2021 Table 4, Infected group, EC50 = 27.68 h
    hill <- 1.99
    label("Hill coefficient N of the ex vivo AUC24h/MIC effect curve (unitless)") # Huang 2021 Table 4, Infected group, N = 1.99 (WinNonlin natural-scale fit)

    # Measured susceptibility of challenge strain M17 (not estimated in
    # the PK-PD fit); change to apply the model to another isolate.
    mic <- fixed(2)
    label("Tylosin MIC against M. gallisepticum strain M17 (ug/mL)") # Huang 2021 Results, 'Selection of Strains and in vitro PD Study': MIC = 2 ug/mL in FM-4 broth

    # =================================================================
    # Residual error -- not reported in Huang 2021
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on lung-tissue tylosin concentration; not reported (ug/g)") # Huang 2021 Table 2 reports least-squares parameter estimates +/- SD only, no residual SD
    addSd_effect <- fixed(0)
    label("Additive residual SD on 24 h ex vivo bacterial count change, log10 CCU; not reported (unitless)") # Huang 2021 Table 4 reports AIC (0.75) and R^2 (0.9957) only, no residual SD
  })

  model({
    ka <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc <- exp(lvc)

    ec50 <- exp(lec50)

    # Two-compartment open model with first-order absorption from depot
    # into the lung-tissue central compartment.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg/kg divided by vc in L/kg gives mg/L = ug/mL, treated as
    # ug/g under unit lung-tissue density (1 g/mL) per Huang 2021 Tables 1-3.
    Cc <- central / vc

    # Ex vivo PK/PD index of a lung-tissue sample drawn at the current
    # time and incubated statically for 24 h: (AUC24h/MIC)ex = 24 * Cc / MIC.
    # Floor Cc at 0 to protect the fractional power from sub-atol undershoot.
    aucmic_exvivo <- max(Cc, 0) * 24 / mic

    # Signed 24 h change in log10 CCU (positive = net growth, negative = kill).
    effect <- e0 -
      (e0 - emax) * aucmic_exvivo^hill / (aucmic_exvivo^hill + ec50^hill)

    Cc ~ add(addSd)
    effect ~ add(addSd_effect)
  })
}
