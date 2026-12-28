Yang_2019_danofloxacin_swine <- function() {
  description <- paste(
    "Preclinical (swine). Two-compartment pharmacokinetic model with",
    "first-order absorption and no lag time for danofloxacin in healthy",
    "fragrance pigs after a single 2.5 mg/kg intramuscular injection",
    "(Yang 2019). Yang 2019 fitted each of six pigs individually in WinNonlin",
    "v.5.2.1 and selected the two-compartment structure by Minimum Akaike",
    "Information Criteria Estimates (MAICE). Parameterised in micro-constant",
    "form directly from Table 2 (Ka, K10, K12, K21 and apparent central",
    "volume Vc/F in L/kg), matching the body-weight-normalised 2.5 mg/kg",
    "dose so central/vc yields plasma concentrations directly in ug/mL",
    "(mg/L) without assuming a body weight to convert Table 2's absolute",
    "clearance (7.75 L/h). Because only the intramuscular route was studied,",
    "Vc (and the implied CL = K10 * Vc = 0.57 L/h/kg and Vp = Vc * K12 / K21",
    "= 2.15 L/kg) are apparent values per bioavailability (Vc/F, CL/F, Vp/F).",
    "Yang 2019 reported arithmetic means and SDs of the six individual fits",
    "with no mixed-effects inter-individual variance or residual-error model,",
    "so no eta parameters are included and addSd is held at 0 for",
    "deterministic typical-value simulation.",
    sep = " "
  )
  reference <- paste(
    "Yang Y, Zhang Y, Li J, Cheng P, Xiao T, Muhammad I, Yu H, Liu R,",
    "Zhang X. (2019). Susceptibility breakpoint for Danofloxacin against",
    "swine Escherichia coli. BMC Veterinary Research 15:51.",
    "doi:10.1186/s12917-019-1783-2. PMID: 30717803. PMCID: PMC6360659.",
    "PK parameters: Table 2; concentration-time curve: Figure 4;",
    "Monte Carlo CO_PD analysis: Figure 5 and Methods.",
    sep = " "
  )
  vignette <- "Yang_2019_danofloxacin_swine"
  units <- list(
    time = "h",
    dosing = "mg/kg",
    concentration = "ug/mL"
  )

  # All three states hold body-weight-normalised danofloxacin amounts (mg/kg),
  # matching the 2.5 mg/kg IM dose and the L/kg volumes in Table 2 so that
  # central / vc is in mg/L == ug/mL. verified = TRUE: analyte is danofloxacin
  # (HPLC-fluorescence assay, Methods 'Pharmacokinetic study') and sampled
  # matrix is plasma (EDTA-K2 blood centrifuged at 3000 g for 10 min).
  compartmentData <- list(
    depot = list(analyte = "danofloxacin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "danofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "danofloxacin", units = "mg/kg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "swine (fragrance pig)",
    n_subjects = 6L,
    n_studies = 1L,
    age_median = "5 months",
    weight_range = "14-16 kg",
    sex_female_pct = NA_real_,
    disease_state = "healthy",
    dose_range = "single 2.5 mg/kg body weight intramuscular injection of danofloxacin (purity > 99%)",
    organism = "Escherichia coli (1233 swine isolates for MIC/ECV; strain JLP95 (O8) for in vitro time-kill; ATCC 25922 QC)",
    regions = "China (Northeast Agricultural University, Harbin, Heilongjiang Province)",
    sampling = paste(
      "Brachiocephalic vein blood (5 mL) into EDTA-K2 tubes at 0, 0.25",
      "(printed as 0.15 h in Methods text and 0.25 h in Figure 4 caption),",
      "0.5, 1, 2, 4, 6, 8, 12, 24, 48 and 72 h post-dose; plasma detectable",
      "through 48 h and below LOQ after 72 h. HPLC with fluorescence",
      "detection (ex 280 nm, em 450 nm; LOD 0.005 ug/mL, LOQ 0.01 ug/mL,",
      "linear 0.01-1.5 ug/mL, R^2 = 0.9999, inter-day CV 0.18-1.50%,",
      "recovery 85.80-103.40%).",
      sep = " "
    ),
    notes = paste(
      "Six healthy 5-month-old fragrance pigs acclimatised for 1 week on a",
      "drug-free commercial diet (Methods 'Animals'). Two-stage individual",
      "compartmental fits in WinNonlin v.5.2.1 (MAICE selected a",
      "two-compartment model for all 6 pigs); Table 2 reports arithmetic",
      "mean +/- SD across the 6 pigs. The paper also determined an ECV of",
      "8 ug/mL from 1233 swine E. coli isolates and a Monte Carlo CO_PD of",
      "0.03 ug/mL (target AUC0-24/MIC >= 125, PTA 92.25%).",
      sep = " "
    )
  )

  ini({
    # =================================================================
    # Structural PK parameters -- Yang 2019 Table 2 (mean +/- SD, n = 6
    # pigs after 2.5 mg/kg i.m. danofloxacin, WinNonlin v.5.2.1).
    #
    # Micro-constant + central-volume parameterisation uses five
    # directly tabulated values with consistent per-kg units (1/h and
    # L/kg). Because only intramuscular data were fitted, vc is the
    # apparent central volume Vc/F.
    #
    # Cross-checks against Table 2 secondary parameters:
    #   kel + k12 + k21 = 0.25 + 0.32 + 0.34 = 0.91 1/h == alpha + beta
    #   Vp = Vc * K12 / K21 = 2.28 * 0.32 / 0.34 = 2.15 L/kg (Table 2: 2.16)
    #   Vss = Vc + Vp = 4.43 L/kg (Table 2: 4.17 +/- 0.76)
    #   CL/F = Vc * K10 = 0.57 L/h/kg (x 15 kg = 8.55 L/h; Table 2: 7.75 +/- 1.74 L/h)
    # =================================================================
    lka  <- log(2.00)
    label("First-order intramuscular absorption rate constant Ka (1/h)") # Yang 2019 Table 2: Ka = 2.00 +/- 0.51 1/h
    lkel <- log(0.25)
    label("Central compartment elimination rate constant K10 (1/h)") # Yang 2019 Table 2: K10 = 0.25 +/- 0.08 1/h
    lk12 <- log(0.32)
    label("Central-to-peripheral distribution rate constant K12 (1/h)") # Yang 2019 Table 2: K12 = 0.32 +/- 0.20 1/h
    lk21 <- log(0.34)
    label("Peripheral-to-central redistribution rate constant K21 (1/h)") # Yang 2019 Table 2: K21 = 0.34 +/- 0.23 1/h
    lvc  <- log(2.28)
    label("Apparent central volume of distribution Vc/F (L/kg)") # Yang 2019 Table 2: Vc = 2.28 +/- 0.39 liter/kg

    # =================================================================
    # Residual error -- not reported in Yang 2019 (two-stage WinNonlin
    # fits report parameter mean +/- SD only, with no residual SD).
    # Held at 0 for deterministic typical-value simulation.
    # =================================================================
    addSd <- fixed(0)
    label("Additive residual SD on plasma danofloxacin concentration; not reported (ug/mL)") # Yang 2019 Table 2 reports parameter mean +/- SD only, no residual error model
  })

  model({
    # 1. Structural parameters (typical values; no IIV model reported)
    ka  <- exp(lka)
    kel <- exp(lkel)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    vc  <- exp(lvc)

    # 2. Two-compartment ODE system with first-order IM absorption
    #    (Yang 2019 Results 'Pharmacokinetic characteristics of DANO in plasma',
    #    Table 2 micro-constants Ka, K10, K12, K21)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 3. Observation: amount (mg/kg) / volume (L/kg) = mg/L == ug/mL
    Cc <- central / vc
    Cc ~ add(addSd)
  })
}
