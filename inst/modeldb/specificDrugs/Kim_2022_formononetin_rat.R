Kim_2022_formononetin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Parent-metabolite population PK model for the",
    "isoflavone formononetin (FMN) and its active metabolite daidzein",
    "(DZN) in male Sprague-Dawley rats after a single 20 mg/kg oral dose",
    "of an FMN solid-dispersion formulation (Kim 2022). FMN is dosed into",
    "an absorption compartment and absorbed first-order (ka) with",
    "bioavailability F into a two-compartment parent disposition model",
    "(central V1, peripheral V2, inter-compartmental clearance CL2). The",
    "total parent clearance CL1 leaves the parent central compartment; the",
    "fraction Fm of CL1 forms DZN (CL1 x Fm) into a one-compartment",
    "metabolite model (volume Vm, clearance CLm), while CL1 x (1 - Fm) is",
    "other (excretory) elimination. Amounts and concentrations are molar",
    "(nmol/kg dose, nmol/L plasma), so the parent-to-metabolite transfer",
    "is mole-for-mole. The apparent disposition parameters are per",
    "kilogram of body weight (V1 = 25 L/kg, CL1 = 20 L/h/kg): that is the",
    "only reading of Table 6 dimensionally consistent with the molar",
    "concentrations and the published Figure 7, and the model is dosed in",
    "nmol/kg (20 mg/kg = 74.6 umol/kg) accordingly -- see the vignette",
    "Errata. Only FMN and DZN were quantifiable; the downstream",
    "isoflavones dihydrodaidzein and equol were below the limit of",
    "quantitation and are not modelled."
  )
  reference <- "Kim JH, Kang DW, Cho SJ, Cho HY. Parent-Metabolite Pharmacokinetic Modeling of Formononetin and Its Active Metabolites in Rats after Oral Administration of Formononetin Formulations. Pharmaceutics. 2022;15(1):45. doi:10.3390/pharmaceutics15010045"
  vignette <- "Kim_2022_formononetin"
  units <- list(
    time = "h",
    dosing = "nmol/kg",
    concentration = "nmol/L"
  )

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. Verified against Kim 2022 Figure 5 (parent-metabolite
  # model scheme) and Section 3.4.
  compartmentData <- list(
    depot = list(analyte = "formononetin", units = "nmol/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "formononetin", units = "nmol/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "formononetin", units = "nmol/kg", specimen = "tissue", verified = TRUE),
    central_daidzein = list(analyte = "daidzein", units = "nmol/kg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    n_subjects = 5L,
    n_studies = 1L,
    sex = "male",
    weight_range = "approximately 222 g (221.70 +/- 4.90 g across the 15 study rats)",
    disease_state = "Healthy male Sprague-Dawley rats; no disease model.",
    dose_range = "Single 20 mg/kg oral gavage of formononetin solid dispersion suspended in 1% HPMC (group 3). The companion groups received 20 mg/kg FMN solution (group 1) or FMN co-crystal (group 2); only the group-3 solid-dispersion profile was used for the model fit.",
    regions = "Republic of Korea (CHA University; IACUC200084).",
    n_observations = "Plasma sampled predose and at 0.08, 0.16, 0.33, 0.5, 1, 2, 4, 8, 12 and 24 h after the oral dose from the jugular vein; FMN, DZN, dihydrodaidzein and equol assayed by UPLC-MS/MS (calibration range 2-200 ng/mL).",
    notes = "Fifteen male Sprague-Dawley rats were randomised 5 per formulation group. Only FMN and DZN were quantifiable in plasma. Group 1 (solution) and group 2 (co-crystal) did not clearly manifest the disposition or absorption phase, so the parent-metabolite model was developed from the group-3 (solid-dispersion) data only (Kim 2022 Section 3.3-3.4). Modelling software: Phoenix WinNonlin 8.2 NLME, naive-pooled plus FOCE-ELS estimation, 1000-replicate bootstrap. Plasma protein binding (ultrafiltration) was 85-93% for FMN and 94-97% for DZN but was not used in the model."
  )

  ini({
    # ---- Parent (FMN) absorption and bioavailability ----
    lka <- log(7.12)
    label("FMN first-order absorption rate constant; ka (1/h)") # Kim 2022 Table 6, row 'ka (1/hr) First-order absorption rate constant' = 7.12
    lfdepot <- log(0.31)
    label("Fraction of the FMN dose absorbed; F (fraction)") # Kim 2022 Table 6, row 'F Fraction of FMN dose absorbed' = 0.31

    # ---- Parent (FMN) two-compartment disposition ----
    # Volumes and clearances are per kg of body weight (see the file header and
    # vignette Errata): the only reading of the Table 6 'L' / 'L/hr' labels that
    # is dimensionally consistent with the molar plasma concentrations and
    # reproduces the published Figure 7 under the 20 mg/kg (= 74.6 umol/kg) dose.
    lcl <- log(19.85)
    label("FMN total clearance; CL1 (L/h/kg)") # Kim 2022 Table 6, row 'CL1 (L/hr) Total clearance of FMN' = 19.85 (printed as L/hr; per-kg here)
    lvc <- log(25.04)
    label("FMN central volume of distribution; V1 (L/kg)") # Kim 2022 Table 6, row 'V1 (L) Volume of distribution of central compartment' = 25.04 (printed as L; per-kg here)
    lq <- log(38.68)
    label("FMN inter-compartmental clearance; CL2 (L/h/kg)") # Kim 2022 Table 6, row 'CL2 (L/hr) Inter-compartmental clearance of FMN' = 38.68 (printed as L/hr; per-kg here)
    lvp <- log(48.31)
    label("FMN peripheral volume of distribution; V2 (L/kg)") # Kim 2022 Table 6, row 'V2 (L) Volume of distribution of peripheral compartment' = 48.31 (printed as L; per-kg here)

    # ---- Metabolite (DZN) formation and one-compartment disposition ----
    # Figure 5: the fraction Fm of the parent total clearance CL1 forms DZN
    # (flux CL1 x Fm x Cc), and CL1 x (1 - Fm) is other elimination; the
    # whole CL1 leaves the parent central compartment. Molar amounts make
    # the parent-to-metabolite conversion mole-for-mole.
    fm <- 0.89
    label("Fraction of FMN total clearance (CL1) forming DZN; Fm (fraction)") # Kim 2022 Table 6, row 'Fm Fraction of CL1 into metabolite compartment' = 0.89
    lcl_daidzein <- log(41.54)
    label("DZN total clearance; CLm (L/h/kg)") # Kim 2022 Table 6, row 'CLm (L/hr) Total clearance of DZN' = 41.54 (printed as L/hr; per-kg here)
    lvc_daidzein <- log(10.46)
    label("DZN volume of distribution; Vm (L/kg)") # Kim 2022 Table 6, row 'Vm (L) Volume of distribution of metabolite compartment' = 10.46 (printed as L; per-kg here)

    # ---- Between-subject variability ----
    # Kim 2022 Table 6 'Random effects' column: the listed estimate equals the
    # square of the adjacent 'CV (%)' / 100 for every row (e.g. sqrt(0.18) =
    # 0.4243 = 42.43%), so the tabulated omega values are log-scale VARIANCES
    # and are used directly in the ~ variance form. IIV was retained on ka, F,
    # V1, CL1, CL2 and Vm only (model M1-4, Kim 2022 Table 5).
    etalka ~ 0.25 # Kim 2022 Table 6, row 'omega ka IIV of ka' variance = 0.25 (CV 50.00%)
    etalfdepot ~ 0.03 # Kim 2022 Table 6, row 'omega F IIV of F' variance = 0.03 (CV 17.32%)
    etalcl ~ 0.05 # Kim 2022 Table 6, row 'omega CL1 IIV of CL1' variance = 0.05 (CV 22.36%)
    etalvc ~ 0.18 # Kim 2022 Table 6, row 'omega V1 IIV of V1' variance = 0.18 (CV 42.43%)
    etalq ~ 0.11 # Kim 2022 Table 6, row 'omega CL2 IIV of CL2' variance = 0.11 (CV 33.17%)
    etalvc_daidzein ~ 1.20 # Kim 2022 Table 6, row 'omega Vm IIV of Vm' variance = 1.20 (CV 109.54%)

    # ---- Residual unexplained variability ----
    # Final error model M1-4-3 (log-additive, Kim 2022 Table 5), encoded as a
    # log-normal (exponential) residual. The proportional model M1-4-1 gave an
    # identical -2LL; the values are read as log-scale SDs.
    expSd <- 0.75
    label("FMN log-scale residual SD; log-additive error (unitless)") # Kim 2022 Table 6, row 'epsilon1 Proportional error of FMN' = 0.75
    expSd_daidzein <- 0.42
    label("DZN log-scale residual SD; log-additive error (unitless)") # Kim 2022 Table 6, row 'epsilon2 Proportional error of DZN' = 0.42
  })

  model({
    # Individual parameters (IIV on ka, F, V1, CL1, CL2, Vm only).
    ka <- exp(lka + etalka)
    fdepot <- exp(lfdepot + etalfdepot)
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp)
    cl_daidzein <- exp(lcl_daidzein)
    vc_daidzein <- exp(lvc_daidzein + etalvc_daidzein)

    # Concentrations entering the clearance-parameterised ODEs.
    Cc <- central / vc
    Cp <- peripheral1 / vp
    Cc_daidzein <- central_daidzein / vc_daidzein

    # Parent FMN: two-compartment disposition with first-order absorption.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl + q) * Cc + q * Cp
    d/dt(peripheral1) <- q * Cc - q * Cp

    # Metabolite DZN: formed from the Fm fraction of parent total clearance
    # (Figure 5, CL1 x Fm x Cc) and cleared one-compartmentally (CLm).
    d/dt(central_daidzein) <- fm * cl * Cc - cl_daidzein * Cc_daidzein

    # Bioavailability of the oral FMN dose.
    f(depot) <- fdepot

    # Observations.
    Cc ~ lnorm(expSd)
    Cc_daidzein ~ lnorm(expSd_daidzein)
  })
}
