LoPresti_2022_zoledronicAcid_model2_pulse <- function() {
  description <- "In vitro (MCF-7 and T47D human breast cancer cell lines). Mechanistic cellular model of zoledronic acid (ZA) uptake, farnesyl pyrophosphate synthase (FPPS) binding and isopentenyl pyrophosphate (IPP) accumulation, Lo Presti 2022 Model 2 fitted to the PULSE-exposure experiment (25 uM ZA for 1 h, then the medium is replaced by fresh medium; MCF-7 data of Raikkonen 2009 and T47D data of Benzaid 2011 pooled). ZA kinetics are those of Model 1 (Eqs 1-2): ZA in the culture medium (medium, uM) exchanges first-order with ZA in the adhered cells (intracellular, pmol/mg cell protein) through kZY, kYZ and the conversion factor rhoZY, and is lost from the medium at kXY. The percentage of FPPS bound in the ZA + enzyme + IPP complex (fpps_bound, %) forms at the second-order rate kBUZ * Z * U from the unbound percentage U = 100 - B and dissociates at kUBG * exp(-lambdaUBG * G), so accumulating IPP stabilises the complex (Eqs 4-5). IPP (ipp, pmol/mg protein) is produced at the constant rate kG = (kXGU * 100 + kXG) * G0 and eliminated at kXGU * U + kXG, so binding the enzyme removes the U-dependent part of IPP elimination (Eq 6). Dose = 25 uM bolus into medium at t = 0; the medium replacement at t* = 1 h (the chi_pulse * delta(t - t*) term of Eq 1) is an evid = 5 replacement of medium by the post-rinse residue Y*+ = 0 uM (Table 2). As printed, that replacement drains the cells within minutes (kYZ = 18.06 /h) and does not reproduce the published pulse curves (Fig 5), which match a medium that is barely depleted; see the validation article. Deterministic: parameters are ordinary-least-squares point estimates (Tables 2 and 3, pulse column); no between-well variability or residual error was modelled. Sibling fits: LoPresti_2022_zoledronicAcid_model1_continuous, LoPresti_2022_zoledronicAcid_model1_pulse, LoPresti_2022_zoledronicAcid_model2_continuous."
  reference <- "Lo Presti E, D'Orsi L, De Gaetano A. A Mathematical Model of In Vitro Cellular Uptake of Zoledronic Acid and Isopentenyl Pyrophosphate Accumulation. Pharmaceutics. 2022;14(6):1262. doi:10.3390/pharmaceutics14061262"
  vignette <- "LoPresti_2022_zoledronicAcid_ipp"

  paper_specific_parameters <- c("lkeff_medium", "keff_intracellular", "lsf_medium_intracellular")

  units <- list(
    time = "h",
    dosing = "uM (zoledronic acid concentration applied to the culture medium, as a bolus into medium)",
    concentration = "pmol/mg (intracellular zoledronic acid and IPP, per mg cell protein); uM (zoledronic acid in the medium); % (FPPS bound in the complex)"
  )

  # medium / intracellular follow the in vitro uptake precedent of
  # Wanika_2024_crizotinib.R; ipp is the intracellular IPP antigen pool and
  # fpps_bound the percentage of FPPS held in the ZA + enzyme + IPP complex
  # (paper B). None is a registered canonical compartment.
  paper_specific_compartments <- c("medium", "intracellular", "ipp", "fpps_bound")
  dosing <- "medium"

  compartmentData <- list(
    medium = list(analyte = "zoledronic acid", units = "uM", specimen = "administration site", verified = TRUE),
    intracellular = list(analyte = "zoledronic acid", units = "pmol/mg", specimen = "tumor", verified = TRUE),
    fpps_bound = list(
      analyte = "farnesyl pyrophosphate synthase (bound in the ZA + enzyme + IPP complex)",
      units = "%",
      specimen = "tumor",
      verified = TRUE
    ),
    ipp = list(analyte = "isopentenyl pyrophosphate", units = "pmol/mg", specimen = "tumor", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species = "in vitro (MCF-7 and T47D human breast cancer cell lines, pooled)",
    n_subjects = NA_integer_,
    n_studies = 2L,
    disease_state = "Breast cancer cell lines MCF-7 (epithelial adenocarcinoma from a metastatic pleural effusion) and T47D, both grown as monolayers in RPMI-1640 with 10% fetal bovine serum at 37 C, 5% CO2; the two lines take up ZA in similar amounts (Section 2.1).",
    dose_range = "25 uM zoledronic acid in the supernatant for 1 h, then replaced by fresh medium (pulse experiment).",
    cell_line = "MCF-7, T47D",
    culture = "IPP: 6-well plates, 10^6 cells per well; ZA: 10-cm dishes, 4 x 10^6 cells per dish (Section 2.1).",
    data_source = "Digitised by Lo Presti 2022 from Raikkonen J et al. Br J Pharmacol. 2009;157:427-435 (MCF-7; 0, 1, 3, 6, 12, 18, 24, 48 h) and Benzaid I et al. Cancer Res. 2011;71:4562-4572 (T47D IPP; 0, 4, 8, 12, 24, 42 h); intracellular ZA by radioactivity, IPP by HPLC-ESI-MS.",
    notes = "Parameters estimated by ordinary least squares on the unweighted sum of squared ZA and IPP residuals (MATLAB fminsearch, fixed-step RK4). Bound enzyme was not measured. The authors' identifiability analysis (Table 5) found the IPP sub-model poorly identified (CV 63% for kXG, 1029% for kXGU, 460% for kBUZ). The pulse IPP observations of the two source papers differ in magnitude; Lo Presti 2022 Fig 5b plots both on a common scale peaking near 48 pmol/mg protein at about 12 h."
  )

  ini({
    # Zoledronate kinetic sub-model: Lo Presti 2022 Table 2, 'Pulse' column
    # (shared by Models 1 and 2)
    lk_medium_intracellular <- log(0.607); label("ZA transfer rate constant from medium to cells kZY (1/h)") # Table 2: kZY = 0.607 /h
    lk_intracellular_medium <- log(18.06); label("ZA transfer rate constant from cells to medium kYZ (1/h)") # Table 2: kYZ = 18.06 /h (Section 3.2 text: 18.0644 /h; the authors call it an unlikely value)
    lkeff_medium <- log(0.029); label("ZA loss (degradation) rate constant in the medium kXY (1/h)") # Table 2: kXY = 0.029 /h
    keff_intracellular <- fixed(0); label("ZA loss (degradation) rate constant within the cells kXZ (1/h)") # Table 2: kXZ = 0; Section 3.5: estimated at extremely small values and fixed at zero
    lsf_medium_intracellular <- log(14.91); label("Conversion factor from medium ZA concentration to intracellular ZA content rhoZY (pmol/mg/uM)") # Table 2: rhoZY = 14.91 pmol/mgprot/uM

    # IPP antigen dynamics sub-model: Lo Presti 2022 Table 3, Model 2 'Pulse' column
    kdeg_ipp_irreducible <- 0; label("Irreducible IPP elimination rate constant at zero unbound enzyme kXG (1/h)") # Table 3: kXG = 0 /h (estimated at zero)
    lkdeg_ipp_fpps_unbound <- log(0.224); label("IPP elimination rate constant per percent of unbound FPPS kXGU (1/h/%)") # Table 3: kXGU = 0.224 /h/% (kXGtot = 22.44 /h implies 0.2244)
    lrbase <- log(0.988); label("Drug-free baseline intracellular IPP G0 (pmol/mg)") # Table 3: G0 = 0.988 pmol/mgprot
    lkon_fpps <- log(0.150); label("Second-order rate constant of FPPS complex formation from intracellular ZA and unbound enzyme kBUZ (mg/pmol/h)") # Table 3: kBUZ = 0.150 /h/(pmol/mgprot)
    lkoff_max_fpps <- log(0.057); label("Maximum dissociation rate constant of the bound FPPS complex kUBG (1/h)") # Table 3: kUBG = 0.057 /h
    lslope_inhibition_ipp <- log(0.017); label("Rate of exponential decay of complex dissociation with intracellular IPP lambdaUBG (mg/pmol)") # Table 3: lambdaUBG = 0.017 /(pmol/mgprot)
  })

  model({
    # Eq 5: total FPPS, expressed as a percentage (U(t0) = 100).
    fpps_total <- 100

    k_medium_intracellular <- exp(lk_medium_intracellular)
    k_intracellular_medium <- exp(lk_intracellular_medium)
    keff_medium <- exp(lkeff_medium)
    sf_medium_intracellular <- exp(lsf_medium_intracellular)
    kdeg_ipp_fpps_unbound <- exp(lkdeg_ipp_fpps_unbound)
    rbase <- exp(lrbase)
    kon_fpps <- exp(lkon_fpps)
    koff_max_fpps <- exp(lkoff_max_fpps)
    slope_inhibition_ipp <- exp(lslope_inhibition_ipp)

    # Section 2.2: kG = (kXGU * U(t0) + kXG) * G0 = kXGtot * G0, the production
    # rate that holds IPP at G0 with all enzyme unbound (Table 3: kXGtot =
    # 22.44 /h, kG = 22.18 pmol/mgprot/h).
    kxg_total <- kdeg_ipp_fpps_unbound * fpps_total + kdeg_ipp_irreducible
    kin <- kxg_total * rbase

    # Eq 1 and Eq 2. The chi_pulse * delta(t - t*) * (Y - Y*+) term of Eq 1
    # is not an ODE term: the medium replacement at t* = 1 h is an evid = 5
    # event that resets medium to Y*+ = 0 uM.
    d/dt(medium) <- -(k_medium_intracellular + keff_medium) * medium +
      k_intracellular_medium / sf_medium_intracellular * intracellular
    d/dt(intracellular) <- sf_medium_intracellular * k_medium_intracellular * medium -
      (keff_intracellular + k_intracellular_medium) * intracellular

    # Eq 5: unbound FPPS percentage (the algebraic variable of the DAE).
    fpps_unbound <- fpps_total - fpps_bound

    # Eq 4: complex formation from ZA and unbound enzyme; dissociation slowed
    # by IPP.
    d/dt(fpps_bound) <- kon_fpps * intracellular * fpps_unbound -
      koff_max_fpps * exp(-slope_inhibition_ipp * ipp) * fpps_bound

    # Eq 6
    d/dt(ipp) <- kin - (kdeg_ipp_fpps_unbound * fpps_unbound + kdeg_ipp_irreducible) * ipp
    ipp(0) <- rbase
  })
}
