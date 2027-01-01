Tewes_2020_colistin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Joint plasma and pulmonary epithelial-lining-fluid",
    "(ELF) population PK model for colistin (COLI) after intratracheal",
    "delivery to male Sprague-Dawley rats, fitted in S-ADAPT to 44 plasma",
    "and 24 ELF profiles (Tewes 2020). Systemic disposition is a",
    "two-compartment model (central Vc, peripheral Vp, clearance CLT,",
    "distribution clearance Q). The aerosol dose enters a lung depot with",
    "bioavailability Faero and transfers first-order (ka) into an ELF",
    "compartment of fixed physiological volume (30 uL/kg). Only unbound",
    "drug (fu = 0.45) exchanges between plasma and ELF, via a symmetric",
    "two-way diffusion clearance (QELF) and a saturable Hill-type influx",
    "transfer from ELF to central (Vmax,in, km, gamma). The km of the",
    "saturable influx is the only parameter that differed between",
    "formulations: it is ~6-fold lower for the INU-COLI dry powder than for",
    "the COLI solutions, which the authors interpret as faster systemic",
    "absorption that lowers the ELF:plasma AUC ratio from ~570 (solution)",
    "to ~95 (dry powder). Formulation is carried by the FORM_COLISTIN_DPI",
    "indicator."
  )
  reference <- paste(
    "Tewes F, Bahamondez-Canas TF, Smyth HDC. Comparison between Colistin",
    "Sulfate Dry Powder and Solution for Pulmonary Delivery. Pharmaceutics.",
    "2020;12(6):557. doi:10.3390/pharmaceutics12060557. PMID 32560289.",
    "Structure: Methods 2.4.5 and Appendix C (Figure A3) with Equation (2)",
    "/ (A1). Parameter estimates: Appendix D, Table A1. Validation targets:",
    "Figure 4 and the ELF:plasma AUC ratios in Section 3.2. The structural",
    "model was developed by Gontijo 2014 (ref. [17])."
  )
  vignette <- "Tewes_2020_colistin"
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  covariateData <- list(
    FORM_COLISTIN_DPI = list(
      description = paste(
        "Formulation indicator: 1 = INU-COLI dry powder delivered by",
        "intratracheal insufflation, 0 = aqueous colistin solution",
        "(reference). Shifts only the saturable ELF-to-central influx km."
      ),
      units = "(binary)",
      type = "categorical",
      source_name = "formulation (solution vs dry powder)",
      notes = "Reference level 0 = aqueous colistin solution; 1 = INU-COLI dry powder."
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley)",
    sex = "male",
    n_subjects = 68L,
    n_studies = 1L,
    n_concentrations = "44 plasma profiles and 24 ELF (urea-corrected bronchoalveolar lavage) samples",
    weight_range = "324 +/- 24 g (mean +/- SD)",
    disease_state = "Healthy male Sprague-Dawley rats",
    dose_range = paste(
      "Target 0.35 mg/kg colistin base, intratracheal, as a COLI solution",
      "(PennCentury MicroSprayer), an INU-COLI dry powder (Penn-Century",
      "DP-4 insufflator), or a solution made by dissolving the INU-COLI",
      "powder."
    ),
    notes = paste(
      "Methods 2.4: male Sprague-Dawley rats (n = 68), 324 +/- 24 g. Arterial",
      "plasma sampled at 0, 0.25, 0.5, 1, 2, 3, 4 h (n = 44); ELF derived from",
      "bronchoalveolar lavage at 0.5, 2, 3 h with urea as a dilution marker",
      "(n = 24). Plasma concentrations below quantification handled with the",
      "Beal M3 method. Only unbound colistin distributes between plasma and",
      "lung; plasma unbound fraction fixed at 45%."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "colistin", units = "mg/kg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "colistin", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "colistin", units = "mg/kg", specimen = "tissue", verified = TRUE),
    elf = list(analyte = "colistin", units = "mg/kg", specimen = "epithelial lining fluid", verified = TRUE)
  )

  paper_specific_parameters <- c("lk_depot_elf")

  ini({
    lcl <- log(0.39); label("Total systemic clearance CLT (L/h/kg)") # Table A1: CLT = 0.39 L/h/kg (RSE 5%)
    lvc <- log(0.22); label("Central volume of distribution Vc (L/kg)") # Table A1: Vc = 0.22 L/kg (RSE 7%)
    lq <- log(0.32); label("Central-peripheral distribution clearance Q (L/h/kg)") # Table A1: Q = 0.32 L/h/kg (RSE 1%)
    lvp <- log(0.18); label("Peripheral volume of distribution Vp (L/kg)") # Table A1: Vp = 0.18 L/kg (RSE 1%)
    lk_depot_elf <- log(2.39); label("First-order transfer rate depot to ELF ka (1/h)") # Table A1: ka = 2.39 /h (RSE 1%)
    logitfdepot <- qlogis(0.64); label("Aerosol systemic bioavailability Faero (fraction)") # Table A1: Faero = 64% (RSE 6%)
    lq_elf <- log(3.0e-5); label("Two-way plasma-ELF diffusion clearance QELF (L/h/kg)") # Table A1: QELF = 3.0e-5 L/h/kg (RSE 1%)
    lv_elf <- fixed(log(30e-6)); label("ELF compartment volume VELF (L/kg)") # Table A1: VELF = 30e-6 L/kg (fixed)
    lvmax_elf_central <- log(0.98); label("Maximum ELF-to-central saturable influx rate Vmax,in (mg/h/kg)") # Table A1: Vmax,in = 0.98 mg/h/kg (RSE 2%)
    lkm_elf_central <- log(236); label("ELF concentration at half-maximal influx km, solution (mg/L)") # Table A1: km (solutions) = 236 ug/mL (RSE 1%)
    cov_form_colistin_dpi_km_elf_central <- log(38 / 236); label("Dry-powder effect on influx km (unitless)") # Table A1: km (dry powder) = 38 ug/mL (RSE 5%)
    hill <- 4.0; label("Hill slope factor gamma of the saturable influx (unitless)") # Table A1: gamma = 4.0 (RSE 1%)
    fu <- fixed(0.45); label("Unbound fraction in plasma (fraction)") # Methods 2.4.5: fu fixed at 45% (ref. [20])

    etalcl ~ 0.046876 # Table A1: IIV on CLT = 22% CV -> log(1 + 0.22^2)
    etalvc ~ 0.060625 # Table A1: IIV on Vc = 25% CV -> log(1 + 0.25^2)
    etalogitfdepot ~ 0.60 # Table A1: IIV on Faero = 26% CV; logit-scale variance reproducing ~26% CV at Faero = 0.64

    propSd <- 0.13; label("Proportional residual error, plasma (fraction)") # Table A1: proportional error on plasma = 13% CV
    propSd_Celf <- 0.85; label("Proportional residual error, ELF (fraction)") # Table A1: proportional error on ELF = 85% CV
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)
    k_depot_elf <- exp(lk_depot_elf)
    fdepot <- expit(logitfdepot + etalogitfdepot)
    q_elf <- exp(lq_elf)
    v_elf <- exp(lv_elf)
    vmax_elf_central <- exp(lvmax_elf_central)
    km_elf_central <- exp(lkm_elf_central + cov_form_colistin_dpi_km_elf_central * FORM_COLISTIN_DPI)

    Cc <- central / vc
    Cp <- peripheral1 / vp
    Celf <- elf / v_elf

    # Saturable Hill influx from ELF to central (Vin, a mass flux), Eq. (2)/(A1)
    vin <- vmax_elf_central * Celf^hill / (km_elf_central^hill + Celf^hill)
    # Symmetric two-way diffusion on unbound drug; net flux ELF -> central
    diffFlux <- q_elf * (Celf - fu * Cc)

    d/dt(depot) <- -k_depot_elf * depot
    d/dt(elf) <- k_depot_elf * depot - diffFlux - vin
    d/dt(central) <- diffFlux + vin - cl * Cc - q * (Cc - Cp)
    d/dt(peripheral1) <- q * (Cc - Cp)
    f(depot) <- fdepot

    Cc ~ prop(propSd)
    Celf ~ prop(propSd_Celf)
  })
}
