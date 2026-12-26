Hanafin_2021_remdesivir_mouse <- function() {
  description <- paste(
    "Preclinical (mouse). Mechanism-based naive-pooled PK model for",
    "subcutaneous remdesivir, its plasma nucleoside metabolite GS-441524",
    "(Nuc) and the total phosphorylated nucleoside (TNuc, treated by the",
    "authors as the active triphosphate GS-443902) in lung homogenate of",
    "female carboxylesterase-1c knockout (Ces1c -/-) mice (Hanafin 2021).",
    "Remdesivir: one compartment with first-order SC absorption and",
    "first-order irreversible metabolism (kmet) to GS-441524. GS-441524:",
    "two compartments, eliminated only by a first-order uptake/conversion",
    "rate constant (kLung) into the lung TNuc compartment. TNuc: one",
    "compartment with linear intracellular clearance. Volumes and",
    "clearances are apparent (conditioned on the unknown SC",
    "bioavailability) and expressed per kg body weight. The fit was in",
    "molar units, so all states carry remdesivir-mass equivalents and the",
    "outputs are converted to uM with the remdesivir molecular weight",
    "(602.6 g/mol). No between-animal variability (naive pooled fit)."
  )
  reference <- paste(
    "Hanafin PO, Jermain B, Hickey AJ, Kabanov AV, Kashuba ADM, Sheahan TP,",
    "Rao GG. A mechanism-based pharmacokinetic model of remdesivir",
    "leveraging interspecies scaling to simulate COVID-19 treatment in",
    "humans. CPT Pharmacometrics Syst Pharmacol. 2021;10(2):89-99.",
    "doi:10.1002/psp4.12584."
  )
  vignette <- "Hanafin_2021_remdesivir"
  units <- list(time = "h", dosing = "mg/kg", concentration = "umol/L")

  compartmentData <- list(
    depot = list(
      analyte = "remdesivir",
      units = "mg/kg (remdesivir)",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "remdesivir", units = "mg/kg (remdesivir)", specimen = "plasma", verified = TRUE),
    central_gs441524 = list(
      analyte = "GS-441524",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_gs441524 = list(
      analyte = "GS-441524",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_gs443902 = list(
      analyte = "total phosphorylated nucleoside (GS-441524 mono-, di- and triphosphate; treated as GS-443902)",
      units = "mg/kg (remdesivir equivalents)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (Ces1c -/-, C57BL/6J background)",
    n_subjects = NA_integer_,
    n_studies = 2L,
    sex_female_pct = 100,
    disease_state = "Uninfected carboxylesterase-1c knockout mice (Ces1c -/- removes the plasma carboxylesterase that mice, unlike humans, carry).",
    dose_range = "Plasma study: 25 mg/kg SC single dose. Lung study: 25 mg/kg SC twice daily (2 doses) or 50 mg/kg SC once daily.",
    notes = paste(
      "Hanafin 2021 Methods 'Pharmacokinetic data': plasma remdesivir and",
      "GS-441524 from 3 mice per timepoint at 0.25, 0.5, 1, 2, 4, 6, 8 and",
      "12 h after 25 mg/kg SC; lung total nucleoside phosphates from",
      "terminal samples at 1, 2, 6, 12 and 24 h (mice per timepoint not",
      "stated). Data originate from Sheahan 2017 (Sci Transl Med",
      "9:eaal3653); studies run by Gilead Sciences at CRO Jackson. Fitted",
      "by naive pooling in Phoenix WinNonlin 8.2, so no per-animal count or",
      "between-animal variability enters the model."
    )
  )

  ini({
    lka <- log(3.31); label("First-order SC absorption rate constant ka (1/h)") # Table 1 ka = 3.31 1/h (%CV 29)
    lvc <- log(2.05); label("Apparent remdesivir volume of distribution VRem (L/kg)") # Table 1 VRem = 2.05 L/kg (%CV 23)
    lkmet <- log(1.95); label("First-order metabolic rate constant remdesivir to GS-441524 kmet (1/h)") # Table 1 kmet = 1.95 1/h (%CV 26)

    lvc_gs441524 <- log(5.35); label("Apparent GS-441524 plasma volume VNuc,Plasma (L/kg)") # Table 1 VNuc,Plasma = 5.35 L/kg (%CV 10)
    lvp_gs441524 <- log(11.7); label("Apparent GS-441524 tissue volume VNuc,Tissue (L/kg)") # Table 1 VNuc,Tissue = 11.7 L/kg (%CV 49)
    lq_gs441524 <- log(1.15); label("GS-441524 intercompartmental clearance QNuc (L/h/kg)") # Table 1 QNuc = 1.15 L/hr/kg (%CV 20)
    lkmet_gs443902 <- log(0.217); label("GS-441524 lung uptake/phosphorylation rate constant kLung (1/h)") # Table 1 kLung = 0.217 1/h (%CV 21)

    lv_lung_gs443902 <- log(1.69); label("Apparent lung TNuc volume VTNuc,Lung (L/kg)") # Table 1 VNTP,Lung = 1.69 L/kg (%CV 33)
    lcl_lung_gs443902 <- log(2.26); label("Lung TNuc intracellular clearance CLTNuc,Lung (L/h/kg)") # Table 1 CLNTP,Lung = 2.26 L/hr/kg (%CV 17)

    addSd <- 0.412; label("Additive residual error, plasma remdesivir (uM)") # Table 1 ErrorRem,Plasma = 0.412 uM (%CV 18)
    propSd_gs441524 <- 0.278; label("Proportional residual error, plasma GS-441524 (fraction)") # Table 1 ErrorNuc,Plasma = 27.8% (%CV 16)
    propSd_Clung_gs443902 <- 0.489; label("Proportional residual error, lung TNuc (fraction)") # Table 1 ErrorNTP,Lung = 48.9% (%CV 16)
  })
  model({
    # Remdesivir molecular weight (g/mol), Methods 'Pharmacokinetic data'.
    # States hold remdesivir-mass equivalents (mg/kg); the 1:1 molar
    # conversion makes amount / volume * 1000 / mw_remdesivir the molar
    # concentration (uM) of each species.
    mw_remdesivir <- 602.6

    ka <- exp(lka)
    vc <- exp(lvc)
    kmet <- exp(lkmet)
    vc_gs441524 <- exp(lvc_gs441524)
    vp_gs441524 <- exp(lvp_gs441524)
    q_gs441524 <- exp(lq_gs441524)
    kmet_gs443902 <- exp(lkmet_gs443902)
    v_lung_gs443902 <- exp(lv_lung_gs443902)
    cl_lung_gs443902 <- exp(lcl_lung_gs443902)

    # Equations 1-5
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kmet * central
    d/dt(central_gs441524) <- kmet * central -
      (kmet_gs443902 + q_gs441524 / vc_gs441524) * central_gs441524 +
      q_gs441524 / vp_gs441524 * peripheral1_gs441524
    d/dt(peripheral1_gs441524) <- q_gs441524 / vc_gs441524 * central_gs441524 -
      q_gs441524 / vp_gs441524 * peripheral1_gs441524
    d/dt(lung_gs443902) <- kmet_gs443902 * central_gs441524 -
      cl_lung_gs443902 / v_lung_gs443902 * lung_gs443902

    Cc <- central / vc * 1000 / mw_remdesivir
    Cc_gs441524 <- central_gs441524 / vc_gs441524 * 1000 / mw_remdesivir
    Clung_gs443902 <- lung_gs443902 / v_lung_gs443902 * 1000 / mw_remdesivir

    Cc ~ add(addSd)
    Cc_gs441524 ~ prop(propSd_gs441524)
    Clung_gs443902 ~ prop(propSd_Clung_gs443902)
  })
}
