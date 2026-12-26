Hanafin_2021_remdesivir_human_digitized <- function() {
  description <- paste(
    "Naive-pooled PK model for intravenous remdesivir and its plasma",
    "nucleoside metabolite GS-441524 (Nuc) in healthy adult volunteers,",
    "fitted by Hanafin 2021 (Supplementary Methods) to mean concentrations",
    "digitized from the single-ascending-dose study of Humeniuk 2020",
    "(3-225 mg as 2 h IV infusions). Remdesivir: two compartments with",
    "first-order irreversible metabolism (kmet) to GS-441524. GS-441524:",
    "two compartments with linear clearance from plasma. Parameters are",
    "per kg and applied to a 70 kg adult. The conversion was fitted 1:1 by",
    "MASS (no molecular-weight correction), so the GS-441524 volumes are",
    "apparent and the GS-441524 output is a mass concentration in ng/mL.",
    "No between-subject variability (fit to mean data)."
  )
  reference <- paste(
    "Hanafin PO, Jermain B, Hickey AJ, Kabanov AV, Kashuba ADM, Sheahan TP,",
    "Rao GG. A mechanism-based pharmacokinetic model of remdesivir",
    "leveraging interspecies scaling to simulate COVID-19 treatment in",
    "humans. CPT Pharmacometrics Syst Pharmacol. 2021;10(2):89-99.",
    "doi:10.1002/psp4.12584 (Supplementary Methods, Supplementary Results,",
    "Table S1, Figures S1-S2)."
  )
  vignette <- "Hanafin_2021_remdesivir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    central = list(analyte = "remdesivir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "remdesivir", units = "mg", specimen = "tissue", verified = TRUE),
    central_gs441524 = list(
      analyte = "GS-441524",
      units = "mg (remdesivir mass converted 1:1)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_gs441524 = list(
      analyte = "GS-441524",
      units = "mg (remdesivir mass converted 1:1)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_median = "70 kg (assumed for the per-kg parameters)",
    disease_state = "Healthy adult volunteers.",
    dose_range = "Single 2 h IV infusion of 3 to 225 mg remdesivir (Figure S2 legend: 3, 10, 30, 150 and 225 mg; panel A also shows one unlabelled dose level).",
    notes = paste(
      "Hanafin 2021 Supplementary Methods 'Human PK Data': mean remdesivir",
      "and GS-441524 plasma concentrations digitized from the published",
      "single-ascending-dose study (Humeniuk 2020, Clin Transl Sci,",
      "doi:10.1111/cts.12840), sampling up to 144 h. Fitted by naive",
      "pooling in Phoenix WinNonlin 8.2; the number of volunteers behind",
      "the digitized means is not given in Hanafin 2021."
    )
  )

  ini({
    lvc <- log(0.034); label("Remdesivir plasma volume VRem,Plasma per kg (L/kg)") # Table S1 VRem,Plasma = 0.034 L/kg (CV 12%)
    lvp <- log(0.029); label("Remdesivir tissue volume VRem,Tissue per kg (L/kg)") # Table S1 VRem,Tissue = 0.029 L/kg (CV 9.8%)
    lq <- log(0.019); label("Remdesivir intercompartmental clearance QRem per kg (L/h/kg)") # Table S1 QRem = 0.019 L/hr/kg (CV 11%)
    lkmet <- log(10.5); label("Remdesivir metabolic rate constant kmet (1/h)") # Table S1 kmet = 10.5 1/h (CV 5.7%)

    lvc_gs441524 <- log(3.45); label("GS-441524 plasma volume VNuc,Plasma per kg (L/kg)") # Table S1 VNuc,Plasma = 3.45 L/kg (CV 29%)
    lvp_gs441524 <- log(4.28); label("GS-441524 tissue volume VNuc,Tissue per kg (L/kg)") # Table S1 VNuc,Tissue = 4.28 L/kg (CV 9.7%)
    lq_gs441524 <- log(0.229); label("GS-441524 intercompartmental clearance QNuc per kg (L/h/kg)") # Table S1 QNuc = 0.229 L/hr/kg (CV 9.1%)
    lcl_gs441524 <- log(0.269); label("GS-441524 clearance from plasma CLNuc per kg (L/h/kg)") # Table S1 CLNuc = 0.269, unit printed 'L/hr'; read as L/hr/kg (Figure S2B; see vignette)

    propSd <- 0.174; label("Proportional residual error, plasma remdesivir (fraction)") # Table S1 ErrorRem,Plasma = 17.4% (CV 7.6%)
    propSd_gs441524 <- 0.125; label("Proportional residual error, plasma GS-441524 (fraction)") # Table S1 ErrorNuc,Plasma = 12.5% (CV 13%)
  })
  model({
    # Per-kg Table S1 parameters applied to a 70 kg adult.
    wt_human <- 70

    vc <- exp(lvc) * wt_human
    vp <- exp(lvp) * wt_human
    q <- exp(lq) * wt_human
    kmet <- exp(lkmet)
    vc_gs441524 <- exp(lvc_gs441524) * wt_human
    vp_gs441524 <- exp(lvp_gs441524) * wt_human
    q_gs441524 <- exp(lq_gs441524) * wt_human
    cl_gs441524 <- exp(lcl_gs441524) * wt_human

    # Supplementary Methods Equations 6-9
    d/dt(central) <- -(kmet + q / vc) * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(central_gs441524) <- kmet * central -
      (cl_gs441524 / vc_gs441524 + q_gs441524 / vc_gs441524) * central_gs441524 +
      q_gs441524 / vp_gs441524 * peripheral1_gs441524
    d/dt(peripheral1_gs441524) <- q_gs441524 / vc_gs441524 * central_gs441524 -
      q_gs441524 / vp_gs441524 * peripheral1_gs441524

    # mg/L to ng/mL
    Cc <- central / vc * 1000
    Cc_gs441524 <- central_gs441524 / vc_gs441524 * 1000

    Cc ~ prop(propSd)
    Cc_gs441524 ~ prop(propSd_gs441524)
  })
}
