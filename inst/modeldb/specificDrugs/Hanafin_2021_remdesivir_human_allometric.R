Hanafin_2021_remdesivir_human_allometric <- function() {
  description <- paste(
    "Human projection by allometric scaling from mouse. Mechanism-based PK",
    "model for intravenous remdesivir, its plasma nucleoside metabolite",
    "GS-441524 (Nuc) and the total phosphorylated nucleoside (TNuc,",
    "treated by the authors as the active triphosphate GS-443902) in lung,",
    "for a 70 kg adult (Hanafin 2021). Structure as in the mouse model",
    "(Hanafin_2021_remdesivir_mouse) without the SC absorption step:",
    "one-compartment remdesivir metabolised (kmet) to two-compartment",
    "GS-441524, which is eliminated only by uptake/phosphorylation (kLung)",
    "into a one-compartment lung TNuc pool with linear clearance.",
    "Parameters are the paper's Table 2 values, scaled from the mouse",
    "estimates with fixed exponents 1 (volumes), 0.75 (clearances) and",
    "-0.25 (rate constants) between 0.025 kg and 70 kg; they were not",
    "estimated against human data. Molar stoichiometry; outputs in uM.",
    "Typical-value simulation model: the paper simulated without",
    "between-subject variability or residual error."
  )
  reference <- paste(
    "Hanafin PO, Jermain B, Hickey AJ, Kabanov AV, Kashuba ADM, Sheahan TP,",
    "Rao GG. A mechanism-based pharmacokinetic model of remdesivir",
    "leveraging interspecies scaling to simulate COVID-19 treatment in",
    "humans. CPT Pharmacometrics Syst Pharmacol. 2021;10(2):89-99.",
    "doi:10.1002/psp4.12584."
  )
  vignette <- "Hanafin_2021_remdesivir"
  units <- list(time = "h", dosing = "mg", concentration = "umol/L")

  compartmentData <- list(
    central = list(analyte = "remdesivir", units = "mg (remdesivir)", specimen = "plasma", verified = TRUE),
    central_gs441524 = list(
      analyte = "GS-441524",
      units = "mg (remdesivir equivalents)",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_gs441524 = list(
      analyte = "GS-441524",
      units = "mg (remdesivir equivalents)",
      specimen = "tissue",
      verified = TRUE
    ),
    lung_gs443902 = list(
      analyte = "total phosphorylated nucleoside (GS-441524 mono-, di- and triphosphate; treated as GS-443902)",
      units = "mg (remdesivir equivalents)",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 0L,
    weight_median = "70 kg (fixed scaling weight)",
    disease_state = "Projection for a 70 kg adult; compared against healthy-volunteer data from the EMA compassionate-use summary.",
    dose_range = "Simulated regimen: 200 mg IV over 30 min on day 1, then 100 mg IV over 30 min once daily on days 2-5.",
    notes = paste(
      "No human data were fitted: every parameter is an allometric",
      "projection of the mouse estimates (Hanafin 2021 Methods 'Allometric",
      "scaling', Equation 6, Table 2). The projection was compared",
      "against EMA compassionate-use healthy-volunteer Cmax, AUC and",
      "half-life (day 1 N = 8, day 5 N = 7; Table 3)."
    )
  )

  ini({
    lvc <- fixed(log(2.05)); label("Remdesivir volume of distribution VRem per kg (L/kg)") # Table 2 VRem = 2.05 L/kg (exponent 1: unchanged from Table 1)
    lkmet <- fixed(log(0.268)); label("Remdesivir metabolic rate constant kmet (1/h)") # Table 2 kmet = 0.268 1/h (= 1.95 * (70/0.025)^-0.25)

    lvc_gs441524 <- fixed(log(5.35)); label("GS-441524 plasma volume VNuc,Plasma per kg (L/kg)") # Table 2 VNuc,Plasma = 5.35 L/kg
    lvp_gs441524 <- fixed(log(11.7)); label("GS-441524 tissue volume VNuc,Tissue per kg (L/kg)") # Table 2 VNuc,Tissue = 11.7 L/kg
    lq_gs441524 <- fixed(log(0.158)); label("GS-441524 intercompartmental clearance QNuc per kg (L/h/kg)") # Table 2 QNuc = 0.158 L/hr/kg (= 1.15 * (70/0.025)^0.75 / 70)
    lkmet_gs443902 <- fixed(log(0.030)); label("GS-441524 lung uptake/phosphorylation rate constant kLung (1/h)") # Table 2 kLung = 0.030 1/h (= 0.217 * (70/0.025)^-0.25)

    lv_lung_gs443902 <- fixed(log(1.69)); label("Lung TNuc volume VTNuc,Lung per kg (L/kg)") # Table 2 VNTP,Lung = 1.69 L/kg
    lcl_lung_gs443902 <- fixed(log(0.311)); label("Lung TNuc intracellular clearance CLTNuc,Lung per kg (L/h/kg)") # Table 2 CLNTP,Lung = 0.311 L/hr/kg (= 2.26 * (70/0.025)^-0.25)
  })
  model({
    # Fixed 70 kg human body weight of the scaling (Methods 'Allometric
    # scaling'); Table 2 reports per-kg values for that weight.
    wt_human <- 70
    # Remdesivir molecular weight (g/mol), Methods 'Pharmacokinetic data'.
    mw_remdesivir <- 602.6

    vc <- exp(lvc) * wt_human
    kmet <- exp(lkmet)
    vc_gs441524 <- exp(lvc_gs441524) * wt_human
    vp_gs441524 <- exp(lvp_gs441524) * wt_human
    q_gs441524 <- exp(lq_gs441524) * wt_human
    kmet_gs443902 <- exp(lkmet_gs443902)
    v_lung_gs443902 <- exp(lv_lung_gs443902) * wt_human
    cl_lung_gs443902 <- exp(lcl_lung_gs443902) * wt_human

    # Equations 2-5 with the IV dose entering the remdesivir plasma compartment
    d/dt(central) <- -kmet * central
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
  })
}
