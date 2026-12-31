Michels_2019_quinine_rat <- function() {
  description <- paste(
    "Preclinical (rat, male Wistar infected with Plasmodium berghei). Two-compartment",
    "population PK model for total quinine in PLASMA after a single 20 mg/kg IV bolus of",
    "free quinine or of quinine-loaded lipid-core nanocapsules coated with polysorbate 80",
    "(NCP80, anionic) or prepared with Eudragit RS100 (NCEUD, cationic). NCP80 lowers the",
    "intercompartmental clearance and raises the peripheral volume; NCEUD lowers the",
    "intercompartmental clearance and the central volume; clearance is shared by all",
    "formulations. Parameters are per kg body weight. See modellib('Maciel_2024_quinine_rat')",
    "for the whole-blood model the same group later fitted to these data."
  )
  reference <- paste(
    "Michels LR, Maciel TR, Nakama KA, Teixeira FEG, de Carvalho FB, Gundel A,",
    "de Araujo BV, Haas SE. (2019). Effects of Surface Characteristics of Polymeric",
    "Nanocapsules on the Pharmacokinetics and Efficacy of Antimalarial Quinine.",
    "Int J Nanomedicine 14:10165-10178. doi:10.2147/IJN.S227914."
  )
  vignette <- "Michels_2019_quinine"

  # Table 4 labels V1 and CL 'L' and 'L/h', but the values are per kg: the dose
  # is 20 mg/kg, and 20 / V1 = 20 / 0.611 = 33 ug/mL is the free-quinine
  # concentration at the first sample in Figure 2A (about 30-50 ug/mL), whereas a
  # per-rat dose of about 5 mg would give 8 ug/mL. The text also quotes the NCP80
  # peripheral volume as '6.46 L/Kg' (0.956 * exp(1.91) = 6.46).
  units <- list(time = "h", dosing = "mg/kg", concentration = "mg/L")

  covariateData <- list(
    FORM_QUININE_NCP80 = list(
      description = "Quinine dose given as the polysorbate-80-coated poly(epsilon-caprolactone) nanocapsule (NCP80)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (free quinine solution, or NCEUD when FORM_QUININE_NCEUD = 1)",
      notes = paste(
        "Per-animal treatment-arm indicator, mutually exclusive with FORM_QUININE_NCEUD;",
        "both 0 = free quinine. Monolix categorical covariate CAT = NCP80 (Table 4",
        "'beta_Q_CATNCP80', 'beta_V2_NCP80')."
      ),
      source_name = "NCP80"
    ),
    FORM_QUININE_NCEUD = list(
      description = "Quinine dose given as the Eudragit RS100 (cationic) nanocapsule (NCEUD)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (free quinine solution, or NCP80 when FORM_QUININE_NCP80 = 1)",
      notes = paste(
        "Per-animal treatment-arm indicator, mutually exclusive with FORM_QUININE_NCP80;",
        "both 0 = free quinine. Monolix categorical covariate CAT = NCEUD (Table 4",
        "'beta_V1_CATNCEUD', 'beta_Q_CATNCEUD')."
      ),
      source_name = "NCEUD"
    )
  )

  compartmentData <- list(
    central = list(analyte = "quinine", units = "mg/kg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "quinine", units = "mg/kg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "rat (male Wistar, Plasmodium berghei-infected)",
    n_subjects = 18L,
    n_studies = 1L,
    weight_range = "(not reported)",
    sex_female_pct = 0,
    disease_state = paste(
      "Plasmodium berghei malaria: 1e8 infected erythrocytes IV on day 0, PK studied on",
      "day 7 after infection (Methods, Pharmacokinetic Evaluation)."
    ),
    dose_range = "Single 20 mg/kg quinine IV bolus (lateral tail vein) as free quinine, NCP80 or NCEUD",
    regions = "Brazil (Federal University of Pampa)",
    notes = paste(
      "216 total plasma quinine concentrations from 18 rats (6 per formulation in",
      "Figure 2A), sampled at 0.083, 0.25, 0.5, 1, 2, 4, 6, 8, 12, 18, 24 and 30 h and",
      "assayed by HPLC-MS (calibration 10-2500 ng/mL). Free-quinine concentrations were",
      "quantifiable to 8 h, nanocapsule concentrations to 24 h. Monolix 4.3.3 (SAEM).",
      "Body weights are not reported. Methods state n = 9 per group for the PK study and",
      "Table 3 NCA uses n = 5, 4 and 6; the popPK dataset has 18 animals."
    )
  )

  ini({
    # Table 4. Monolix categorical covariate model (Equations 4-5):
    # log(P_i) = log(P_pop) + beta_P_CAT * CAT + eta_P, CAT = NCP80 or NCEUD.
    # The K12 / K21 rows of Table 4 are derived from these values and are
    # reproduced to the printed precision (see the vignette).
    lcl <- log(0.453); label("Clearance, all formulations (L/h/kg)") # Table 4: CL = 0.453 (RSE 9.01%)
    lvc <- log(0.611); label("Central volume of free quinine and NCP80 (L/kg)") # Table 4: V1 = 0.611 (RSE 18.4%)
    lq <- log(1.98); label("Intercompartmental clearance of free quinine (L/h/kg)") # Table 4: Q pop = 1.98 (RSE 44.1%)
    lvp <- log(0.956); label("Peripheral volume of free quinine and NCEUD (L/kg)") # Table 4: V2 pop = 0.956 (RSE 42%)

    cov_form_nceud_vc <- -1.29; label("NCEUD effect on log central volume (unitless)") # Table 4: beta_V1_CATNCEUD = -1.29 (RSE 18%)
    cov_form_ncp80_q <- -1.71; label("NCP80 effect on log intercompartmental clearance (unitless)") # Table 4: beta_Q_CATNCP80 = -1.71 (RSE 32.3%)
    cov_form_nceud_q <- -3.59; label("NCEUD effect on log intercompartmental clearance (unitless)") # Table 4: beta_Q_CATNCEUD = -3.59 (RSE 15.5%)
    cov_form_ncp80_vp <- 1.91; label("NCP80 effect on log peripheral volume (unitless)") # Table 4: beta_V2_NCP80 = 1.91 (RSE 32.3%)

    # Table 4 'Interindividual Variability' column. Monolix 4.3 reports omega,
    # the SD of the log-normal eta, so the variance is omega^2.
    etalcl ~ 0.1089 # Table 4: IIV CL omega = 0.330 (RSE 20.7%)
    etalvc ~ 0.071824 # Table 4: IIV V1 omega = 0.268 (RSE 30.6%)
    etalq ~ 0.564001 # Table 4: IIV Q omega = 0.751 (RSE 20.4%)
    etalvp ~ 0.931225 # Table 4: IIV V2 omega = 0.965 (RSE 19.3%)

    propSd <- 0.39; label("Proportional residual error (fraction)") # Table 4: Residual variability, proportional model = 0.39 (RSE 6.08%)
  })

  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + cov_form_nceud_vc * FORM_QUININE_NCEUD + etalvc)
    q <- exp(
      lq +
        cov_form_ncp80_q * FORM_QUININE_NCP80 +
        cov_form_nceud_q * FORM_QUININE_NCEUD +
        etalq
    )
    vp <- exp(lvp + cov_form_ncp80_vp * FORM_QUININE_NCP80 + etalvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Equations 3a-3b; Equation 3c (the cumulative eliminated amount) is not carried.
    d/dt(central) <- k21 * peripheral1 - k12 * central - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Total plasma quinine concentration (mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
