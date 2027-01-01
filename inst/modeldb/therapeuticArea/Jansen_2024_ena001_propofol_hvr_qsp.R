Jansen_2024_ena001_propofol_hvr_qsp <- function() {
  description <- paste(
    "QSP. Jansen 2024 respiratory-control model of the hypoxic ventilatory",
    "response (HVR) and its depression by propofol and reversal by the",
    "carotid-body BK-channel blocker ENA-001, in healthy adults. Four",
    "coupled parts: (1) two-compartment PK of propofol and of ENA-001;",
    "(2) a propofol effect compartment (2.5 min half-time) and the drug",
    "interaction function F that depresses (propofol, sigmoid) and restores",
    "(ENA-001, linear-power) ventilation; (3) a ventilatory controller in",
    "which oxygen (S) and carbon dioxide (G) sensitivities interact",
    "multiplicatively; (4) alveolar/venous oxygen and carbon dioxide",
    "kinetics. The hypoxic challenge is supplied as inspired PO2 / PCO2",
    "covariates. Eleven ODEs, time in minutes, drug concentrations in",
    "ug/mL, gas pressures in kPa, ventilation in L/min. Physiologic gas",
    "constants fixed to literature values.",
    sep = " "
  )
  reference <- paste(
    "Jansen SC, van Lemmen M, Olofsen E, Moss L, Pergolizzi JV Jr, Miller T,",
    "Colucci RD, van Velzen M, Kremer P, Dahan A, van der Schrier R,",
    "Niesters M (2024). Reversal of Propofol-induced Depression of the",
    "Hypoxic Ventilatory Response by BK-channel Blocker ENA-001: A",
    "Randomized Controlled Trial. Anesthesiology 140(6):1076-1087.",
    "doi:10.1097/ALN.0000000000004915. PMID: 38241294. PMCID: PMC11097949.",
    "Pharmacodynamic estimates from Table 2; pharmacokinetic estimates from",
    "Supplemental Table 1; structural equations 1-10 and fixed physiologic",
    "constants from the Materials and Methods.",
    sep = " "
  )
  vignette <- "Jansen_2024_ena001_propofol_hvr"
  dosing <- c("central_propofol", "central_ena001")

  # Every ODE state is a drug PK amount, a drug effect-site concentration,
  # or a respiratory-physiology state (alveolar / mixed-venous gas content
  # and effect-site gas pressure). None maps onto a canonical PK compartment
  # role, so all are declared paper-specific.
  paper_specific_compartments <- c(
    "central_propofol",
    "periph_propofol",
    "central_ena001",
    "periph_ena001",
    "effect_propofol",
    "palv_co2",
    "palv_o2",
    "cven_co2",
    "cven_o2",
    "peff_co2",
    "peff_o2"
  )
  paper_specific_parameters <- c("lg_co2", "lpco2_base", "lpo2_base", "lve_base", "lvts_co2", "lvts_o2")

  units <- list(time = "min", dosing = "ug", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear scaling of both drugs' volumes and clearances with weight,",
        "reference 70 kg (the cohort mean, Table 1). PK model fitted",
        "'assuming linear scaling with weight' (Materials and Methods,",
        "ENA-001 and Propofol Pharmacokinetics).",
        sep = " "
      ),
      source_name = "WT"
    ),
    INSP_PO2 = list(
      description = "Inspired (dry) partial pressure of oxygen driving the alveolar gas kinetics",
      units = "kPa",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Experimental forcing input (dynamic end-tidal forcing, Respiratory",
        "Testing). Resting humidified room air is about 20 kPa; the hypoxic",
        "steps target an arterial oxygen saturation of about 80% (inspired",
        "PO2 about 5.8-7 kPa). Supplied per record in the event table.",
        sep = " "
      ),
      source_name = "INSP_PO2"
    ),
    INSP_PCO2 = list(
      description = "Inspired partial pressure of carbon dioxide driving the alveolar gas kinetics",
      units = "kPa",
      type = "continuous",
      reference_category = NULL,
      notes = "Experimental forcing input; about 0 for room air. Supplied per record in the event table.",
      source_name = "INSP_PCO2"
    )
  )

  compartmentData <- list(
    central_propofol = list(analyte = "propofol", units = "ug", specimen = "plasma", verified = TRUE),
    periph_propofol = list(analyte = "propofol", units = "ug", specimen = "plasma", verified = TRUE),
    central_ena001 = list(analyte = "ENA-001", units = "ug", specimen = "plasma", verified = TRUE),
    periph_ena001 = list(analyte = "ENA-001", units = "ug", specimen = "plasma", verified = TRUE),
    effect_propofol = list(
      analyte = "propofol effect-site concentration",
      units = "ug/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    palv_co2 = list(
      analyte = "alveolar (= arterial) carbon dioxide partial pressure",
      units = "kPa",
      specimen = "not applicable",
      verified = TRUE
    ),
    palv_o2 = list(
      analyte = "alveolar (= arterial) oxygen partial pressure",
      units = "kPa",
      specimen = "not applicable",
      verified = TRUE
    ),
    cven_co2 = list(
      analyte = "mixed-venous carbon dioxide content",
      units = "mL/100mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    cven_o2 = list(
      analyte = "mixed-venous oxygen content",
      units = "mL/100mL",
      specimen = "whole blood",
      verified = TRUE
    ),
    peff_co2 = list(
      analyte = "effect-site (controller) carbon dioxide partial pressure",
      units = "kPa",
      specimen = "not applicable",
      verified = TRUE
    ),
    peff_o2 = list(
      analyte = "effect-site (controller) oxygen partial pressure",
      units = "kPa",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12L,
    n_studies = 1L,
    age_range = "19-41 years",
    age_median = "28 years (mean)",
    weight_range = "70 +/- 12 kg (mean +/- SD)",
    weight_median = "70 kg (mean)",
    sex_female_pct = 41.7,
    race_ethnicity = c(Caucasian = 83.3, Black = 8.3, Asian = 8.3),
    disease_state = "healthy volunteers (respiratory-stimulant proof-of-concept)",
    dose_range = paste(
      "Crossover: placebo, low-dose ENA-001 (33.3 ug/kg/min for 10 min then",
      "6.7 ug/kg/min) and high-dose ENA-001 (33.3 ug/kg/min for 20 min then",
      "18.3 ug/kg/min), each during a fixed propofol sequence giving",
      "measured steady-state propofol of about 0.6 (low) and 2.0 (high)",
      "ug/mL and ENA-001 of about 0.6 (low) and 1.0 (high) ug/mL.",
      sep = " "
    ),
    regions = "Netherlands (Leiden University Medical Center)",
    notes = paste(
      "14 randomized, 12 completed all three visits and were used in the",
      "PK/PD analysis (Table 1). Analysis in NONMEM 7.5.1.",
      sep = " "
    )
  )

  ini({
    # =====================================================================
    # Pharmacokinetics -- Supplemental Table 1 (estimates for the 70 kg
    # reference). The supplement labels the clearance columns 'L/h', but
    # that is a unit typo: propofol clearance of 2.09 L/h is physiologically
    # impossible (textbook ~1.8 L/min) and, with the published infusion
    # rates, L/h overpredicts the measured plasma concentrations about
    # 50-fold. The clearances are L/min, which reproduces the reported
    # steady-state concentrations (0.6/2.0 ug/mL propofol, 0.6/1.0 ug/mL
    # ENA-001). See the vignette Errata.
    # =====================================================================
    lvc_propofol <- log(9.9); label("Propofol central volume V1 at 70 kg (L)")  # Suppl Table 1 propofol V1 = 9.9 L
    lvp_propofol <- log(51.4); label("Propofol peripheral volume V2 at 70 kg (L)")  # Suppl Table 1 propofol V2 = 51.4 L
    lcl_propofol <- log(2.09); label("Propofol central clearance CL1 at 70 kg (L/min)")  # Suppl Table 1 propofol CL1 = 2.09 (L/min, see Errata)
    lq_propofol <- log(1.61); label("Propofol intercompartmental clearance CL2 at 70 kg (L/min)")  # Suppl Table 1 propofol CL2 = 1.61 (L/min)

    lvc_ena001 <- log(8.3); label("ENA-001 central volume V1 at 70 kg (L)")  # Suppl Table 1 ENA-001 V1 = 8.3 L
    lvp_ena001 <- log(82.4); label("ENA-001 peripheral volume V2 at 70 kg (L)")  # Suppl Table 1 ENA-001 V2 = 82.4 L
    lcl_ena001 <- log(0.88); label("ENA-001 central clearance CL1 at 70 kg (L/min)")  # Suppl Table 1 ENA-001 CL1 = 0.88 (L/min)
    lq_ena001 <- log(1.82); label("ENA-001 intercompartmental clearance CL2 at 70 kg (L/min)")  # Suppl Table 1 ENA-001 CL2 = 1.82 (L/min)

    # Effect-site equilibration half-times (fixed, not estimated;
    # Pharmacodynamics paragraph). ENA-001 half-time is 0 min, so its
    # effect-site concentration equals plasma and needs no state.
    lthalf_eff_propofol <- fixed(log(2.5)); label("Propofol blood-effect-site equilibration half-time (min)")  # Methods: 'Propofol blood-effect-site half-time was assumed to be 2.5 min'

    # =====================================================================
    # Pharmacodynamic interaction -- Table 2 (eq 9).
    # F(CEP,CEE) = (1 + 0.5*(CEE/C50E)) / (1 + (CEP/C50P)^gamma)
    # =====================================================================
    lec50_propofol <- log(1.47); label("Propofol effect-site concentration giving 50% HVR depression, C50P (ug/mL)")  # Table 2 C50 propofol = 1.47
    lec50_ena001 <- log(0.51); label("ENA-001 steady-state concentration giving 50% HVR restoration, C50E (ug/mL)")  # Table 2 C50 ENA-001 = 0.51
    hill <- 1.6; label("Shape parameter gamma of the propofol depression (unitless)")  # Table 2 gamma propofol = 1.6

    # =====================================================================
    # Respiratory controller and gas kinetics -- Table 2 (estimated).
    # =====================================================================
    lvts_co2 <- log(14.3); label("Tissue storage volume for carbon dioxide (L)")  # Table 2 V_TS CO2 = 14.3 L
    lvts_o2 <- log(9.7); label("Tissue storage volume for oxygen (L)")  # Table 2 V_TS O2 = 9.7 L
    lpco2_base <- log(5.2); label("Baseline alveolar PCO2 (kPa)")  # Table 2 PCO2 at baseline = 5.2 kPa
    lpo2_base <- log(14.7); label("Baseline alveolar PO2 (kPa)")  # Table 2 PO2 at baseline = 14.7 kPa
    lvd_vent <- log(2.6); label("Dead-space ventilation (L/min)")  # Table 2 Vp (dead space ventilation) = 2.6 L/min
    ltime_constant_effect_site <- log(0.78); label("Effect-site gas-pressure time constant (min)")  # Table 2 tau = 0.78 min
    lve_base <- log(5.0); label("Baseline minute ventilation (L/min)")  # Table 2 Ventilation at baseline = 5.0 L/min
    lg_co2 <- log(10.7); label("Hypercapnic ventilatory sensitivity G (L/min/kPa)")  # Table 2 G = 10.7 L/min/kPa
    lslope_ventilation_so2 <- log(0.13); label("Hypoxic ventilatory sensitivity S (L/min/%)")  # Table 2 S = 0.13 L/min/%

    # =====================================================================
    # Between-subject variability -- Table 2 and Supplemental Table 1 report
    # omega^2 (between-subject) and separate nu^2 (inter-occasion) variances.
    # Only the between-subject omega^2 terms are encoded as IIV here; the
    # inter-occasion nu^2 terms require an occasion design and are recorded
    # in the vignette Errata. eta names follow the log-parameter they act on.
    # =====================================================================
    etalg_co2 ~ 0.47  # Table 2 G between-subject omega^2 = 0.47
    etalslope_ventilation_so2 ~ 0.12  # Table 2 S between-subject omega^2 = 0.12
    etalec50_propofol ~ 0.20  # Table 2 C50 propofol between-subject omega^2 = 0.20
    etalvc_ena001 ~ 0.047  # Suppl Table 1 ENA-001 V1 between-subject omega^2 = 0.047
    etalcl_propofol ~ 0.017  # Suppl Table 1 propofol CL1 between-subject omega^2 = 0.017

    # Residual (within-subject) noise is reported per output but is not
    # attached as a residual-error model here: this is a deterministic
    # mechanistic simulator with five simultaneously fitted outputs (two drug
    # concentrations and three physiologic signals), so the structural model
    # is packaged without an estimation residual (cf. the deterministic QSP
    # models in this library). The reported proportional residual variances
    # are, for reference: propofol sigma^2 = 0.025 (SD 0.158), ENA-001
    # sigma^2 = 0.029 (SD 0.170) (Suppl Table 1); alveolar PCO2 sigma^2 =
    # 0.058, alveolar PO2 sigma^2 = 2.62, ventilation sigma^2 = 7.0 (Table 2).
  })

  model({
    # ===================================================================
    # 0. Fixed physiologic constants (Materials and Methods). Gas
    #    production/consumption in L/min; pressures kPa; contents mL/100mL.
    # ===================================================================
    q_co <- 5 # cardiac output (L/min)
    vco2_prod <- 0.2 # carbon dioxide production (L/min; 200 mL/min)
    vo2_cons <- 0.25 # oxygen consumption (L/min; 250 mL/min)
    v_alv <- 3 # alveolar volume (L)
    o2cap <- 20.85 # oxygen content at 100% saturation (mL/100mL)
    lam0 <- 1.2 # STPD-to-BTPS conversion
    lam1 <- 0.115 # linear CO2 solubility (kPa per mL/100mL)
    lam2 <- 100 # gas-in-air to gas-in-blood conversion
    delta <- 0.1 # hinge-function smoothing (eq 8)
    mmhg <- 7.50062 # kPa -> mmHg for the oxygen-saturation equation

    # ===================================================================
    # 1. Individual parameters
    # ===================================================================
    vc_propofol <- exp(lvc_propofol) * (WT / 70)
    vp_propofol <- exp(lvp_propofol) * (WT / 70)
    cl_propofol <- exp(lcl_propofol + etalcl_propofol) * (WT / 70)
    q_propofol <- exp(lq_propofol) * (WT / 70)
    vc_ena001 <- exp(lvc_ena001 + etalvc_ena001) * (WT / 70)
    vp_ena001 <- exp(lvp_ena001) * (WT / 70)
    cl_ena001 <- exp(lcl_ena001) * (WT / 70)
    q_ena001 <- exp(lq_ena001) * (WT / 70)

    ke0_propofol <- log(2) / exp(lthalf_eff_propofol)
    c50p <- exp(lec50_propofol + etalec50_propofol)
    c50e <- exp(lec50_ena001)

    vts_co2 <- exp(lvts_co2)
    vts_o2 <- exp(lvts_o2)
    pco2_base <- exp(lpco2_base)
    po2_base <- exp(lpo2_base)
    vd_vent <- exp(lvd_vent)
    time_constant_effect_site <- exp(ltime_constant_effect_site)
    ve_base <- exp(lve_base)
    g_co2 <- exp(lg_co2 + etalg_co2)
    slope_ventilation_so2 <- exp(lslope_ventilation_so2 + etalslope_ventilation_so2)

    # ===================================================================
    # 2. Pharmacokinetics -- two compartments each, micro-constants
    # ===================================================================
    k10p <- cl_propofol / vc_propofol
    k12p <- q_propofol / vc_propofol
    k21p <- q_propofol / vp_propofol
    k10e <- cl_ena001 / vc_ena001
    k12e <- q_ena001 / vc_ena001
    k21e <- q_ena001 / vp_ena001

    d/dt(central_propofol) <- -(k10p + k12p) * central_propofol + k21p * periph_propofol
    d/dt(periph_propofol) <- k12p * central_propofol - k21p * periph_propofol
    d/dt(central_ena001) <- -(k10e + k12e) * central_ena001 + k21e * periph_ena001
    d/dt(periph_ena001) <- k12e * central_ena001 - k21e * periph_ena001

    # Plasma concentrations (ug/mL = amount in ug / volume in L / 1000)
    Cc_propofol <- central_propofol / vc_propofol / 1000
    Cc_ena001 <- central_ena001 / vc_ena001 / 1000

    # Propofol effect compartment (concentration); ENA-001 half-time 0 so
    # its effect-site concentration equals plasma.
    d/dt(effect_propofol) <- ke0_propofol * (Cc_propofol - effect_propofol)
    CEP <- effect_propofol
    CEE <- Cc_ena001

    # ===================================================================
    # 3. Drug interaction F (eq 9): propofol depresses (sigmoid), ENA-001
    #    restores (linear-power). F = 1 at baseline, 0.5 at propofol C50.
    # ===================================================================
    Fint <- (1 + 0.5 * (CEE / c50e)) / (1 + (CEP / c50p)^hill)

    # ===================================================================
    # 4. Oxygen-saturation and blood-content relationships (eq 3-6).
    #    SO2 uses PO2 in mmHg (Severinghaus form); contents in mL/100mL.
    # ===================================================================
    pm_alv <- palv_o2 * mmhg
    so2f_alv <- 1 / (1 + 23400 / (pm_alv * (pm_alv * pm_alv + 150)))
    ccont_o2_alv <- o2cap * so2f_alv + 0.003 * pm_alv # alveolar O2 content (eq 6)
    ccont_co2_alv <- palv_co2 / lam1 # alveolar CO2 content (eq 3)

    pm_eff <- peff_o2 * mmhg
    so2pct_eff <- 100 / (1 + 23400 / (pm_eff * (pm_eff * pm_eff + 150)))
    pm_b <- po2_base * mmhg
    so2pct_b <- 100 / (1 + 23400 / (pm_b * (pm_b * pm_b + 150)))

    # ===================================================================
    # 5. Ventilatory controller (eq 7-8). H is the hinge function; the
    #    oxygen (S) and carbon dioxide (G) terms interact multiplicatively
    #    and the whole hypoxic/hypercapnic term is scaled by the drug
    #    interaction F.
    # ===================================================================
    hinge0 <- delta * log(1 + exp(0 / delta))
    xco2 <- peff_co2 - pco2_base
    hinge <- delta * log(1 + exp(xco2 / delta))
    VE <- ve_base - g_co2 * hinge0 +
      Fint * (slope_ventilation_so2 * (so2pct_b - so2pct_eff) + 1) * g_co2 * hinge
    VA <- VE - vd_vent # alveolar ventilation

    # Effective hypoxic ventilatory sensitivity (the paper's 'HVR'): the
    # product S x G scaled by F, reported as L/min per % desaturation at
    # the prevailing hypercapnic drive.
    HVR <- Fint * slope_ventilation_so2 * g_co2 * hinge

    # ===================================================================
    # 6. Alveolar and mixed-venous gas kinetics (eq 1-2). Inspired gas is
    #    supplied as covariates.
    # ===================================================================
    d/dt(palv_co2) <- (VA * (INSP_PCO2 - palv_co2) +
      lam0 * q_co * (cven_co2 - ccont_co2_alv)) / v_alv
    d/dt(palv_o2) <- (VA * (INSP_PO2 - palv_o2) +
      lam0 * q_co * (cven_o2 - ccont_o2_alv)) / v_alv
    d/dt(cven_co2) <- (q_co * (ccont_co2_alv - cven_co2) + lam2 * vco2_prod) / vts_co2
    d/dt(cven_o2) <- (q_co * (ccont_o2_alv - cven_o2) - lam2 * vo2_cons) / vts_o2
    d/dt(peff_co2) <- (palv_co2 - peff_co2) / time_constant_effect_site
    d/dt(peff_o2) <- (palv_o2 - peff_o2) / time_constant_effect_site

    # ===================================================================
    # 7. Baseline initial conditions. Gas pressures start at the estimated
    #    baselines; mixed-venous contents at their steady-state values given
    #    the fixed production/consumption (eq 2 solved for d/dt = 0).
    # ===================================================================
    palv_co2(0) <- pco2_base
    palv_o2(0) <- po2_base
    peff_co2(0) <- pco2_base
    peff_o2(0) <- po2_base
    cven_co2(0) <- pco2_base / lam1 + lam2 * vco2_prod / q_co
    cven_o2(0) <- o2cap / (1 + 23400 / ((po2_base * mmhg) * ((po2_base * mmhg) * (po2_base * mmhg) + 150))) +
      0.003 * po2_base * mmhg - lam2 * vo2_cons / q_co

    # Reported outputs (plain assignments; see the ini() note on residual
    # error): the two drug plasma concentrations Cc_propofol / Cc_ena001
    # above, the three physiologic signals palv_co2 / palv_o2 / VE, and the
    # effective hypoxic sensitivity HVR.
  })
}
