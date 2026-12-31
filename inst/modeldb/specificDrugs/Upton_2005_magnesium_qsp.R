Upton_2005_magnesium_qsp <- function() {
  description <- "QSP (preclinical, conscious sheep). Kinetic-dynamic cardiovascular model of intravenous magnesium. A recirculatory pharmacokinetic model (lung, body/extracellular and deep/intracellular distribution volumes, with cardiac-output-dependent first-pass dilution) is linked to a constrained Frank-Starling-baroreceptor two-compartment (arterial/venous) cardiovascular model. The total arterial magnesium concentration drives systemic vascular resistance (threshold-linear, Eq. 9) and venous compliance (threshold step, Eq. 10); the cardiovascular model's cardiac output feeds back onto magnesium disposition. Deterministic average-sheep model (the time-courses were averaged across sheep, so there is no between-animal variability and no residual error). Structural values are from Upton 2005 Tables 2 and 4 and the published Scientist model code (Additional File 4). Reproduces the baseline haemodynamics of Table 1 and predicts the arterial magnesium, cardiac output and mean arterial pressure time-courses for a 30 mmol intravenous infusion (Figures 8, 10-13)."
  reference <- "Upton RN, Ludbrook GL (2005). Pharmacokinetic-pharmacodynamic modelling of the cardiovascular effects of drugs - method development and application to magnesium in sheep. BMC Pharmacol 5:5. doi:10.1186/1471-2210-5-5. PMID 15760466. Structural equations and parameter values taken from the published Scientist model code (Additional File 4)."
  vignette <- "Upton_2005_magnesium"

  # Non-canonical, paper-mechanistic states: three recirculatory magnesium
  # concentration pools (arterial/lung, venous/body and deep/intracellular)
  # and the two dynamic blood-volume states of the Frank-Starling model.
  paper_specific_compartments <- c(
    "cartx",
    "cvenx",
    "cdeepx",
    "vv",
    "va"
  )

  paper_specific_parameters <- c(
    "contractility_myocardial",
    "CPLratio",
    "HRgain",
    "MAPset",
    "sf_sympathetic_chronotropy",
    "sf_sympathetic_contractility",
    "Vbody",
    "Vdeep",
    "carte",
    "cplv_hi",
    "cplv_lo",
    "cplv_thr",
    "dose_magnesium",
    "svr_base",
    "svr_int",
    "svr_slope",
    "svr_thr"
  )
  units <- list(
    time = "min",
    dosing = "mmol",
    concentration = "mmol/L"
  )

  compartmentData <- list(
    cartx = list(
      analyte = "magnesium (exogenous, arterial/lung pool)",
      units = "mmol/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    cvenx = list(
      analyte = "magnesium (exogenous, venous/body pool)",
      units = "mmol/L",
      specimen = "whole blood",
      verified = TRUE
    ),
    cdeepx = list(
      analyte = "magnesium (exogenous, deep/intracellular pool)",
      units = "mmol/L",
      specimen = "tissue",
      verified = TRUE
    ),
    vv = list(
      analyte = "venous blood volume",
      units = "L",
      specimen = "not applicable",
      verified = TRUE
    ),
    va = list(
      analyte = "arterial blood volume",
      units = "L",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "sheep (conscious, chronically instrumented)",
    n_subjects = 5,
    n_studies = 2,
    disease_state = "healthy adult sheep",
    dose_range = "30 mmol magnesium intravenously over 2 min (Data set 1, model development) or over 5 min (Data set 2, validation)",
    notes = "The cardiovascular and kinetic data were averaged across sheep, so the model represents the response of the average sheep and carries no between-animal variability. Data set 1 (development, Upton 2005 ref [9]) was 30 mmol over 2 min in 5 sheep with arterial and coronary-sinus magnesium, cardiac output, mean arterial pressure, heart rate, contractility (dp/dt) and filling-pressure (LVEDP) measurements to 25 min. Data set 2 (validation, ref [8]) was 30 mmol over 5 min in a separate 5 sheep (arterial magnesium, cardiac output, mean arterial pressure). Baseline haemodynamic targets are compiled in Table 1."
  )

  ini({
    # --- Recirculatory pharmacokinetic parameters (Upton 2005 Table 4; the
    #     full-precision values are from the Scientist model code, Additional
    #     File 4 (AF4)). Deterministic average-sheep fit, so every value is fixed().
    v_lung <- fixed(0.887882700)
    label("Lung (arterial) apparent distribution volume (L)") # Table 4 Vlung = 0.887 (0.221) L; AF4 0.887882700
    Vbody <- fixed(4.02320383)
    label("Body (venous/extracellular) apparent distribution volume (L)") # Table 4 Vbody = 4.023 (0.486) L; AF4 4.02320383
    cl <- fixed(0.00207346389)
    label("Renal clearance (L/min)") # Table 4 CL = 0.0021 (0.1286) L/min (sd > estimate: non-identifiable, low renal clearance); AF4 0.00207346389
    ps_deep <- fixed(0.589345819)
    label("Permeability-surface area product into the deep compartment (L/min)") # Table 4 PS = 0.589 (0.227) L/min; AF4 0.589345819
    Vdeep <- fixed(8.63100078)
    label("Deep (intracellular) apparent distribution volume (L)") # Table 4 Vdeep = 8.63 (5.39) L; AF4 8.63100078
    carte <- fixed(0.86)
    label("Baseline endogenous arterial magnesium concentration (mmol/L)") # AF4 Carte = 0.86

    # --- Baseline cardiovascular parameters (Upton 2005 Table 2; S1/S2 from AF4)
    CPLratio <- fixed(20)
    label("Ratio of venous to arterial compliance (unitless)") # Table 2 CPLratio = 20 (CV 17.7%)
    v_blood <- fixed(3.5)
    label("Total blood volume (L)") # Table 2 Vblood = 3.5 L (CV 17.9%)
    MAPset <- fixed(100)
    label("Baroreceptor mean-arterial-pressure set point (mmHg)") # Table 2 MAPset = 100 mmHg (CV 4.2%)
    HRgain <- fixed(1.8)
    label("Baroreceptor heart-rate gain (beats/min/mmHg)") # Table 2 HRgain = 1.8 bpm/mmHg (CV 23.6%)
    contractility_myocardial <- fixed(3000)
    label("Myocardial contractility index (mmHg/s)") # Table 2 CNT = 3000 mmHg/sec (CV 4.9%)
    sf_sympathetic_chronotropy <- fixed(1)
    label("Sympathetic-tone coefficient, chronotropy (unitless)") # AF4 S1 = 1 (baseline)
    sf_sympathetic_contractility <- fixed(1)
    label("Sympathetic-tone coefficient, contractility (unitless)") # AF4 S2 = 1 (baseline)

    # --- Concentration-effect (link) parameters (Upton 2005 Eqns 9-10; AF4)
    svr_base <- fixed(17)
    label("Systemic vascular resistance below the SVR threshold (mmHg*min/L)") # Eqn 9 SVR = 17 for Cart < threshold (Table 2 SVR = 17, CV 5.5%)
    svr_slope <- fixed(-1.75874)
    label("Slope of SVR on arterial magnesium (mmHg*min/mmol)") # AF4 slopeSVR = -1.75874 (Eqn 9 -1.759)
    svr_int <- fixed(21.68329)
    label("Intercept of the SVR-magnesium line (mmHg*min/L)") # AF4 intSVR = 21.68329 (Eqn 9 21.68)
    svr_thr <- fixed(2.662873)
    label("Arterial magnesium threshold for the SVR effect (mmol/L)") # AF4 thresholdSVR = 2.662873 (Eqn 9 2.66)
    cplv_lo <- fixed(0.45)
    label("Venous compliance below the CPLv threshold (L/mmHg)") # Eqn 10 CPLv = 0.45 for Cart < threshold (Table 2 CPLv = 0.45, CV 12.7%)
    cplv_hi <- fixed(0.50)
    label("Venous compliance above the CPLv threshold (L/mmHg)") # Eqn 10 CPLv = 0.50 for Cart >= threshold
    cplv_thr <- fixed(2)
    label("Arterial magnesium threshold for the venous-compliance effect (mmol/L)") # AF4 thresholdCPLv = 2 (Eqn 10)

    # --- Dosing scenario (Upton 2005 Methods). Default = Data set 1 (30 mmol
    #     over 2 min); set tau = 5 to reproduce the validation Data set 2.
    dose_magnesium <- fixed(30)
    label("Magnesium dose (mmol)") # Methods: 30 mmol magnesium
    dur_iv <- fixed(2)
    label("Zero-order infusion duration (min)") # Data set 1: 2 min; Data set 2 (validation): 5 min (AF4 tau = 5)
    t_intervention <- fixed(0)
    label("Infusion start time (min)") # AF4 start = 0

    # --- Observation / residual error. Deterministic average-sheep model: no
    #     residual error was estimated (Methods: time-courses averaged across
    #     sheep). The SDs are fixed(0) so the model is a typical-value simulator.
    addSd <- fixed(0)
    label("Additive residual SD, arterial magnesium (mmol/L)") # not estimated (deterministic model)
    addSd_CO <- fixed(0)
    label("Additive residual SD, cardiac output (L/min)") # not estimated (deterministic model)
    addSd_MAP <- fixed(0)
    label("Additive residual SD, mean arterial pressure (mmHg)") # not estimated (deterministic model)
  })

  model({
    # ---- Zero-order magnesium infusion as an empirical forcing function
    #      (AF4 R0 = pulse(dose, start, tau); delivers `dose` mmol at the
    #      constant rate dose/tau over [tdose, tdose + tau]). ----
    R0 <- (t >= t_intervention & t < t_intervention + dur_iv) * dose_magnesium / dur_iv

    # ---- Total arterial magnesium concentration (AF4 Cart = Carte + Cartx) ----
    Cart <- carte + cartx

    # ---- Concentration-effect link functions (AF4; Eqns 9-10) ----
    # SVR: linear in Cart above a threshold, otherwise the baseline value.
    SVR <- svr_slope * Cart + svr_int
    if (Cart < svr_thr) {
      SVR <- svr_base
    }
    # CPLv: a step between two venous-compliance states at the threshold.
    CPLv <- cplv_hi
    if (Cart < cplv_thr) {
      CPLv <- cplv_lo
    }

    # ---- Constrained Frank-Starling-baroreceptor cardiovascular model (AF4) ----
    # Compliances and unstressed (heart-not-pumping) volumes / mean circulatory pressure.
    CPLa <- CPLv / CPLratio
    Va0 <- v_blood / (CPLratio + 1)
    Vv0 <- v_blood - Va0
    MCP <- Va0 / CPLa

    # Desired stressed volumes/pressures: ~1/3 of blood arterial when stressed.
    # xa (3 L) and xv (0.06 L) are the stressed-pressure scaling factors (AF4).
    PaS <- 3 / CPLa
    VaS <- v_blood / 3
    PvS <- 0.06 / CPLv
    VvS <- v_blood * 2 / 3

    # Venous pressure (CVP): linear in venous volume through (Vv0, MCP),
    # constrained to be non-negative (AF4 IFLTZERO(CVPtemp, 0, CVPtemp)).
    slopeCVP <- (MCP - PvS) / (Vv0 - VvS)
    interCVP <- MCP - slopeCVP * Vv0
    CVP <- slopeCVP * vv + interCVP
    if (CVP < 0) {
      CVP <- 0
    }

    # Arterial pressure (MAP): linear in arterial volume through (Va0, MCP),
    # constrained to be at least the mean circulatory pressure
    # (AF4 IFLTZERO(MAPtemp - MCP, MCP, MAPtemp)).
    slopeMAP <- (PaS - MCP) / (VaS - Va0)
    interMAP <- MCP - slopeMAP * Va0
    MAP <- slopeMAP * va + interMAP
    if (MAP < MCP) {
      MAP <- MCP
    }

    # Baroreceptor heart-rate control, constrained to [0, 220] (AF4).
    HR <- MAPset + (MAPset - MAP) * HRgain * sf_sympathetic_chronotropy
    if (HR < 0) {
      HR <- 0
    }
    if (HR > 220) {
      HR <- 220
    }

    # Stroke volume from CVP and contractility: a logistic ("cardiac output
    # curve") rising to a plateau, constrained to be non-negative (AF4).
    # kc (1e-5) is the contractility unit-conversion factor; SVlim/SV50/nSV
    # (5.1 / 2.55 / 1.9) are the logistic plateau, half-CVP and Hill factor.
    kc <- 0.00001 * sf_sympathetic_contractility
    SV <- (5.1 * CVP^1.9) / (2.55^1.9 + CVP^1.9) * kc * contractility_myocardial
    if (SV < 0) {
      SV <- 0
    }

    # Left-side cardiac output (CO = SV*HR) and venous return (COr). CVP is
    # already constrained non-negative, so COr = (MAP - CVP)/SVR (AF4).
    CO <- SV * HR
    COr <- (MAP - CVP) / SVR

    # ---- Recirculatory magnesium disposition (AF4). The concentration-form
    #      ODEs Vlung*Cartx' = R0 + CO*(Cvenx - Cartx), etc., are written here
    #      with the volume divided through. CO is the common cardiac-output term
    #      shared with the cardiovascular model, so magnesium alters its own
    #      kinetics through its effect on cardiac output. ----
    d/dt(cartx) <- (R0 + CO * (cvenx - cartx)) / v_lung
    d/dt(cvenx) <- (CO * (cartx - cvenx) + ps_deep * (cdeepx - cvenx) - cl * cartx) / Vbody
    d/dt(cdeepx) <- ps_deep * (cvenx - cdeepx) / Vdeep

    # ---- Blood-volume dynamics (AF4 Vv' = COr - CO, Va' = CO - COr). The
    #      volumes start at the unstressed (heart-not-pumping) partition and
    #      reach the pumping baseline during a pre-dose equilibration period. ----
    d/dt(vv) <- COr - CO
    d/dt(va) <- CO - COr
    va(0) <- v_blood / (CPLratio + 1)
    vv(0) <- v_blood - v_blood / (CPLratio + 1)

    # ---- Outputs. Cc is the total arterial magnesium concentration; CO and
    #      MAP are the validated cardiovascular endpoints (Figure 13). The
    #      exogenous arterial concentration and the other haemodynamic
    #      variables (CVP, HR, SVR, SV) are returned as model columns. ----
    Cartx <- cartx
    Cc <- Cart
    Cc ~ add(addSd)
    CO ~ add(addSd_CO)
    MAP ~ add(addSd_MAP)
  })
}
