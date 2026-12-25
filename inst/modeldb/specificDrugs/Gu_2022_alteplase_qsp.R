Gu_2022_alteplase_qsp <- function() {
  description <- paste(
    "QSP. Systemic pharmacokinetic-pharmacodynamic (PKPD) model of intravenous thrombolysis",
    "with alteplase (tissue plasminogen activator, tPA) given either as free tPA or",
    "encapsulated in activated-platelet-targeted nanovesicles (tPA-NV), from Gu 2022. A",
    "single plasma compartment (3.9 L) carries free tPA, tPA-loaded NV, empty NV and seven",
    "fibrinolytic proteins: plasminogen, plasmin, alpha2-antiplasmin, the plasmin-antiplasmin",
    "complex, fibrinogen, alpha2-macroglobulin and plasminogen activator inhibitor-1. Each",
    "protein turns over with first-order elimination set by its literature half-life and a",
    "constant generation rate kel * C0 (Eq A30-A31), and reacts in plasma by tPA-catalysed",
    "plasminogen activation, reversible plasmin-antiplasmin binding with inactivation,",
    "plasmin-catalysed fibrinogen degradation, plasmin inactivation by alpha2-macroglobulin",
    "and tPA inactivation by PAI-1 (Eq A12-A16). tPA leaks passively out of circulating NV",
    "(Eq A26). Dose free tPA (mg) into `central` and tPA-NV (as mg of encapsulated tPA)",
    "into `central_np`. All parameters were taken from the literature or the authors'",
    "earlier in vitro work; none was estimated against clinical data in this paper. The",
    "paper's 1-D clot-site transport and local fibrinolysis (PDE) model, which uses this",
    "model's output as its inlet condition, is not included."
  )
  reference <- paste(
    "Gu B, Huang Y, Manchester EL, Hughes AD, Thom SAM, Chen R, Xu XY.",
    "Multiphysics Modelling and Simulation of Thrombolysis via Activated Platelet-Targeted",
    "Nanomedicine. Pharm Res. 2022;39(1):41-56. doi:10.1007/s11095-021-03161-2.",
    "Model structure: main text Eq 1-4 and Supporting Information Section A.2",
    "(Eq A12-A16, A26) and A.4 (Eq A30-A31); parameter values: Supporting Information",
    "Tables B.1 and B.3."
  )
  vignette <- "Gu_2022_alteplase_qsp"

  # Fibrinolytic plasma proteins and the empty-nanovesicle pool of Gu 2022 Eq 1-4.
  # fibrinogen is canonical; the others keep descriptive protein names.
  paper_specific_compartments <- c(
    "plasminogen",
    "plasmin",
    "antiplasmin",
    "plasmin_antiplasmin",
    "macroglobulin",
    "pai1",
    "nv_empty"
  )
  paper_specific_parameters <- c(
    "bl_ap",
    "bl_fbg",
    "bl_mg",
    "bl_pai",
    "bl_plg",
    "bl_pls",
    "bl_tpa",
    "k_mg",
    "k_pai",
    "kleak",
    "km_fbg",
    "km_plg",
    "koff_ap",
    "kon_ap",
    "mw_tpa",
    "vrel"
  )

  units <- list(time = "min", dosing = "mg", concentration = "uM")

  compartmentData <- list(
    central = list(
      analyte = "alteplase (free tPA)",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_np = list(
      analyte = "alteplase encapsulated in nanovesicles (tPA-NV), as mg of encapsulated tPA",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    nv_empty = list(
      analyte = "empty nanovesicles after tPA leakage",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    ),
    plasminogen = list(analyte = "plasminogen", units = "uM", specimen = "plasma", verified = TRUE),
    plasmin = list(analyte = "plasmin", units = "uM", specimen = "plasma", verified = TRUE),
    antiplasmin = list(analyte = "alpha2-antiplasmin", units = "uM", specimen = "plasma", verified = TRUE),
    plasmin_antiplasmin = list(
      analyte = "plasmin-alpha2-antiplasmin complex",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    ),
    fibrinogen = list(analyte = "fibrinogen", units = "uM", specimen = "plasma", verified = TRUE),
    macroglobulin = list(analyte = "alpha2-macroglobulin", units = "uM", specimen = "plasma", verified = TRUE),
    pai1 = list(
      analyte = "plasminogen activator inhibitor-1",
      units = "uM",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    disease_state = "Acute ischaemic stroke (simulated; no patient data were fitted)",
    dose_range = paste(
      "Simulated regimens: alteplase 0.9 mg/kg (10% bolus + 90% infused over 1 h); tPA-NV",
      "carrying 0.9 or 0.45 mg/kg tPA by the same regimen, or 0.09 mg/kg tPA as a single bolus"
    ),
    notes = paste(
      "Simulation study. Parameters come from the literature (plasma volume, protein",
      "half-lives and baseline concentrations, fibrinolytic rate constants) and from the",
      "authors' in vitro nanovesicle experiments (Huang 2021, Sci Adv); the nanovesicle",
      "half-life is that of tPA-loaded PEGylated liposomes (Kim 2009). The paper does not",
      "state the body weight used to convert the mg/kg regimens."
    )
  )

  ini({
    # ---- Plasma reaction kinetics: Supporting Information Table B.1 (printed in s units;
    # converted to 1/min in model())
    kcat_plg <- fixed(0.3); label("Catalytic rate constant of tPA-mediated plasminogen activation in plasma (1/s)") # Table B.1 kcat,PLG = 0.3 s-1; Eq A12
    km_plg <- fixed(28.03); label("Michaelis constant of tPA-mediated plasminogen activation in plasma (uM)") # Table B.1 KM,PLG = 28.03 uM; Eq A12
    kon_ap <- fixed(10); label("Forward rate constant of plasmin binding to alpha2-antiplasmin (1/(uM*s))") # Table B.1 kAP,f = 10 uM-1 s-1; Eq A13
    koff_ap <- fixed(0.0021); label("Reverse rate constant of the plasmin-antiplasmin complex (1/s)") # Table B.1 kAP,r = 0.0021 s-1; Eq A13
    kcat_ap <- fixed(0.004); label("Rate constant of plasmin inactivation within the plasmin-antiplasmin complex (1/s)") # Table B.1 kcat,AP = 0.004 s-1; Eq A13
    kcat_fbg <- fixed(250); label("Catalytic rate constant of plasmin-mediated fibrinogen degradation in plasma (1/s)") # Table B.1 kcat,FBG = 250 s-1; Eq A14
    km_fbg <- fixed(55); label("Michaelis constant of plasmin-mediated fibrinogen degradation in plasma (uM)") # Table B.1 KM,FBG = 55 uM; Eq A14
    k_mg <- fixed(0.35); label("Second-order rate constant of plasmin inactivation by alpha2-macroglobulin (1/(uM*s))") # Table B.1 kMG = 0.35 uM-1 s-1; Eq A15
    k_pai <- fixed(37); label("Second-order rate constant of tPA inactivation by PAI-1 (1/(uM*s))") # Table B.1 kPAI = 37 uM-1 s-1; Eq A16
    kleak <- fixed(2.946e-9); label("Rate constant of passive tPA leakage from nanovesicles (1/s)") # Table B.1 Kleak = 2.946e-9 s-1; Eq A26
    vrel <- fixed(3570); label("Molecules of tPA encapsulated per nanovesicle (unitless)") # Table B.1 vrel = 3,570

    # ---- Baseline (initial) plasma concentrations: Table B.3
    bl_tpa <- fixed(0.05e-3); label("Baseline plasma tPA concentration (uM)") # Table B.3 CtPA,0 = 0.05e-3 uM
    bl_plg <- fixed(2.0); label("Baseline plasma plasminogen concentration (uM)") # Table B.3 CPLG,0 = 2.0 uM
    bl_pls <- fixed(0); label("Baseline plasma plasmin concentration (uM)") # Table B.3 CPLS,0 = 0 uM
    bl_ap <- fixed(1); label("Baseline plasma alpha2-antiplasmin concentration (uM)") # Table B.3 CAP,0 = 1 uM
    bl_fbg <- fixed(8); label("Baseline plasma fibrinogen concentration (uM)") # Table B.3 CFBG,0 = 8 uM
    bl_mg <- fixed(3); label("Baseline plasma alpha2-macroglobulin concentration (uM)") # Table B.3 CMG,0 = 3 uM
    bl_pai <- fixed(5.23e-4); label("Baseline plasma PAI-1 concentration (uM)") # Table B.3 CPAI,0 = 5.23e-4 uM

    # ---- Elimination half-lives: Table B.3 (converted to min in model(); kel = ln2 / t1/2, Eq A30)
    thalf_tpa <- fixed(4); label("Half-life of free tPA (min)") # Table B.3 t1/2,tPA = 4 min
    thalf_np <- fixed(132.61); label("Half-life of tPA-loaded and empty nanovesicles (min)") # Table B.3 t1/2,NV = 132.61 min; main text: NV and NVemp share the clearance rate
    thalf_plg <- fixed(2.2); label("Half-life of plasminogen (day)") # Table B.3 t1/2,PLG = 2.2 day
    thalf_pls <- fixed(0.1); label("Half-life of plasmin (s)") # Table B.3 t1/2,PLS = 0.1 s
    thalf_ap <- fixed(2.64); label("Half-life of alpha2-antiplasmin (day)") # Table B.3 t1/2,AP = 2.64 day
    thalf_fbg <- fixed(4.14); label("Half-life of fibrinogen (day)") # Table B.3 t1/2,FBG = 4.14 day
    thalf_mg <- fixed(3); label("Half-life of alpha2-macroglobulin (min)") # Table B.3 t1/2,MG = 3 min
    thalf_pai <- fixed(1.5); label("Half-life of PAI-1 (h)") # Table B.3 t1/2,PAI = 1.5 hr
    kel_pls_ap <- fixed(0); label("First-order elimination rate constant of the plasmin-antiplasmin complex; half-life not reported (1/min)") # Eq 2 lists AP-PLS but Table B.3 gives no half-life; see vignette

    # ---- Volume and molecular weight: Table B.3
    lvc <- fixed(log(3.9)); label("Plasma volume (L)") # Table B.3 Vc = 3.9 L
    mw_tpa <- fixed(59.04); label("Molecular weight of tPA (mg/umol)") # Table B.3 Mw,tPA = 59.04 mg/umol
  })
  model({
    vc <- exp(lvc)

    # Rate constants converted to the model time unit (min)
    kcat_plg_m <- kcat_plg * 60
    kon_ap_m <- kon_ap * 60
    koff_ap_m <- koff_ap * 60
    kcat_ap_m <- kcat_ap * 60
    kcat_fbg_m <- kcat_fbg * 60
    k_mg_m <- k_mg * 60
    k_pai_m <- k_pai * 60
    kleak_m <- kleak * 60

    # First-order elimination (Eq A30: kel = ln2 / t1/2), in 1/min
    kel_tpa <- log(2) / thalf_tpa
    kel_np <- log(2) / thalf_np
    kel_plg <- log(2) / (thalf_plg * 1440)
    kel_pls <- log(2) / (thalf_pls / 60)
    kel_ap <- log(2) / (thalf_ap * 1440)
    kel_fbg <- log(2) / (thalf_fbg * 1440)
    kel_mg <- log(2) / thalf_mg
    kel_pai <- log(2) / (thalf_pai * 60)

    # Molar concentrations (uM). central holds free tPA (mg); central_np holds tPA-NV as
    # mg of encapsulated tPA, and Mw,NV = vrel * Mw,tPA (Table B.3) gives the NV molarity.
    Cc <- central / (vc * mw_tpa)
    Cc_np <- central_np / (vc * mw_tpa * vrel)

    # Plasma reaction rates (uM/min), Supporting Information Eq A12-A16 and A26
    r_plg <- kcat_plg_m * Cc * plasminogen / (km_plg + plasminogen) # A12: tPA + PLG -> tPA + PLS
    r_ap1 <- kon_ap_m * plasmin * antiplasmin - koff_ap_m * plasmin_antiplasmin # A13: PLS + AP <-> PLS-AP
    r_ap2 <- kcat_ap_m * plasmin_antiplasmin # A13: PLS-AP -> inactive
    r_fbg <- kcat_fbg_m * plasmin * fibrinogen / (km_fbg + fibrinogen) # A14: PLS + FBG -> PLS + FDP
    r_mg <- k_mg_m * plasmin * macroglobulin # A15: PLS + MG -> inactive
    r_pai <- k_pai_m * Cc * pai1 # A16: tPA + PAI -> inactive
    r_leak <- kleak_m * (vrel * Cc_np - Cc) # A26: NV -> vrel tPA + NVemp

    # Initial conditions (Eq 16): baseline concentrations; no nanovesicles before dosing
    central(0) <- bl_tpa * vc * mw_tpa
    plasminogen(0) <- bl_plg
    plasmin(0) <- bl_pls
    antiplasmin(0) <- bl_ap
    fibrinogen(0) <- bl_fbg
    macroglobulin(0) <- bl_mg
    pai1(0) <- bl_pai

    # Eq 1 (free tPA) and Eq 3-4 (tPA-NV, empty NV), written in mass units for the two
    # dosed states (concentration rates x Vc x Mw). Generation S_i = kel_i * C_i,0 (Eq A31).
    d/dt(central) <- -kel_tpa * central + (kel_tpa * bl_tpa - r_pai + vrel * r_leak) * vc * mw_tpa
    d/dt(central_np) <- -kel_np * central_np - r_leak * vc * mw_tpa * vrel
    d/dt(nv_empty) <- -kel_np * nv_empty + r_leak

    # Eq 2 for the fibrinolytic proteins
    d/dt(plasminogen) <- kel_plg * (bl_plg - plasminogen) - r_plg
    d/dt(plasmin) <- kel_pls * (bl_pls - plasmin) + r_plg - r_ap1 - r_mg
    d/dt(antiplasmin) <- kel_ap * (bl_ap - antiplasmin) - r_ap1
    d/dt(plasmin_antiplasmin) <- -kel_pls_ap * plasmin_antiplasmin + r_ap1 - r_ap2
    d/dt(fibrinogen) <- kel_fbg * (bl_fbg - fibrinogen) - r_fbg
    d/dt(macroglobulin) <- kel_mg * (bl_mg - macroglobulin) - r_mg
    d/dt(pai1) <- kel_pai * (bl_pai - pai1) - r_pai
  })
}
