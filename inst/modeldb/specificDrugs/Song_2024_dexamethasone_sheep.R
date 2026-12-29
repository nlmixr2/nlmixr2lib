Song_2024_dexamethasone_sheep <- function() {
  description <- paste(
    "Preclinical (pregnant sheep). QSP/MBMA maternal-fetal PK/PD/endpoint",
    "model of antenatal dexamethasone (DEX) for fetal lung maturation,",
    "built on pooled published data. A two-compartment maternal disposition",
    "model (first-order i.m. absorption) is linked to a fetal compartment by",
    "placental passive-diffusion clearance (CLPD, both directions) plus P-gp",
    "active efflux (CLp-gp, fetal to maternal). Fetal DEX and endogenous",
    "cortisol (Cort) bind the glucocorticoid receptor (GR) competitively to",
    "form a steroid-receptor complex (SR); DEX also inhibits Cort synthesis",
    "with hypothalamic-pituitary-adrenal feedback. The change in SR above its",
    "endogenous level drives disaturated phosphatidylcholine (DSPC) through an",
    "indirect-response model, and printed regressions translate DSPC to the",
    "fetal lung volume endpoint V40. Deterministic: only pooled mean",
    "parameters were reported, so the model carries no IIV and no residual",
    "error. Time in hours, DEX in ng/mL, Cort in nmol/L, GR/SR in fmol/mg",
    "protein, DSPC in ug/d.",
    sep = " "
  )
  reference <- paste(
    "Song L, Song J, Wang Y, Wei Y, Zhao Y, Liu D (2024).",
    "Systematic Quantitative Analysis of Fetal Dexamethasone Exposure and",
    "Fetal Lung Maturation in Pregnant Animals: Model Informed Dexamethasone",
    "Precision Dose Study. ACS Pharmacol Transl Sci 7(6):1832-1844.",
    "doi:10.1021/acsptsci.3c00391. PMCID: PMC11184600.",
    "PK parameters from Table 1 (pregnant sheep column); PD/endpoint",
    "parameters from Table 2; structural equations from eqs 1-11;",
    "gestational-age and endpoint regressions from Figure 2A/2E/2G.",
    sep = " "
  )
  vignette <- "Song_2024_dexamethasone_lung_maturation"
  # maternal i.m. dexamethasone into depot; fetal i.v. dexamethasone into fetal.
  dosing <- c("depot", "fetal")
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list()

  compartmentData <- list(
    depot = list(
      analyte = "dexamethasone",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "dexamethasone",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexamethasone",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    fetal = list(
      analyte = "dexamethasone",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    cort = list(
      analyte = "endogenous cortisol under DEX administration",
      units = "nmol/L",
      specimen = "plasma",
      verified = TRUE
    ),
    dspc = list(
      analyte = "disaturated phosphatidylcholine in daily tracheal outflow",
      units = "ug/d",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "pregnant sheep",
    n_subjects = 8L,
    n_studies = 4L,
    disease_state = "antenatal corticosteroid therapy model for fetal lung maturation",
    ga_range = "gestational day 110-148 (fetal sheep)",
    dose_range = "12 mg single i.m. (maternal PK); 400 ug fetal i.v. (DSPC); 6 mg Q12h x4 or 0.25 mg/kg Q24h x2 i.m. (verification)",
    notes = paste(
      "Model-based meta-analysis of pooled published pregnant-sheep data",
      "(Table 4): maternal-fetal DEX PK from ref 22, physiologic Cort",
      "development from ref 41, GR abundance and KD_DEX from ref 42, tracheal",
      "DSPC from ref 23, lung DSPC and V40 from ref 27. Only mean values were",
      "available, so no between-subject variability could be estimated."
    )
  )

  # Paper-mechanistic states that do not map onto a canonical PK compartment
  # role: the fetal distribution compartment, the cortisol turnover state, and
  # the DSPC indirect-response state.
  paper_specific_compartments <- c("fetal", "cort", "dspc")
  paper_specific_parameters <- c(
    "cortbl",
    "dspcbl",
    "receptor_gr_total"
  )

  ini({
    # --- Maternal two-compartment DEX PK (Table 1, pregnant sheep column).
    #     CL/F, VC/F, VP/F, CLD/F reported as apparent (per bioavailable
    #     fraction) parameters; the model carries F implicitly, so a 12 mg
    #     i.m. dose is given into the depot with no explicit bioavailability.
    lka <- log(25.1)
    label("Absorption rate constant (1/h)") # Table 1 Ka = 25.1 /h (CV 3%)
    lcl <- log(41)
    label("Apparent clearance CL/F (L/h)") # Table 1 CL/F = 41 L/h (CV 10%)
    lvc <- log(1.01)
    label("Apparent central volume VC/F (L)") # Table 1 VC/F = 1.01 L (CV 13%)
    lvp <- log(119)
    label("Apparent peripheral volume VP/F (L)") # Table 1 VP/F = 119 L (CV 14%)
    lq <- log(276)
    label("Apparent maternal distribution clearance CLD/F (L/h)") # Table 1 CLD/F = 276 L/h (CV 8%)

    # --- Placental transfer (Table 1). CLPD fixed to the pregnant-sheep
    #     placental blood flow (perfusion-limited passive diffusion, ref 24);
    #     CLp-gp is the estimated P-gp active efflux (fetal -> maternal).
    cl_placenta_passive_diffusion <- fixed(23.9)
    label("Placental passive-diffusion clearance CLPD (L/h)") # Table 1 CLPD = 23.9 L/h FIX (placental blood flow, ref 24)
    cl_placenta_pgp <- 16.6
    label("Placental P-gp active-efflux clearance CLp-gp (L/h)") # Table 1 CLp-gp = 16.6 L/h (CV 3%)
    v_fetus <- 0.492
    label("Apparent fetal volume Vf/F (L)") # Table 1 Vf/F = 0.492 L (CV 20%)

    # --- Cort/DEX-GR binding and cortisol turnover (Table 2, eqs 5-7).
    receptor_gr_total <- fixed(627)
    label("Glucocorticoid receptor abundance per mg protein GR (fmol/mg)") # Table 2 GR = 627 fmol/mg protein FIX (ref 28)
    cortbl <- fixed(18.29)
    label("Baseline cortisol Cortbl (nmol/L)") # Table 2 Cortbl = 18.29 FIX at GD123 (ref 28); varies with gestational age via Figure 2A
    kd_cort <- fixed(1280)
    label("Cort-GR dissociation constant KD_Cort (nM)") # Table 2 KD_Cort = 1280 nM FIX (model fitted)
    kd_dex <- fixed(3.29)
    label("DEX-GR dissociation constant KD_DEX (nM)") # Table 2 KD_DEX = 3.29 nM FIX (ref 28)
    ic50_cort <- 0.0573
    label("DEX half-maximal inhibition of Cort synthesis IC50 (nM)") # Table 2 IC50Cort = 0.0573 nM (CV 91%)
    kout_cort <- 0.237
    label("Cort elimination rate constant Kout_Cort (1/h)") # Table 2 Kout_Cort = 0.237 /h (CV 31%)

    # --- SR-driven DSPC indirect-response model (Table 2, eqs 8-11).
    dspcbl <- fixed(125.25)
    label("Baseline tracheal DSPC daily outflow DSPCbl (ug/day)") # Table 2 DSPCbl = 125.25 ug/d FIX (ref 23)
    ec50_dspc <- fixed(3.32)
    label("Half-maximal effective delta-SR per mg protein EC50 (fmol/mg)") # Table 2 EC50DSPC = 3.32 fmol/mg protein FIX (model fitted)
    emax_dspc <- fixed(219)
    label("Maximal DSPC stimulation Emax (unitless)") # Table 2 EmaxDSPC = 219 FIX (model fitted)
    kout_dspc <- fixed(0.164)
    label("DSPC elimination rate constant Kout_DSPC (1/h)") # Table 2 KoutDSPC = 0.164 /h FIX (model fitted)
  })

  model({
    ka <- exp(lka)
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)

    # Maternal-fetal disposition (eqs 1-4). Passive diffusion (CLPD) moves DEX
    # both ways; P-gp (CLp-gp) adds efflux from the fetal compartment back to
    # maternal central, so fetal exposure sits below maternal.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot -
      (cl + q + cl_placenta_passive_diffusion) / vc * central +
      q / vp * peripheral1 +
      (cl_placenta_passive_diffusion + cl_placenta_pgp) / v_fetus * fetal
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(fetal) <- cl_placenta_passive_diffusion / vc * central - (cl_placenta_passive_diffusion + cl_placenta_pgp) / v_fetus * fetal

    Cc <- central / vc # maternal plasma DEX (ng/mL)
    Cf <- fetal / v_fetus # fetal DEX (ng/mL)
    # Fetal DEX in nM for the GR-binding equations (MW dexamethasone 392.46).
    CfnM <- Cf * 1000 / 392.46

    # Cort/DEX-GR competitive binding and Cort turnover with DEX inhibition of
    # synthesis (eqs 5-7): Kin_Cort = Cortbl * Kout_Cort so the undisturbed
    # steady state equals Cortbl.
    kin_cort <- cortbl * kout_cort
    d/dt(cort) <- kin_cort * (1 - CfnM / (CfnM + ic50_cort)) - kout_cort * cort
    cort(0) <- cortbl

    # Steroid-receptor complex (eq 5), its endogenous level (eq 8) and the
    # positive change that drives DSPC (eq 9, delta-SR floored at zero).
    sr <- (receptor_gr_total * CfnM / kd_dex + receptor_gr_total * cort / kd_cort) /
      (1 + CfnM / kd_dex + cort / kd_cort)
    sr0 <- receptor_gr_total * cortbl / (kd_cort + cortbl)
    dsr <- sr - sr0
    dsrp <- (dsr + abs(dsr)) / 2

    # DSPC indirect response (eqs 10-11): Kin_DSPC = Kout_DSPC * DSPCbl.
    kin_dspc <- kout_dspc * dspcbl
    d/dt(dspc) <- kin_dspc * (1 + emax_dspc * dsrp / (ec50_dspc + dsrp)) -
      kout_dspc * dspc
    dspc(0) <- dspcbl

    # Endpoint regressions: tracheal DSPC -> lung DSPC (inverse of Figure 2E,
    # y = 137.82 x - 48.555) -> fetal lung volume V40 (Figure 2G,
    # V40 = 0.7082 ln(DSPC_lung) + 0.1259).
    dspc_lung <- (dspc + 48.555) / 137.82
    v40 <- 0.7082 * log(dspc_lung) + 0.1259
  })
}
