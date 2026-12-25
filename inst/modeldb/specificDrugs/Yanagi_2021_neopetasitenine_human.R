Yanagi_2021_neopetasitenine_human <- function() {
  description <- paste(
    "PBPK (simplified, four-compartment: gut / liver / kidney / systemic",
    "circulation). Human extrapolation. Neopetasitenine (acetylfukinotoxin), a",
    "pyrrolizidine alkaloid from the edible plant Petasites japonicus, and its",
    "deacetylated carcinogenic metabolite petasitenine (fukinotoxin), after oral",
    "dosing in a virtual 70 kg adult. This is the forward-dosimetry human model of",
    "the Yamazaki-group simplified physiologically based pharmacokinetic framework",
    "(Kamiya et al. 2020, 2021; Miura et al. 2021): each compound moves through a",
    "gut (chemical-receptor) depot, a liver, a kidney and a central (systemic",
    "circulation) blood compartment, with hepatic elimination by a well-stirred",
    "intrinsic clearance and renal elimination. The human ka, systemic-circulation",
    "volume and hepatic intrinsic clearance were obtained by allometric scale-up",
    "from the fitted rat values (no interspecies factors); physiological volumes",
    "and flows are human values; blood:plasma, unbound-fraction and tissue:plasma",
    "partition constants are assumed the same as in the rat. Neopetasitenine is",
    "deacetylated in the liver to petasitenine with a metabolic ratio of 0.1 on",
    "the parent hepatic intrinsic clearance. States are amounts; the plasma",
    "concentration the paper plots is the blood concentration divided by the",
    "blood:plasma ratio. The model is deterministic (no between-subject",
    "variability and no residual-error model were reported), so propSd is a",
    "placeholder. The companion rat model it is scaled from is",
    "Yanagi_2021_neopetasitenine_rat."
  )
  reference <- paste(
    "Yanagi M, Kamiya Y, Murayama N, Banju K, Shimizu M, Yamazaki H.",
    "Metabolic profiles for the pyrrolizidine alkaloid neopetasitenine and its",
    "metabolite petasitenine in humans extrapolated from rat in vivo and in",
    "vitro data sets using a simplified physiologically based pharmacokinetic",
    "model. J Toxicol Sci. 2021;46(9):391-399. doi:10.2131/jts.46.391.",
    "The differential-equation system is transcribed from the Materials and",
    "Methods (p. 394); human parameters are the Table 2 human column.",
    sep = " "
  )
  vignette <- "Yanagi_2021_neopetasitenine"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- c("depot", "depot_peta")

  # No covariates: the model is a single typical 70 kg human physiology.
  covariateData <- list()

  # Compartment vocabulary. `depot`, `liver`, `kidney` and `central` are
  # canonical (inst/references/compartment-names.md). The metabolite
  # (petasitenine) carries a `_peta` suffix on each; petasitenine is a
  # paper-specific natural-product metabolite rather than a registered
  # drug-class metabolite suffix, so the four metabolite states are declared
  # here. `depot` / `depot_peta` are the gut (chemical-receptor) compartments
  # into which neopetasitenine / petasitenine are orally dosed.
  paper_specific_compartments <- c(
    "depot_peta",
    "liver_peta",
    "central_peta",
    "kidney_peta"
  )
  paper_specific_parameters <- c("fup_peta")

  compartmentData <- list(
    depot = list(analyte = "neopetasitenine", units = "ug", specimen = "administration site", verified = TRUE),
    liver = list(analyte = "neopetasitenine", units = "ug", specimen = "tissue", verified = TRUE),
    central = list(analyte = "neopetasitenine", units = "ug", specimen = "whole blood", verified = TRUE),
    kidney = list(analyte = "neopetasitenine", units = "ug", specimen = "tissue", verified = TRUE),
    depot_peta = list(analyte = "petasitenine", units = "ug", specimen = "administration site", verified = TRUE),
    liver_peta = list(analyte = "petasitenine", units = "ug", specimen = "tissue", verified = TRUE),
    central_peta = list(analyte = "petasitenine", units = "ug", specimen = "whole blood", verified = TRUE),
    kidney_peta = list(analyte = "petasitenine", units = "ug", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    weight_median = "70 kg",
    disease_state = "virtual (forward-dosimetry simulation)",
    dose_range = paste(
      "3.0 mg/kg/day x4 days, 1.3 mg/kg/day x14 days, or 0.015 mg/kg/day",
      "x90 days neopetasitenine (toxicity-case exposures)"
    ),
    notes = paste(
      "No human subjects: human plasma and hepatic concentrations were simulated",
      "for a 70 kg adult. The three daily oral regimens are taken from reported",
      "pyrrolizidine-alkaloid toxicity cases (EFSA 2011): a lethal 3 mg/kg/day",
      "for 4 days, a hepatic veno-occlusive-disease 0.8-1.7 mg/kg/day for 2 weeks",
      "(modelled at 1.3 mg/kg/day), and the lowest long-term-toxicity dose of",
      "15 ug/kg/day for months (modelled over 90 days)."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Human structural parameters -- neopetasitenine (parent), Table 2
    # human column. Obtained by allometric scale-up from the fitted rat
    # values, so they are held fixed here (no human data were fitted).
    # -----------------------------------------------------------------
    lka <- fixed(log(4.25))
    label("Neopetasitenine absorption rate constant (1/h)") # Table 2, PBPK human: ka 4.25 /h (= rat 5.72 x 0.744)
    lvc <- fixed(log(116))
    label("Neopetasitenine systemic-circulation volume V1 (L)") # Table 2, PBPK human: V1 116 L
    lclint <- fixed(log(200))
    label("Neopetasitenine hepatic intrinsic clearance (L/h)") # Table 2, PBPK human: CLh,int 200 L/h

    # -----------------------------------------------------------------
    # Human structural parameters -- petasitenine (metabolite), Table 2
    # human column. The human metabolite ka is not tabulated; it is the
    # rat value scaled by the same 0.744 factor used for the parent.
    # -----------------------------------------------------------------
    lka_peta <- fixed(log(4.97))
    label("Petasitenine absorption rate constant (1/h)") # not tabulated; rat petasitenine ka 6.68 x 0.744 = 4.97 /h
    lvc_peta <- fixed(log(141))
    label("Petasitenine systemic-circulation volume V1 (L)") # Table 2, PBPK human: V1_metabolite 141 L
    lclint_hepatic_peta <- fixed(log(17.7))
    label("Petasitenine hepatic intrinsic clearance (L/h)") # Table 2, PBPK human: CLh,int_metabolite 17.7 L/h

    # -----------------------------------------------------------------
    # Fraction of parent hepatic intrinsic clearance forming petasitenine.
    # -----------------------------------------------------------------
    fm <- fixed(0.1)
    label("Metabolic ratio to petasitenine of neopetasitenine CLh,int (fraction)") # Results p. 394: 'metabolic ratio to petasitenine was 0.1 for the hepatic intrinsic clearance for rats and humans'

    # -----------------------------------------------------------------
    # Fixed physiological inputs (human). Qh = Qr: the text reports a
    # single blood-flow value for '(Qh and Qr) in humans', so the hepatic
    # and renal flows are set equal.
    # -----------------------------------------------------------------
    q_liver <- fixed(96.6)
    label("Hepatic blood flow (L/h)") # Methods p. 394: hepatic and renal blood flow in humans 96.6 L/h
    q_kidney <- fixed(96.6)
    label("Renal blood flow (L/h)") # Methods p. 394: hepatic and renal blood flow in humans 96.6 L/h
    v_liver <- fixed(1.5)
    label("Liver volume (L)") # Methods p. 394: human hepatic volume 1.5 L
    v_kidney <- fixed(0.28)
    label("Kidney volume (L)") # Methods p. 394: human renal volume 0.28 L
    fafg <- fixed(0.559)
    label("Fraction absorbed x intestinal availability Fa.Fg (fraction)") # Table 2, PBPK: Fa.Fg 0.559

    # -----------------------------------------------------------------
    # Fixed renal clearances (Table 2 human column; scaled from rat by
    # body-weight^(2/3)).
    # -----------------------------------------------------------------
    cl_renal <- fixed(2.35)
    label("Neopetasitenine renal clearance (L/h)") # Table 2, PBPK human: CLr_substrate 2.35 L/h
    cl_renal_peta <- fixed(2.78)
    label("Petasitenine renal clearance (L/h)") # Table 2, PBPK human: CLr_metabolite 2.78 L/h

    # -----------------------------------------------------------------
    # Fixed physicochemical partition inputs (Table 1); assumed the same
    # for human as for rat (Results p. 394). The kidney:plasma ratio is
    # not tabulated and is set equal to the liver:plasma ratio -- the
    # kidney is flow-limited here, so this ratio has a negligible effect
    # on the plasma profile (shown in the vignette).
    # -----------------------------------------------------------------
    bpr <- fixed(0.754)
    label("Neopetasitenine blood:plasma concentration ratio (unitless)") # Table 1: blood-plasma ratio 0.754
    fup <- fixed(0.860)
    label("Neopetasitenine plasma unbound fraction (fraction)") # Table 1: plasma unbound fraction 0.860
    lkp_liver <- fixed(log(0.765))
    label("Neopetasitenine liver:plasma concentration ratio (unitless)") # Table 1: liver-plasma ratio 0.765
    lkp_kidney <- fixed(log(0.765))
    label("Neopetasitenine kidney:plasma concentration ratio; assumed equal to liver (unitless)") # not tabulated; set equal to the liver:plasma ratio 0.765
    bpr_peta <- fixed(0.826)
    label("Petasitenine blood:plasma concentration ratio (unitless)") # Table 1: blood-plasma ratio 0.826
    fup_peta <- fixed(0.752)
    label("Petasitenine plasma unbound fraction (fraction)") # Table 1: plasma unbound fraction 0.752
    lkp_liver_peta <- fixed(log(0.674))
    label("Petasitenine liver:plasma concentration ratio (unitless)") # Table 1: liver-plasma ratio 0.674
    lkp_kidney_peta <- fixed(log(0.674))
    label("Petasitenine kidney:plasma concentration ratio; assumed equal to liver (unitless)") # not tabulated; set equal to the liver:plasma ratio 0.674

    # -----------------------------------------------------------------
    # Residual error. The paper reports a deterministic forward-dosimetry
    # simulation with no residual-error model, so these are placeholders
    # held constant to keep the model simulable; see the vignette Errata.
    # -----------------------------------------------------------------
    propSd <- fixed(0.1)
    label("Neopetasitenine proportional residual error (fraction)") # not reported; placeholder
    propSd_Cc_peta <- fixed(0.1)
    label("Petasitenine proportional residual error (fraction)") # not reported; placeholder
  })

  model({
    # Typical-value structural parameters.
    ka <- exp(lka)
    vc <- exp(lvc)
    clint <- exp(lclint)
    ka_peta <- exp(lka_peta)
    vc_peta <- exp(lvc_peta)
    clint_hepatic_peta <- exp(lclint_hepatic_peta)
    kp_liver <- exp(lkp_liver)
    kp_kidney <- exp(lkp_kidney)
    kp_liver_peta <- exp(lkp_liver_peta)
    kp_kidney_peta <- exp(lkp_kidney_peta)

    # Compartment concentrations (amount / volume). The liver and kidney
    # volumes are the physical organ volumes, shared by parent and
    # metabolite; only the systemic-circulation volume differs.
    ch <- liver / v_liver
    cb <- central / vc
    cr <- kidney / v_kidney
    chm <- liver_peta / v_liver
    cbm <- central_peta / vc_peta
    crm <- kidney_peta / v_kidney

    # Neopetasitenine (parent): gut -> liver -> systemic circulation,
    # with a kidney compartment. Hepatic elimination is a well-stirred
    # intrinsic clearance on the unbound liver concentration.
    d/dt(depot) <- -ka * depot
    d/dt(liver) <- ka * depot - q_liver * ch * bpr / kp_liver -
      clint * (ch / kp_liver) * fup + q_liver * cb
    d/dt(central) <- -(q_liver + q_kidney) * cb + q_liver * ch * bpr / kp_liver +
      q_kidney * cr * bpr / kp_kidney
    d/dt(kidney) <- q_kidney * cb - q_kidney * cr * bpr / kp_kidney -
      cl_renal * (cr / kp_kidney) * fup

    # Petasitenine (metabolite): formed in the liver from the parent at
    # fm * CLh,int, plus its own oral depot for the direct-dosing case.
    d/dt(depot_peta) <- -ka_peta * depot_peta
    d/dt(liver_peta) <- ka_peta * depot_peta +
      fm * clint * (ch / kp_liver) * fup +
      q_liver * cbm - q_liver * chm * bpr_peta / kp_liver_peta -
      clint_hepatic_peta * (chm / kp_liver_peta) * fup_peta
    d/dt(central_peta) <- -(q_liver + q_kidney) * cbm + q_liver * chm * bpr_peta / kp_liver_peta +
      q_kidney * crm * bpr_peta / kp_kidney_peta
    d/dt(kidney_peta) <- q_kidney * cbm - q_kidney * crm * bpr_peta / kp_kidney_peta -
      cl_renal_peta * (crm / kp_kidney_peta) * fup_peta

    # Only the bioavailable fraction Fa.Fg of an oral dose reaches the gut.
    f(depot) <- fafg
    f(depot_peta) <- fafg

    # Observations: plasma concentration = blood concentration / blood:plasma ratio.
    Cc <- cb / bpr
    Cc_peta <- cbm / bpr_peta
    Cc ~ prop(propSd)
    Cc_peta ~ prop(propSd_Cc_peta)
  })
}
