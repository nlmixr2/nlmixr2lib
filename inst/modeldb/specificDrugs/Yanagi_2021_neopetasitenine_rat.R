Yanagi_2021_neopetasitenine_rat <- function() {
  description <- paste(
    "PBPK (simplified, four-compartment: gut / liver / kidney / systemic",
    "circulation). Preclinical (rat). Neopetasitenine (acetylfukinotoxin), a",
    "pyrrolizidine alkaloid from the edible plant Petasites japonicus, and its",
    "deacetylated carcinogenic metabolite petasitenine (fukinotoxin), after a",
    "single oral dose in male Sprague-Dawley rats. This is the Yamazaki-group",
    "simplified physiologically based pharmacokinetic framework (Kamiya et al.",
    "2020, 2021; Miura et al. 2021): each compound moves through a gut",
    "(chemical-receptor) depot, a liver, a kidney and a central (systemic",
    "circulation) blood compartment, with hepatic elimination by a well-stirred",
    "intrinsic clearance, renal elimination, and tissue:plasma, blood:plasma and",
    "unbound-fraction partition constants predicted in silico. Neopetasitenine is",
    "deacetylated in the liver to petasitenine; the metabolic ratio to",
    "petasitenine of the parent hepatic intrinsic clearance is 0.1. States are",
    "amounts; the plasma concentration the paper plots is the blood concentration",
    "divided by the blood:plasma ratio. ka, the systemic-circulation volume and",
    "the hepatic intrinsic clearance were fitted to the rat plasma data (Table 2);",
    "all other inputs are fixed physiological or physicochemical values. The model",
    "is deterministic (no between-subject variability and no residual-error model",
    "were reported), so propSd is a placeholder. A companion human-extrapolation",
    "model is Yanagi_2021_neopetasitenine_human."
  )
  reference <- paste(
    "Yanagi M, Kamiya Y, Murayama N, Banju K, Shimizu M, Yamazaki H.",
    "Metabolic profiles for the pyrrolizidine alkaloid neopetasitenine and its",
    "metabolite petasitenine in humans extrapolated from rat in vivo and in",
    "vitro data sets using a simplified physiologically based pharmacokinetic",
    "model. J Toxicol Sci. 2021;46(9):391-399. doi:10.2131/jts.46.391.",
    "The differential-equation system is transcribed from the Materials and",
    "Methods (p. 394); parameters are Tables 1 and 2.",
    sep = " "
  )
  vignette <- "Yanagi_2021_neopetasitenine"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- c("depot", "depot_peta")

  # No covariates: the model is a single typical-rat physiology.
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
    species = "rat (Sprague-Dawley)",
    n_subjects = 3L,
    age_range = "7 weeks",
    sex_female_pct = 0,
    disease_state = "healthy",
    dose_range = "1.0 mg/kg neopetasitenine or petasitenine, single oral dose",
    notes = paste(
      "Three 7-week-old male Sprague-Dawley rats (Charles River, Tokyo).",
      "Blood sampled 0.083-8 h after single 1.0 mg/kg oral doses of",
      "neopetasitenine or petasitenine; neopetasitenine and petasitenine",
      "quantified by LC-MS/MS. The absolute doses and volumes are for a 0.25 kg",
      "rat, the reference body weight the authors used for the rat-to-human",
      "renal-clearance scaling (Methods, p. 394)."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Fitted parameters -- neopetasitenine (parent), Table 2 PBPK rat
    # column. Values are means +/- SD of the nonlinear-regression fit to
    # the rat plasma data (Table 2 footnote b).
    # -----------------------------------------------------------------
    lka <- log(5.72)
    label("Neopetasitenine absorption rate constant (1/h)") # Table 2, PBPK rat: ka 5.72 +/- 0.08 /h
    lvc <- log(0.413)
    label("Neopetasitenine systemic-circulation volume V1 (L)") # Table 2, PBPK rat: V1 0.413 +/- 0.024 L
    lclint <- log(1.33)
    label("Neopetasitenine hepatic intrinsic clearance (L/h)") # Table 2, PBPK rat: CLh,int 1.33 +/- 0.06 L/h

    # -----------------------------------------------------------------
    # Fitted parameters -- petasitenine (metabolite), Table 2 and text.
    # -----------------------------------------------------------------
    lka_peta <- log(6.68)
    label("Petasitenine absorption rate constant (1/h)") # Results p. 394: petasitenine rat PBPK ka 6.68 +/- 0.29 /h
    lvc_peta <- log(0.501)
    label("Petasitenine systemic-circulation volume V1 (L)") # Table 2, PBPK rat: V1_metabolite 0.501 +/- 0.028 L
    lclint_hepatic_peta <- log(0.118)
    label("Petasitenine hepatic intrinsic clearance (L/h)") # Table 2, PBPK rat: CLh,int_metabolite 0.118 +/- 0.011 L/h

    # -----------------------------------------------------------------
    # Fraction of parent hepatic intrinsic clearance forming petasitenine.
    # -----------------------------------------------------------------
    fm <- fixed(0.1)
    label("Metabolic ratio to petasitenine of neopetasitenine CLh,int (fraction)") # Results p. 394: 'metabolic ratio to petasitenine was 0.1 for the hepatic intrinsic clearance', consistent with the in vitro deacetylation rate 2.0 vs total 35 uL/min/mg microsomal protein

    # -----------------------------------------------------------------
    # Fixed physiological inputs (rat), Kamiya et al. 2020 as cited.
    # Qh = Qr: the text reports a single blood-flow value for '(Qh and
    # Qr) in rats', so the hepatic and renal flows are set equal.
    # -----------------------------------------------------------------
    q_liver <- fixed(0.853)
    label("Hepatic blood flow (L/h)") # Methods p. 394: hepatic and renal blood flow in rats 0.853 L/h
    q_kidney <- fixed(0.853)
    label("Renal blood flow (L/h)") # Methods p. 394: hepatic and renal blood flow in rats 0.853 L/h
    v_liver <- fixed(0.0085)
    label("Liver volume (L)") # Methods p. 394: rat hepatic volume 8.5 mL
    v_kidney <- fixed(0.0037)
    label("Kidney volume (L)") # Methods p. 394: rat renal volume 3.7 mL
    fafg <- fixed(0.559)
    label("Fraction absorbed x intestinal availability Fa.Fg (fraction)") # Table 2, PBPK: Fa.Fg 0.559

    # -----------------------------------------------------------------
    # Fixed renal clearances (derived; CLh:CLr set at 9:1 for the parent,
    # Table 2 tabulates both). Values are the Table 2 PBPK rat column.
    # -----------------------------------------------------------------
    cl_renal <- fixed(0.055)
    label("Neopetasitenine renal clearance (L/h)") # Table 2, PBPK rat: CLr_substrate 0.055 L/h
    cl_renal_peta <- fixed(0.065)
    label("Petasitenine renal clearance (L/h)") # Table 2, PBPK rat: CLr_metabolite 0.065 L/h

    # -----------------------------------------------------------------
    # Fixed physicochemical partition inputs (Table 1). Assumed the same
    # for rat and human (Results p. 394). The kidney:plasma ratio is not
    # tabulated; it is set equal to the liver:plasma ratio -- the kidney
    # is flow-limited here (renal clearance << renal blood flow), so this
    # ratio has a negligible effect on the plasma profile (shown in the
    # vignette).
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
    # fit with no residual-error model, so these are placeholders held
    # constant to keep the model simulable; see the vignette Errata.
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
