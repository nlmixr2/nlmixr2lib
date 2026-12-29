Adachi_2021_loxoprofen_pbpk <- function() {
  description <- paste(
    "PBPK (simplified whole-body; gut + liver + kidney + lumped systemic",
    "circulation, perfusion-rate-limited). Loxoprofen, a propionic-acid NSAID",
    "and prodrug, and its reduced trans-alcohol active metabolite in a human",
    "adult after a single oral dose. Absorption is first-order from the gut into",
    "the liver (first pass); hepatic disposition is governed by the hepatic",
    "intrinsic clearance acting on the unbound liver concentration, which also",
    "forms the trans-alcohol metabolite 1:1; the metabolite has its own",
    "liver + kidney + systemic submodel. Elimination is hepatic metabolism plus",
    "a small renal clearance for each species. Structural parameters ka, the",
    "systemic volume V1 and the hepatic intrinsic clearance CLh,int were fitted",
    "to literature mean plasma profiles after a 60 mg therapeutic dose",
    "(24 healthy volunteers); tissue:plasma ratios, blood:plasma ratios and",
    "unbound fractions were derived from in silico logP / fu,p tools and held",
    "fixed. The model carries no between-subject variability or residual-error",
    "model (deterministic fixed-effects fit). The authors applied it to a single",
    "self-administered 6000 mg overdose case; the absorption phase was",
    "reproduced but the terminal half-life in the overdose ran several-fold",
    "longer than the model predicted, indicating dose non-linearity in",
    "elimination over the 100-fold dose range."
  )
  reference <- paste(
    "Adachi K, Sugitani Y, Unita R, Yoshida K, Beppu S, Terashima M, Fujii M,",
    "Shimizu M, Yamazaki H. Pharmacokinetics of loxoprofen in a",
    "self-administered overdose in a Japanese patient admitted to hospital.",
    "J Pharm Health Care Sci. 2021;7:37. doi:10.1186/s40780-021-00216-9.",
    "PMID 34488903."
  )
  vignette <- "Adachi_2021_loxoprofen"
  # Units.
  # Doses enter in mg of loxoprofen; organ volumes are in L and clearances /
  # flows in L/h, so an amount / volume is in mg/L = ug/mL, the unit the paper
  # reports plasma concentrations in (Fig. 1, Table 2 in ng/mL). The observed
  # plasma concentration is the systemic BLOOD amount / V1 divided by the
  # blood:plasma ratio Rb (the systemic state holds a blood concentration; the
  # inter-organ fluxes carry Rb to convert the plasma-referenced tissue
  # concentrations C/Kp back to blood). Parent-to-metabolite conversion is 1:1
  # on the hepatic-intrinsic-clearance flux (molecular weights 246 vs 248 are
  # used only for the in silico Kp / Rb estimation, not in the ODEs).
  paper_specific_parameters <- c(
    "lclhint",
    "lclhint_m1",
    "fu_plasma",
    "kph",
    "clr",
    "fu_plasma_m1",
    "bpr_m1",
    "kph_m1",
    "kpr_m1",
    "clr_m1",
    "v_liver"
  )

  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # gut and kidney are non-canonical organ states; liver and central are
  # canonical. The trans-alcohol metabolite submodel uses the registered
  # positional metabolite-1 suffix _m1 (the paper names a single metabolite).
  paper_specific_compartments <- c(
    "gut",
    "kidney",
    "kidney_m1"
  )

  # The oral dose enters the gut compartment (Eq 1: X_g(0) = Fa*Fg*dose).
  dosing <- "gut"

  compartmentData <- list(
    gut = list(analyte = "loxoprofen", units = "mg", specimen = "tissue", verified = TRUE),
    liver = list(analyte = "loxoprofen", units = "mg", specimen = "tissue", verified = TRUE),
    central = list(analyte = "loxoprofen", units = "mg", specimen = "whole blood", verified = TRUE),
    kidney = list(analyte = "loxoprofen", units = "mg", specimen = "tissue", verified = TRUE),
    liver_m1 = list(
      analyte = "loxoprofen trans-alcohol metabolite",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central_m1 = list(
      analyte = "loxoprofen trans-alcohol metabolite",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    kidney_m1 = list(
      analyte = "loxoprofen trans-alcohol metabolite",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 24L,
    n_studies = 1L,
    age_range = NA_character_,
    sex_female_pct = 0,
    race_ethnicity = c(Asian = 100),
    disease_state = "Healthy volunteers (structural model fitted to literature mean plasma profiles after a 60 mg therapeutic oral dose). Applied to one 33-year-old man (body weight 55 kg) who took a single 6000 mg oral overdose.",
    dose_range = "60 mg single oral therapeutic dose (model development); 6000 mg single oral overdose (application case).",
    regions = "Japan",
    notes = paste(
      "Structural parameters were fitted by nonlinear regression to the reported",
      "mean plasma concentration-time profiles of loxoprofen and its reduced",
      "trans-alcohol metabolite in 24 healthy volunteers given 60 mg orally",
      "(Fig. 1A; literature references 4 and 14). The in silico-derived inputs",
      "(blood:plasma ratio, tissue:plasma ratio, unbound fraction) were held",
      "fixed. No between-subject variability or residual-error model was",
      "estimated. The overdose application used a 6000 mg oral dose; the",
      "absorption-phase concentrations at 4 h matched the model but the terminal",
      "elimination half-life (6-12 h) was several-fold longer than the normal",
      "1-2 h, indicating dose non-linearity in elimination not captured by this",
      "linear model (Discussion)."
    )
  )

  ini({
    # ---- Fitted structural parameters (Table 2; means +/- SD from nonlinear
    #      regression to the 60 mg literature profiles). Estimates, not fixed. ----
    lka <- log(6.17)
    label("Loxoprofen first-order gut absorption rate constant ka (1/h)") # Table 2 'Absorption rate constant, 1/h' = 6.17 +/- 0.27
    lvc <- log(4.67)
    label("Loxoprofen systemic (central/peripheral lumped) volume V1 (L)") # Table 2 'Volume of systemic circulation, L' = 4.67 +/- 0.17
    lclhint <- log(76.3)
    label("Loxoprofen hepatic intrinsic clearance CLh,int (L/h)") # Table 2 'Hepatic intrinsic clearance, L/h' = 76.3 +/- 0.3
    lvc_m1 <- log(11.4)
    label("trans-Alcohol metabolite systemic volume V1,m (L)") # Table 2 metabolite column 'Volume of systemic circulation, L' = 11.4 +/- 0.3
    lclhint_m1 <- log(215)
    label("trans-Alcohol metabolite hepatic intrinsic clearance CLh,int,m (L/h)") # Table 2 metabolite column 'Hepatic intrinsic clearance, L/h' = 215 +/- 1

    # ---- Fixed in silico-derived drug inputs (Table 2 'Model input parameters';
    #      estimated from logP and fu,p using in silico tools, held fixed). ----
    fafg <- fixed(1)
    label("Loxoprofen fraction absorbed x intestinal availability Fa*Fg (unitless)") # Table 2 'Fraction absorbed x intestinal availability' = 1
    fu_plasma <- fixed(0.0681)
    label("Loxoprofen plasma unbound fraction fu,p (unitless)") # Table 2 'Plasma unbound fraction' = 0.0681
    bpr <- fixed(0.799)
    label("Loxoprofen blood-to-plasma concentration ratio Rb (unitless)") # Table 2 'Blood-plasma concentration ratio' = 0.799
    kph <- fixed(1.15)
    label("Loxoprofen liver-to-plasma concentration ratio Kp,h (unitless)") # Table 2 'Liver-plasma concentration ratio' = 1.15
    # Kp,r (kidney-to-plasma) is not tabulated separately; the simplified model
    # estimates one in silico tissue:plasma ratio per compound, so the kidney
    # compartment reuses the reported liver value. See vignette Errata.
    kpr <- fixed(1.15)
    label("Loxoprofen kidney-to-plasma concentration ratio Kp,r; set equal to Kp,h (unitless)") # not tabulated; equals Table 2 'Liver-plasma concentration ratio' 1.15 (single in silico Kp)
    clr <- fixed(0.10)
    label("Loxoprofen renal clearance CLr (L/h)") # Table 2 'Renal clearance, L/h' = 0.10

    fu_plasma_m1 <- fixed(0.0559)
    label("trans-Alcohol metabolite plasma unbound fraction fu,p,m (unitless)") # Table 2 metabolite 'Plasma unbound fraction' = 0.0559
    bpr_m1 <- fixed(0.782)
    label("trans-Alcohol metabolite blood-to-plasma concentration ratio Rb,m (unitless)") # Table 2 metabolite 'Blood-plasma concentration ratio' = 0.782
    kph_m1 <- fixed(1.49)
    label("trans-Alcohol metabolite liver-to-plasma concentration ratio Kp,h,m (unitless)") # Table 2 metabolite 'Liver-plasma concentration ratio' = 1.49
    kpr_m1 <- fixed(1.49)
    label("trans-Alcohol metabolite kidney-to-plasma ratio Kp,r,m; set equal to Kp,h,m (unitless)") # not tabulated; equals Table 2 metabolite 'Liver-plasma concentration ratio' 1.49
    clr_m1 <- fixed(1.1)
    label("trans-Alcohol metabolite renal clearance CLr,m (L/h)") # Table 2 metabolite 'Renal clearance, L/h' = 1.1

    # ---- Fixed physiological constants (shared organ volumes and blood flows;
    #      the metabolite liver / kidney compartments reuse the same organ
    #      volumes). ----
    v_liver <- fixed(1.5)
    label("Liver volume Vh (L)") # Methods 'V h and V r are the liver (1.5 L) and kidney (0.28 L) volumes'
    vr <- fixed(0.28)
    label("Kidney volume Vr (L)") # Methods 'the liver (1.5 L) and kidney (0.28 L) volumes'
    q_hepatic <- fixed(96.6)
    label("Hepatic blood flow Qh (L/h)") # Methods 'Q h /Q r are the blood flow rates ... (96.6 L/h)'
    q_renal <- fixed(96.6)
    label("Renal blood flow Qr (L/h)") # Methods 'Q h /Q r are the blood flow rates ... (96.6 L/h)'

    # ---- Residual error: none reported (deterministic fit). Held at zero so the
    #      model simulates typical-value profiles; downstream users supply their
    #      own error model if fitting. ----
    propSd <- fixed(0)
    label("Proportional residual error on plasma loxoprofen; not reported (fraction)") # no residual-error model reported
    propSd_m1 <- fixed(0)
    label("Proportional residual error on plasma trans-alcohol metabolite; not reported (fraction)") # no residual-error model reported
  })

  model({
    # ---- Individual parameters ----
    ka <- exp(lka)
    vc <- exp(lvc)
    clhint <- exp(lclhint)
    vc_m1 <- exp(lvc_m1)
    clhint_m1 <- exp(lclhint_m1)

    # ---- Organ concentrations (state amounts / organ volumes) ----
    # Systemic states hold a BLOOD concentration; tissue states hold a tissue
    # concentration whose plasma-referenced value is C/Kp (Eqs 1-7 of Methods).
    Ch <- liver / v_liver # loxoprofen liver concentration
    Cb <- central / vc # loxoprofen systemic blood concentration
    Cr <- kidney / vr # loxoprofen kidney concentration
    Ch_m1 <- liver_m1 / v_liver # metabolite liver concentration
    Cb_m1 <- central_m1 / vc_m1 # metabolite systemic blood concentration
    Cr_m1 <- kidney_m1 / vr # metabolite kidney concentration

    # ---- Loxoprofen ODEs (Eqs 1-4) ----
    # Eq 1: first-order loss of gut amount; dose enters gut scaled by Fa*Fg.
    d/dt(gut) <- -ka * gut
    f(gut) <- fafg
    # Eq 2: liver gains absorption and arterial blood, loses venous outflow and
    # hepatic metabolism (on the unbound, plasma-referenced liver concentration).
    d/dt(liver) <- ka * gut - q_hepatic * Ch * bpr / kph - clhint * (Ch / kph) * fu_plasma + q_hepatic * Cb
    # Eq 3: systemic blood balance across liver and kidney.
    d/dt(central) <- -(q_hepatic + q_renal) * Cb + q_hepatic * Ch * bpr / kph + q_renal * Cr * bpr / kpr
    # Eq 4: kidney gains arterial blood, loses venous outflow and renal clearance.
    d/dt(kidney) <- q_renal * Cb - q_renal * Cr * bpr / kpr - clr * (Cr / kpr) * fu_plasma

    # ---- trans-Alcohol metabolite ODEs (Eqs 5-7) ----
    # Eq 5: metabolite liver; formed 1:1 from the loxoprofen hepatic-metabolism
    # flux and eliminated by the metabolite's own hepatic intrinsic clearance.
    d/dt(liver_m1) <- q_hepatic * Cb_m1 - q_hepatic * Ch_m1 * bpr_m1 / kph_m1 + clhint * (Ch / kph) * fu_plasma - clhint_m1 * (Ch_m1 / kph_m1) * fu_plasma_m1
    # Eq 6: metabolite systemic blood balance.
    d/dt(central_m1) <- -(q_hepatic + q_renal) * Cb_m1 + q_hepatic * Ch_m1 * bpr_m1 / kph_m1 + q_renal * Cr_m1 * bpr_m1 / kpr_m1
    # Eq 7: metabolite kidney.
    d/dt(kidney_m1) <- q_renal * Cb_m1 - q_renal * Cr_m1 * bpr_m1 / kpr_m1 - clr_m1 * (Cr_m1 / kpr_m1) * fu_plasma_m1

    # ---- Observations (plasma concentrations = blood concentration / Rb) ----
    Cc <- Cb / bpr # loxoprofen plasma concentration (ug/mL)
    Cc_m1 <- Cb_m1 / bpr_m1 # trans-alcohol metabolite plasma concentration (ug/mL)
    Cc ~ prop(propSd)
    Cc_m1 ~ prop(propSd_m1)
  })
}
Adachi_2021_loxoprofen_pbpk
