Held_2019_cortisol_horse <- function() {
  description <- paste(
    "Preclinical (horse). Coupled PK/PD model of the dexamethasone-cortisol",
    "dexamethasone suppression test in horses (Held 2019 J Pharmacokinet",
    "Pharmacodyn). A two-compartment, weight-normalised (per-kg) disposition",
    "model for intravenous dexamethasone (Eq. 1) drives an indirect-response",
    "cortisol turnover model (Eqs. 2-4) whose zero-order synthesis rate",
    "oscillates with a 24-h circadian rhythm: kin(t) = kin * (1 + kin_circ_famp",
    "* cos(2*pi/24 * (t - tacro))). Dexamethasone inhibits cortisol synthesis",
    "through a sigmoidal Imax function of plasma dexamethasone concentration",
    "(Imax, IC50, Hill coefficient n). The cortisol state is initialised at the",
    "drug-free equilibrium oscillation (closed form of Eqs. 5-6, Cp = 0).",
    "Estimated in a Bayesian population framework (Stan / HMC) on six",
    "Standardbred horses; the packaged model uses the Table 1 / Table 2 median",
    "typical values with diagonal IIV. Time is in hours; dexamethasone dosing",
    "is specified per kg body weight (ug/kg) so no body-weight covariate is",
    "needed."
  )
  reference <- paste(
    "Held F, Ekstrand C, Cvijovic M, Gabrielsson J, Jirstrand M.",
    "Modelling of oscillatory cortisol response in horses using a Bayesian",
    "population approach for evaluation of dexamethasone suppression test",
    "protocols. J Pharmacokinet Pharmacodyn. 2019 Apr;46(2):75-90.",
    "doi:10.1007/s10928-018-09617-0."
  )
  vignette <- "Held_2019_cortisol_horse"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ng/L (plasma dexamethasone, observation Cc) and ug/L (plasma cortisol, observation cortisol)"
  )

  # cortisol is the endogenous turnover state (plasma cortisol concentration);
  # it is a paper-mechanistic biomarker state with no canonical compartment name.
  paper_specific_compartments <- c("cortisol")

  compartmentData <- list(
    central = list(
      analyte = "dexamethasone",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "dexamethasone",
      units = "ug/kg",
      specimen = "plasma",
      verified = TRUE
    ),
    cortisol = list(
      analyte = "cortisol",
      units = "ug/L",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "horse (Standardbred)",
    n_subjects = 6L,
    n_studies = 1L,
    age_range = "6-20 years",
    weight_range = "430-584 kg",
    sex_female_pct = 66.7,
    disease_state = "Healthy horses (model fit to healthy animals; intended for evaluation of the overnight dexamethasone suppression test used to diagnose pituitary pars intermedia dysfunction, PPID).",
    dose_range = "Dexamethasone 21-phosphate: IV bolus + 3 h constant-rate infusion at (bolus + infusion) 0.1 + 0.07, 1 + 0.7 and 10 + 7 ug/kg, plus a 0.9% saline control arm, in a 4-treatment 4-period randomised crossover.",
    regions = "Sweden (Swedish University of Agricultural Sciences, Uppsala)",
    notes = "Six Standardbred horses (four mares, two geldings). Total plasma dexamethasone and cortisol quantified by UHPLC-MS/MS; samples pre-dose and at 1, 2, 3, 4, 5, 6, 9, 12, 18, 24, 36 and 48 h, with a minimum 1-week wash-out between treatments. All structural parameters are weight-normalised (per kg), so the model is simulated per kg and no body-weight covariate is carried. See Held 2019 Materials and methods (Experimental setup)."
  )

  ini({
    # ---- Dexamethasone two-compartment disposition (Held 2019 Eq. 1; Table 1,
    # median typical values; all clearances and volumes are per kg body weight).
    lcl <- log(0.50)
    label("Dexamethasone plasma clearance (L/h/kg)") # Table 1: Cl = 0.50 (0.43, 0.56) L/h/kg
    lvc <- log(1.2)
    label("Dexamethasone central volume (L/kg)") # Table 1: Vc = 1.2 (0.74, 1.7) L/kg
    lq <- log(0.16)
    label("Dexamethasone inter-compartmental clearance (L/h/kg)") # Table 1: Cld = 0.16 (0.078, 0.33) L/h/kg
    lvp <- log(0.76)
    label("Dexamethasone peripheral volume (L/kg)") # Table 1: Vt = 0.76 (0.52, 1.0) L/kg

    # ---- Cortisol circadian turnover (Held 2019 Eqs. 2-4; Table 2, median
    # typical values). kin_circ_famp and tacro are the single-harmonic cosine
    # amplitude and acrophase on the synthesis rate kin.
    lkin <- log(15)
    label("Average cortisol zero-order synthesis rate kavg (ug/L/h)") # Table 2: kavg = 15 (11, 22) ug/L/h
    lkout <- log(0.34)
    label("Cortisol fractional turnover (elimination) rate kout (1/h)") # Table 2: kout = 0.34 (0.27, 0.46) 1/h
    kin_circ_famp <- 0.30
    label("Fractional amplitude alpha of the 24-h cosine rhythm on cortisol synthesis (unitless)") # Table 2: alpha = 0.30 (0.13, 0.58); modelled logit-normal
    # Acrophase. Table 2 reports t0 = -2.9 h (the clock-time offset at which the
    # synthesis rhythm peaks). It is stored here as its mathematically identical
    # 24-h-periodic positive equivalent 24 + (-2.9) = 21.1 h so the registered
    # log-scale acrophase convention (ltacro) applies; cos(w*(t - 21.1)) equals
    # cos(w*(t + 2.9)) for w = 2*pi/24. The individual scaled-logit IIV is
    # reconstructed on the (-12, 12 h) representation inside model().
    ltacro <- log(24 - 2.9)
    label("Acrophase of the cortisol synthesis rhythm (h)") # Table 2: t0 = -2.9 (-4.3, -1.3) h, stored as the 24-periodic equivalent 21.1 h
    logitimax <- logit(0.99)
    label("Maximum fractional inhibition Imax of cortisol synthesis by dexamethasone (unitless)") # Table 2: Imax = 0.99 (0.97, 1.0); modelled logit-normal
    lic50 <- log(37)
    label("Dexamethasone potency IC50 for cortisol-synthesis inhibition (ng/L)") # Table 2: IC50 = 37 (22, 56) ng/L
    hill <- 2.3
    label("Hill coefficient n of the dexamethasone inhibition function (unitless)") # Table 2: n = 2.3 (1.5, 3.4); modelled normal

    # ---- Inter-individual variability (diagonal). Variance = (reported IIV
    # std. dev.)^2 on each parameter's own estimation scale: log scale for the
    # log-normal parameters, logit scale for alpha and Imax, scaled-logit scale
    # for t0, natural scale for n. The paper's weak, inconclusive correlation
    # block (Table S3) is omitted; see the vignette Assumptions section.
    etalcl ~ 0.005041 # Table 1: IIV std. dev. Cl = 0.071; var = 0.071^2
    etalvc ~ 0.0225 # Table 1: IIV std. dev. Vc = 0.15; var = 0.15^2
    etalq ~ 0.16 # Table 1: IIV std. dev. Cld = 0.40; var = 0.40^2
    etalvp ~ 0.0196 # Table 1: IIV std. dev. Vt = 0.14; var = 0.14^2
    etalkin ~ 0.1296 # Table 2: IIV std. dev. kavg = 0.36; var = 0.36^2
    etakin_circ_famp ~ 1.21 # Table 2: IIV std. dev. alpha = 1.1; var = 1.1^2 (logit scale)
    etaltacro ~ 0.0144 # Table 2: IIV std. dev. t0 = 0.12; var = 0.12^2 (applied on the scaled-logit of (t0+12)/24, see model())
    etalkout ~ 0.04 # Table 2: IIV std. dev. kout = 0.20; var = 0.20^2
    etalogitimax ~ 0.1681 # Table 2: IIV std. dev. Imax = 0.41; var = 0.41^2 (logit scale)
    etalic50 ~ 0.3136 # Table 2: IIV std. dev. IC50 = 0.56; var = 0.56^2
    etahill ~ 0.1521 # Table 2: IIV std. dev. n = 0.39; var = 0.39^2 (natural scale)

    # ---- Residual error.
    # Dexamethasone: log-scale additive == exponential (Held 2019 Eq. 7).
    expSd <- 0.48
    label("Exponential residual SD on plasma dexamethasone Cc (unitless)") # Table S6: eps = 0.48
    # Cortisol: combined proportional + additive (Held 2019 Eq. 8).
    propSd_cortisol <- 0.31
    label("Proportional residual SD on plasma cortisol (fraction)") # Table S7: sigma_prop = 0.31
    addSd_cortisol <- 1.0
    label("Additive residual SD on plasma cortisol (ug/L)") # Table S7: sigma_add = 1.00 ug/L
  })

  model({
    # ---- Individual dexamethasone disposition parameters (per kg).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)

    # Two-compartment IV disposition, amount form of Held 2019 Eq. 1
    # (Vc dCp/dt = Inf - Cl*Cp + Cld*(Ct - Cp); Vt dCt/dt = Cld*(Cp - Ct)).
    d/dt(central) <- -(cl + q) / vc * central + q / vp * peripheral1
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1

    # Plasma dexamethasone concentration in ng/L (central is ug/kg, vc is L/kg;
    # 1000 converts ug/L to ng/L so it is on the same scale as IC50).
    Cc <- 1000 * central / vc

    # ---- Individual cortisol turnover parameters. alpha and t0 are
    # back-transformed from their estimation scales (logit and scaled logit);
    # Imax from logit; kin, kout, IC50 from log; n additively on the natural
    # scale.
    kin <- exp(lkin + etalkin)
    kout <- exp(lkout + etalkout)
    circ_famp <- expit(logit(kin_circ_famp) + etakin_circ_famp)
    # Acrophase: back to the (-12, 12 h) representation (t0base = -2.9 h at the
    # typical value), then apply the scaled-logit IIV of (t0+12)/24 (Held 2019
    # Eq. 10). t0 stays in (-12, 12) and enters the 24-h-periodic cosine.
    tacro <- exp(ltacro)
    t0base <- tacro - 24
    t0 <- 24 * expit(logit((t0base + 12) / 24) + etaltacro) - 12
    imax <- expit(logitimax + etalogitimax)
    ic50 <- exp(lic50 + etalic50)
    hilli <- hill + etahill

    # Oscillating synthesis rate and dexamethasone inhibition (Eqs. 3-4).
    kint <- kin * (1 + circ_famp * cos(2 * pi / 24 * (t - t0)))
    inhib <- 1 - imax * Cc^hilli / (ic50^hilli + Cc^hilli)

    d/dt(cortisol) <- kint * inhib - kout * cortisol

    # Drug-free equilibrium oscillation at t = 0 (closed form of Held 2019
    # Eqs. 5-6 / Appendix Eqs. 13-14 with Cp,eq = 0, so the inhibition factor
    # is 1). Written in the a/b/c trigonometric form to avoid an arctangent:
    #   Req(t) = a + b*cos(w*(t - t0)) + c*sin(w*(t - t0)), w = 2*pi/24
    #   a = kin/kout; b = kin*alpha*kout/(kout^2+w^2); c = kin*alpha*w/(kout^2+w^2)
    # so Req(0) = a + b*cos(w*t0) - c*sin(w*t0).
    w_circ <- 2 * pi / 24
    cort_a <- kin / kout
    cort_b <- kin * circ_famp * kout / (kout^2 + w_circ^2)
    cort_c <- kin * circ_famp * w_circ / (kout^2 + w_circ^2)
    cortisol(0) <- cort_a + cort_b * cos(w_circ * t0) - cort_c * sin(w_circ * t0)

    # ---- Observations.
    Cc ~ lnorm(expSd) # Held 2019 Eq. 7 (log-scale additive residual)
    cortisol ~ prop(propSd_cortisol) + add(addSd_cortisol) # Held 2019 Eq. 8
  })
}
