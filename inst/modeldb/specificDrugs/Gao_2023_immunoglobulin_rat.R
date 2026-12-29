Gao_2023_immunoglobulin_rat <- function() {
  description <- paste(
    "Preclinical (rat). Mechanistic FcRn endosomal-recycling model of",
    "exogenous human IgG (IVIG) given IV or SC and of endogenous rat IgG in",
    "lean and obese male Zucker rats. Human and rat IgG share a central",
    "compartment (volume proportional to total body weight) and an endosomal",
    "compartment (volume proportional to fat-free 'other' body weight) where",
    "they compete for a constant total FcRn pool with explicit association /",
    "dissociation kinetics. Endogenous IgG production matures with postnatal",
    "age (sigmoid), with an extra production term after jugular-vein surgery.",
    "Body composition enters as time-varying covariates: SC absorption scales",
    "with the fat-free fraction, endosomal recycling with the inverse fat",
    "fraction and lysosomal degradation with the fat fraction."
  )
  reference <- paste(
    "Gao X, Sheng YH, Yu S, Li J, Rosa R, Girgis S, Guo T, Brunetti L,",
    "Kagan L. Mechanisms of Obesity-Induced Changes in Pharmacokinetics of",
    "IgG in Rats. Pharm Res. 2023;40(5):1223-1238.",
    "doi:10.1007/s11095-023-03496-y"
  )
  vignette <- "Gao_2023_immunoglobulin_rat"
  units <- list(
    time = "day",
    dosing = "umol",
    concentration = "umol/L"
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight (TBW)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Gao 2023 described each rat's TBW with a logistic",
        "growth function (Eq. 11, fitted per animal in GraphPad Prism) and",
        "fed the fitted trajectory to NONMEM; supply the trajectory (or the",
        "measured weights) as a time-varying column. Central volume is",
        "proportional to WT (Eq. 13). Paper figures report grams; the",
        "volume coefficient is per kg."
      ),
      source_name = "TBW"
    ),
    FFM = list(
      description = "Fat-free mass ('other body weight', OBW = TBW - fat mass)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying. Gao 2023 'other body weight' (OBW), computed as total",
        "body weight minus the EchoMRI-measured fat mass and described per",
        "animal by a logistic growth function (Eq. 12). Fat mass is",
        "WT - FFM and fat fraction (WT - FFM) / WT. Endosomal volume is",
        "proportional to FFM (Eq. 14); the SC absorption rate scales with",
        "FFM / WT (Eq. 15), the recycling rate with WT / (WT - FFM) (Eq. 16)",
        "and lysosomal degradation with (WT - FFM) / WT (Eq. 17). FFM must be",
        "strictly below WT."
      ),
      source_name = "OBW"
    ),
    T_SURG_START = list(
      description = "Time of jugular-vein cannulation surgery on the model clock",
      units = "day",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed per animal, in days since 5 weeks of age (the model's time",
        "zero). The surgery switch ST of Gao 2023 Eq. 2 is derived as",
        "t >= T_SURG_START and switches on the additional endogenous IgG",
        "production stkin. Only animals in the IV groups were cannulated",
        "(about 3 days before dosing); set T_SURG_START beyond the simulation",
        "horizon for SC animals and for simulations without the",
        "surgery effect (Gao 2023 Figs. 8-9 omit it)."
      ),
      source_name = "ST"
    )
  )

  paper_specific_parameters <- c(
    "lk_recycling_fcrn",
    "lkup"
  )

  compartmentData <- list(
    depot = list(
      analyte = "human immunoglobulin G",
      units = "umol",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "human immunoglobulin G",
      units = "umol/L",
      specimen = "serum",
      verified = TRUE
    ),
    endosome = list(
      analyte = "human immunoglobulin G (unbound)",
      units = "umol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_fcrn = list(
      analyte = "human IgG - rat FcRn complex",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    ),
    central_igg = list(
      analyte = "endogenous rat immunoglobulin G",
      units = "umol/L",
      specimen = "serum",
      verified = TRUE
    ),
    endosome_igg = list(
      analyte = "endogenous rat immunoglobulin G (unbound)",
      units = "umol/L",
      specimen = "not applicable",
      verified = TRUE
    ),
    complex_fcrn_igg = list(
      analyte = "rat IgG - rat FcRn complex",
      units = "umol",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "rat (Zucker; obese ZUC-FA/FA and lean ZUC-LEAN control)",
    n_subjects = 24,
    n_studies = 1,
    age_range = "5 weeks (study start, model time zero) to about 30 weeks",
    weight_range = "about 130-800 g over the study; about 440 g (lean) and 720 g (obese) at dosing",
    sex_female_pct = 0,
    disease_state = "genetic obesity (ZUC-FA/FA) versus lean controls (ZUC-LEAN)",
    dose_range = "single 1 g/kg (of total body weight) human IgG (Privigen 10%) by IV infusion at 2 mL/h or SC injection at 23 (lean) or 24 (obese) weeks of age",
    regions = "United States (Rutgers University)",
    notes = paste(
      "Four groups of n = 5-7 (IV lean 5, IV obese 5, SC lean 4, SC obese 7 in",
      "Figure 5). Fat fraction at dosing 41 +/- 3.8% (obese) and",
      "7.2 +/- 1.56% (lean). Endogenous rat IgG sampled biweekly from 5 weeks",
      "of age; human IgG sampled up to 6 weeks after dosing. Body composition",
      "by EchoMRI. Lean rats were dosed on study day 126, obese on day 133."
    )
  )

  ini({
    # Volumes (Gao 2023 Table II; Eqs. 13-14)
    lvc <- log(2.7e-2)
    label("Central volume per kg of total body weight, A_Vp (L/kg)") # Table II: A_Vp = 2.7e-2 L/kg (RSE 0.2%)
    lv_endosome <- log(4.72e-3)
    label("Endosomal volume per kg of fat-free (other) body weight, A_Ve (L/kg)") # Table II: A_Ve = 4.72e-3 L/kg (RSE 12.4%)

    # SC absorption (Eqs. 1 and 15)
    lka <- log(3.31e-2)
    label("SC absorption rate coefficient, A_ka; ka = A_ka * FFM / WT (1/day)") # Table II: A_ka = 3.31e-2 1/day (RSE 13.1%)
    lkdeg <- log(2.64e-1)
    label("Degradation rate of human IgG at the SC absorption site, kdeg (1/day)") # Table II: kdeg = 2.64e-1 1/day (RSE 6.2%)

    # FcRn binding (Eqs. 5-10)
    lkd_igg <- log(4.75e-3)
    label("Rat IgG - rat FcRn equilibrium dissociation constant, KDr (umol/L)") # Table II: KDr = 4.75e-3 uM (RSE 1.4%)
    kd_ratio <- fixed(3.66)
    label("Ratio of the human IgG to the rat IgG FcRn dissociation constant, KDh / KDr (unitless)") # Methods: 'KD for human IgG assumed to be 3.66-fold higher than rat KD' (refs 31, 36)
    lkon <- fixed(log(2.29e-1))
    label("Human and rat IgG - rat FcRn association rate constant, kon,h = kon,r (L/umol/day)") # Table II: kon = 2.29e-1 1/(uM*day), fixed to previous runs
    lfcrn_total <- log(6.05e1)
    label("Total FcRn concentration in the endosomal compartment, Rtot (umol/L)") # Table II: Rtot = 6.05e1 uM (RSE 2.8%)

    # Endogenous rat IgG production (Eq. 2)
    lkin_pna0 <- fixed(log(1.79e-3))
    label("Endogenous IgG production rate at birth, kin,base (umol/day)") # Table II: kin,base = 1.79e-3 umol/day, fixed to previous runs
    lkin_matspan <- fixed(log(1.56e-2))
    label("Maturational increase of endogenous IgG production, kin,max (umol/day)") # Table II: kin,max = 1.56e-2 umol/day, fixed to previous runs (IIV estimated)
    lpna50 <- log(8.14e1)
    label("Postnatal age at half of the production maturation, T50 (day)") # Table II: T50 = 8.14e1 day (RSE 5.2%)
    hill <- fixed(5)
    label("Hill coefficient of the production maturation, gamma (unitless)") # Table II: gamma = 5, fixed to previous runs
    lkin_surg <- log(3.09e-2)
    label("Additional endogenous IgG production after jugular-vein surgery, stkin (umol/day)") # Table II: stkin = 3.09e-2 (RSE 13.2%; unit printed as uM/day, Eq. 2 adds it to kin)

    # Endosomal degradation, recycling and uptake (Eqs. 3-8, 16-17)
    lkdeg_endosome <- log(8.62e1)
    label("Lysosomal degradation rate coefficient of unbound IgG, A_kdeg2; kdeg2 = A_kdeg2 * (WT - FFM) / WT (1/day)") # Table II: A_kdeg2 = 8.62e1 1/day (RSE 8.5%)
    lk_recycling_fcrn <- log(6.81e-2)
    label("FcRn-IgG complex recycling rate coefficient, A_kret; kret = A_kret * WT / (WT - FFM) (1/day)") # Table II: A_kret = 6.81e-2 1/day (RSE 5%)
    lkup <- log(4.29e-1)
    label("Uptake rate constant of IgG from central into the endosome, kup (1/day)") # Table II: kup = 4.29e-1 1/day (RSE 13.1%)

    # Inter-individual variability (Table II IIV%, exponential; omega^2 = log(1 + CV^2))
    etalka ~ 0.1145 # Table II: IIV A_ka 34.8%
    etalkin_matspan ~ 0.2995 # Table II: IIV kin,max 59.1%
    etalpna50 ~ 0.0597 # Table II: IIV T50 24.8%
    etalkin_surg ~ 0.9214 # Table II: IIV stkin 123%
    etalkup ~ 0.2719 # Table II: IIV kup 55.9%

    # Residual error: Gao 2023 estimated ONE proportional EPS shared by human
    # and rat IgG; nlmixr2 needs one parameter per endpoint, so both carry it
    propSd <- 0.3209
    label("Proportional residual error, human IgG (fraction)") # Table II: EPS(1) = 1.03e-1 read as a variance; SD = sqrt(0.103)
    propSd_igg <- 0.3209
    label("Proportional residual error, endogenous rat IgG (fraction)") # Table II: same EPS(1) = 1.03e-1 (variance) as human IgG
  })
  model({
    # Postnatal age in days: model time zero is 5 weeks (35 days) of age
    pna <- t + 35

    # Body composition (time-varying covariates)
    fm <- WT - FFM
    vc <- exp(lvc) * WT
    v_endosome <- exp(lv_endosome) * FFM

    # Individual parameters
    ka <- exp(lka + etalka) * FFM / WT
    kdeg <- exp(lkdeg)
    kdeg_endosome <- exp(lkdeg_endosome) * fm / WT
    k_recycling_fcrn <- exp(lk_recycling_fcrn) * WT / fm
    kup <- exp(lkup + etalkup)
    kon <- exp(lkon)
    kd_igg <- exp(lkd_igg)
    kd <- kd_ratio * kd_igg
    koff_igg <- kd_igg * kon
    koff <- kd * kon
    fcrn_total <- exp(lfcrn_total)

    kin_pna0 <- exp(lkin_pna0)
    kin_matspan <- exp(lkin_matspan + etalkin_matspan)
    pna50 <- exp(lpna50 + etalpna50)
    kin_surg <- exp(lkin_surg + etalkin_surg)
    st <- 0
    if (t >= T_SURG_START) st <- 1
    kin <- kin_pna0 + kin_matspan * pna^hill / (pna^hill + pna50^hill) + st * kin_surg

    # Free FcRn amount in the endosome (umol)
    fcrn_unbound <- fcrn_total * v_endosome - complex_fcrn - complex_fcrn_igg

    # Equilibrium initial conditions of endogenous rat IgG (Eqs. 18-20, with
    # the endosomal concentration of Eq. 19 divided by the endosomal volume)
    kin0 <- kin_pna0 + kin_matspan * 35^hill / (35^hill + pna50^hill)
    endosome_igg0 <- kin0 / (kdeg_endosome * v_endosome)
    complex_fcrn_igg0 <- kon * kin0 * fcrn_total /
      (kdeg_endosome * (koff_igg + k_recycling_fcrn + kon * kin0 / (kdeg_endosome * v_endosome)))
    central_igg0 <- (kin0 + k_recycling_fcrn * complex_fcrn_igg0) / (vc * kup)
    central_igg(0) <- central_igg0
    endosome_igg(0) <- endosome_igg0
    complex_fcrn_igg(0) <- complex_fcrn_igg0

    # Human IgG: SC absorption site (amount), central and endosomal
    # concentrations, FcRn-bound amount (Eqs. 1, 3, 5, 7)
    d/dt(depot) <- -ka * depot - kdeg * depot
    d/dt(central) <- ka * depot / vc - kup * central + k_recycling_fcrn * complex_fcrn / vc
    d/dt(endosome) <- kup * central * vc / v_endosome - kdeg_endosome * endosome -
      kon * endosome * fcrn_unbound / v_endosome + koff * complex_fcrn / v_endosome
    d/dt(complex_fcrn) <- kon * endosome * fcrn_unbound - (koff + k_recycling_fcrn) * complex_fcrn

    # Endogenous rat IgG (Eqs. 4, 6, 8)
    d/dt(central_igg) <- kin / vc - kup * central_igg + k_recycling_fcrn * complex_fcrn_igg / vc
    d/dt(endosome_igg) <- kup * central_igg * vc / v_endosome - kdeg_endosome * endosome_igg -
      kon * endosome_igg * fcrn_unbound / v_endosome + koff_igg * complex_fcrn_igg / v_endosome
    d/dt(complex_fcrn_igg) <- kon * endosome_igg * fcrn_unbound - (koff_igg + k_recycling_fcrn) * complex_fcrn_igg

    # central holds a concentration: an IV dose in umol enters as umol / vc
    f(central) <- 1 / vc

    Cc <- central
    Cc_igg <- central_igg
    Cc ~ prop(propSd)
    Cc_igg ~ prop(propSd_igg)
  })
}
