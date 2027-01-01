Hong_2013_glucose_insulin_MTT <- function() {
  description <- paste(
    "Integrated glucose-insulin population pharmacodynamic model for the",
    "meal tolerance test (MTT) in adults with type 2 diabetes mellitus",
    "(Hong 2013). Companion model to Hong_2013_glucose_insulin_HGC: shares",
    "the glucose-disposition and effect-compartment structure but replaces",
    "the intravenous glucose-clamp input with an oral-meal absorption arm",
    "and replaces the biphasic insulin-secretion equation with a",
    "power-function plus incretin Emax form. Glucose absorption from the",
    "meal is modelled as a continuous Savic 2007 analytical transit",
    "compartment chain (paper Eq 5, with its Stirling approximation of",
    "gamma(n + 1)) with non-integer n =",
    "0.781, mean transit time MTT = 62.5 min, and a 'bioavailability' BIO",
    "(0.252) multiplied by a dummy meal dose of 100 g of glucose. The",
    "incretin effect (insulin secretion triggered by oral glucose intake",
    "via GLP-1) is captured by an Emax function of the instantaneous",
    "absorption rate ABSG: Emax = 2.02, ABSG50 = 14.8 mg/min FIXED to the",
    "Jauslin 2007 literature value because Emax / ABSG50 were correlated.",
    "Insulin secretion has no first-phase pulse (in contrast to the HGC",
    "model); the second-phase response is a power function of",
    "(glucose_concentration / glucose_baseline) with exponent IPRG = 3.06,",
    "modulated by the incretin factor. The disposition parameters CLG, VG,",
    "CLI, VI, kIE are FIXED at the HGC point estimates per the paper's",
    "Results section, on the assumption that after accounting for the",
    "incretin effect the disposition parameters should not markedly differ",
    "between HGC and MTT. Palosuran 125 mg b.i.d. was the investigational",
    "drug and was found to have no clinically meaningful effect, so the",
    "published final estimates set the palosuran treatment effect to zero",
    "-- the structural model below is the drug-free glucose-insulin",
    "homeostasis model in DIS_DIAB under MTT conditions."
  )
  reference <- paste(
    "Hong Y, Dingemanse J, Sidharta P, Mager DE. Population pharmacodynamic",
    "modeling of hyperglycemic clamp and meal tolerance tests in patients with",
    "type 2 diabetes mellitus. AAPS J. 2013;15(4):1051-1063.",
    "doi:10.1208/s12248-013-9512-4. PMID 23904152; PMCID PMC3787242.",
    sep = " "
  )
  vignette <- "Hong_2013_glucose_insulin"

  units <- list(
    time = "min",
    dosing = "mg of glucose (dummy meal dose of 100000 mg = 100 g into the glucose compartment; absorbed via the Savic transit chain)",
    concentration = "mg/L for glucose (G / VG) and mU/L for insulin (I / VI); convert glucose to mg/dL via /10 and to mmol/L via /18.02"
  )
  dosing <- "glucose"

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. analyte/specimen proposed by a local model from the
  # model description; units derived from the units block. verified = FALSE
  # means NOT checked against the source paper.
  paper_specific_parameters <- c("labsg50", "lpow_glucose_insulin_secretion")

  compartmentData <- list(
    glucose = list(analyte = "Glucose", units = NA_character_, specimen = "blood cell", verified = FALSE),
    insulin = list(analyte = "Insulin", units = NA_character_, specimen = "blood cell", verified = FALSE),
    effect = list(analyte = "Effect", units = NA_character_, specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    FPG = list(
      description = "Baseline fasting plasma glucose concentration (GCss in the paper notation). Used to derive the constant endogenous glucose production rate GP at steady state and to set the reference glucose for the power-function second-phase insulin secretion (G/(VG*GCss))^IPRG. Time-fixed per subject.",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Default reference value 1300 mg/L (= 130 mg/dL, mid-range for the Hong 2013 DIS_DIAB cohort with fasting plasma glucose 110-180 mg/dL). Units: paper reports baseline glucose in mg/dL with range 110-180 mg/dL across the DIS_DIAB cohort; multiply by 10 to convert to the mg/L scale used internally by the ODEs.",
      source_name = "GCss"
    ),
    INS_BL = list(
      description = "Baseline fasting plasma insulin concentration (ICss in the paper notation). Used to derive the constant endogenous glucose production rate GP and the baseline insulin secretion ICss*CLI at steady state. Time-fixed per subject.",
      units = "mU/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Default reference value 13 mU/L (representative DIS_DIAB fasting insulin). Companion canonical to FPG. Units: paper internal units.",
      source_name = "ICss"
    ),
    OCC = list(
      description = "Occasion index for inter-occasion variability: 1-4 are the four meal-tolerance-test occasions (two crossover periods x palosuran / placebo).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Hong 2013 Table II reports IOV on CLG (65.7% CV) and VG (19.5% CV) across the four MTT occasions. Decomposed inside model() into the binary indicators oc1-oc4 that select the per-occasion eta slots, following the occasion-indicator expansion registered in data-raw/registers/parameters/ as `etaiov_<param>_<occ>`. The MTT IOV magnitudes exceed the HGC ones because they span four occasions and absorb intra-individual variability across the placebo / palosuran arms. Supply an integer 1-4 per record; a single-occasion simulation can set OCC = 1 throughout.",
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "40-65 years (mean 53.7, SD 7.3)",
    weight_range = NA_character_,
    sex_female_pct = 20,
    disease_state = "Type 2 diabetes mellitus (DIS_DIAB) managed by diet only. Fasting blood glucose 110-180 mg/dL; HbA1c 5.4-8.3% (mean 6.4%, SD 0.8%). Patients excluded if treated with an antidiabetic drug in the 2 months prior to screening or with severe diabetes complications.",
    dose_range = "Meal tolerance test: standardised breakfast approximately 618 kcal (65% carbohydrates, 17% proteins, 18% lipids) given after an overnight fast; modelled as a dummy oral dose of 100 g glucose into the gut absorbed via the Savic transit chain (n / MTT / BIO). Palosuran 125 mg b.i.d. (or placebo) was administered orally twice daily for 4 weeks and the MTT was performed 1 h after drug administration on day 28 of each treatment period; palosuran had no clinically meaningful effect and is set to zero in the published final model.",
    regions = "Germany (Ethikkommission der Aerztekammer Nordrhein, Germany).",
    notes = "Subject demographics from Hong 2013 Methods 'Patients and Study Design'. Two-way crossover design (palosuran vs placebo) with 4-week treatment periods and 4-week washout; MTT performed on day 28 and HGC on day 29 of each period. Published final estimates re-fit the MTT after fixing palosuran effect to zero; CLG / VG / CLI / VI / kIE are FIXED to the HGC point estimates from Table I. The MTT IOV table reflects intra-individual variability across the four MTT occasions (two periods x palosuran/placebo). ABSG50 was fixed to 14.8 mg/min (Jauslin 2007 lit value) because Emax / ABSG50 were correlated; sensitivity analysis fixing ABSG50 to 0.148 mg/min did not materially change estimates except for n (1.42 vs 0.781) and MTT (44.2 vs 62.5)."
  )

  ini({
    # ---------------------------------------------------------------------
    # MTT-specific structural parameters (Hong 2013 Table II Original-data
    # Estimate column). ABSG50 is fixed to the Jauslin 2007 literature
    # value because Emax / ABSG50 were correlated in the within-study fit.
    # ---------------------------------------------------------------------
    lntr          <- log(0.781)            ; label("Number of absorption transit compartments n; continuous (unitless)")           # Hong 2013 Table II: N = 0.781
    lmtt        <- log(62.5)             ; label("Mean transit time MTT (min)")                                                       # Hong 2013 Table II: Mean transit time = 62.5
    lfdepot        <- log(0.252)            ; label("Bioavailability factor BIO on the dummy 100 g meal-glucose dose (fraction)")        # Hong 2013 Table II: BIO = 0.252
    lcl_glucose_insulin_dependent_mtt   <- log(0.00425)          ; label("Insulin-dependent glucose clearance for MTT CLGI_MTT (L/min/(mU/L))")               # Hong 2013 Table II: CL_GI_MTT = 0.00425
    lemax       <- log(2.02)             ; label("Maximal incretin-driven insulin-secretion stimulation Emax (unitless)")             # Hong 2013 Table II: E_max = 2.02
    labsg50     <- fixed(log(14.8))      ; label("Glucose absorption rate giving 50 percent of maximal incretin effect ABSG50; Jauslin 2007 (mg/min)")  # Hong 2013 Table II: ABSG_50 = 14.8 (FIXED, footnote a)
    lpow_glucose_insulin_secretion       <- log(3.06)             ; label("Power coefficient on (G/(VG*GCss)) for second-phase insulin secretion IPRG (unitless)")  # Hong 2013 Table II: IPRG = 3.06

    # ---------------------------------------------------------------------
    # Disposition parameters fixed at HGC point estimates (paper Results:
    # "The population parameters including CLG, VG, CLI, VI, and kIE were
    # fixed to those estimated from the HGC model with the assumption
    # that these disposition parameters should not markedly differ
    # between HGC and MTT after the incretin effect had been taken into
    # account").
    # ---------------------------------------------------------------------
    lcl_glucose_insulin_independent        <- fixed(log(0.164))     ; label("Insulin-independent glucose clearance CLG; from HGC Table I (L/min)")        # Hong 2013 Table I (HGC) -> MTT FIXED
    lvc_glucose         <- fixed(log(23.7))      ; label("Glucose volume of distribution VG; from HGC Table I (L)")                    # Hong 2013 Table I (HGC) -> MTT FIXED
    lcl_insulin        <- fixed(log(1.54))      ; label("Insulin clearance CLI; from HGC Table I (L/min)")                            # Hong 2013 Table I (HGC) -> MTT FIXED
    lvc_insulin         <- fixed(log(6.09))      ; label("Insulin volume of distribution VI; from HGC Table I (L)")                    # Hong 2013 Table I (HGC) -> MTT FIXED
    lke0_insulin        <- fixed(log(0.00291))   ; label("Insulin effect-compartment equilibration rate kIE; from HGC Table I (1/min)") # Hong 2013 Table I (HGC) -> MTT FIXED

    # ---------------------------------------------------------------------
    # Inter-individual variability (Table II "Random effects model IIV"
    # column). IIV fixed to zero on n and ABSG50 per the paper.
    # Hong 2013 Eq. 11 prints "%CV(IIV) = sqrt(omega^2) * 100%;
    # %CV(IOV) = sqrt(phi^2) * 100%", so each variance is (CV / 100)^2,
    # written below as the squared CV.
    # ---------------------------------------------------------------------
    etalmtt      ~ 0.306^2    # MTT     IIV 30.6% CV -> var = 0.0936
    etalfdepot      ~ 0.415^2    # BIO     IIV 41.5% CV -> var = 0.172
    etalcl_glucose_insulin_dependent_mtt ~ 0.476^2    # CLGI_MTT IIV 47.6% CV -> var = 0.227
    etalemax     ~ 0.568^2    # Emax    IIV 56.8% CV -> var = 0.323
    etalpow_glucose_insulin_secretion     ~ 0.389^2    # IPRG    IIV 38.9% CV -> var = 0.151

    # ---------------------------------------------------------------------
    # Inter-occasion variability (Table II "IOV" column). Hong 2013 reports
    # IOV on CLG and VG across the four MTT occasions (two crossover periods
    # x palosuran / placebo). Encoded as the occasion-indicator expansion:
    # one eta slot per occasion, selected by the oc1-oc4 indicators built
    # from the OCC column in model(), per the convention registered in
    # data-raw/registers/parameters/ as `etaiov_<param>_<occ>`.
    # Occasions 2-4 are fixed() to the occasion-1 variance, which is what
    # NONMEM writes as $OMEGA BLOCK(1) SAME. The MTT IOV magnitudes exceed
    # the HGC ones because they span four occasions and absorb
    # intra-individual variability across the placebo / palosuran arms.
    # Eq. 11 gives the variance as (CV / 100)^2, as for the IIV block above.
    # ---------------------------------------------------------------------
    etaiov_cl_glucose_insulin_independent_1 ~ 0.657^2           # CLG IOV 65.7% CV -> var = 0.432
    etaiov_cl_glucose_insulin_independent_2 ~ fixed(0.657^2)    # SAME-equivalent: equal to the occasion-1 variance
    etaiov_cl_glucose_insulin_independent_3 ~ fixed(0.657^2)    # SAME-equivalent: equal to the occasion-1 variance
    etaiov_cl_glucose_insulin_independent_4 ~ fixed(0.657^2)    # SAME-equivalent: equal to the occasion-1 variance
    etaiov_vc_glucose_1  ~ 0.195^2           # VG  IOV 19.5% CV -> var = 0.0380
    etaiov_vc_glucose_2  ~ fixed(0.195^2)    # SAME-equivalent: equal to the occasion-1 variance
    etaiov_vc_glucose_3  ~ fixed(0.195^2)    # SAME-equivalent: equal to the occasion-1 variance
    etaiov_vc_glucose_4  ~ fixed(0.195^2)    # SAME-equivalent: equal to the occasion-1 variance

    # ---------------------------------------------------------------------
    # Residual error (Table II "Residual proportional error" column).
    # As with the HGC model, the error is additive on log-transformed
    # observations (lognormal residual).
    # ---------------------------------------------------------------------
    expSd_Gc <- 0.0702                ; label("Residual SD on the log scale, MTT glucose concentration (unitless)")  # Hong 2013 Table II: sigma_G_MTT = 7.02%
    expSd_Ic <- 0.302                 ; label("Residual SD on the log scale, MTT insulin concentration (unitless)")  # Hong 2013 Table II: sigma_I_MTT = 30.2%
  })

  model({
    # Individual structural parameters.
    nn        <- exp(lntr)
    mtt       <- exp(lmtt       + etalmtt)
    fdepot       <- exp(lfdepot       + etalfdepot)
    cl_glucose_insulin_dependent_mtt  <- exp(lcl_glucose_insulin_dependent_mtt  + etalcl_glucose_insulin_dependent_mtt)
    emax      <- exp(lemax      + etalemax)
    absg50    <- exp(labsg50)
    pow_glucose_insulin_secretion      <- exp(lpow_glucose_insulin_secretion      + etalpow_glucose_insulin_secretion)

    # Occasion indicators for the four-occasion IOV on CLG and VG (see the
    # ini() comment); mutually exclusive, so exactly one eta slot is active
    # per record.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl_glucose_insulin_independent <- oc1 * etaiov_cl_glucose_insulin_independent_1 + oc2 * etaiov_cl_glucose_insulin_independent_2 +
               oc3 * etaiov_cl_glucose_insulin_independent_3 + oc4 * etaiov_cl_glucose_insulin_independent_4
    iov_vc_glucose  <- oc1 * etaiov_vc_glucose_1  + oc2 * etaiov_vc_glucose_2 +
               oc3 * etaiov_vc_glucose_3  + oc4 * etaiov_vc_glucose_4

    # Disposition fixed-from-HGC, plus the per-occasion IOV on CLG and VG
    # reported in Table II.
    cl_glucose_insulin_independent       <- exp(lcl_glucose_insulin_independent + iov_cl_glucose_insulin_independent)
    vc_glucose        <- exp(lvc_glucose  + iov_vc_glucose)
    cl_insulin       <- exp(lcl_insulin)
    vc_insulin        <- exp(lvc_insulin)
    ke0_insulin       <- exp(lke0_insulin)

    # Per-subject baseline glucose (mg/L) and insulin (mU/L) from the
    # covariate columns FPG (= GCss) and INS_BL (= ICss).
    gcss <- FPG
    icss <- INS_BL

    # Endogenous glucose production (constant; see HGC companion for the
    # steady-state derivation). The MTT uses CLGI_MTT for the
    # insulin-dependent arm of the baseline balance because all
    # baseline-rate quantities in the MTT model use the MTT-specific
    # disposition assumption (CLGI_MTT replaces CLGI_HGC).
    gp <- gcss * (cl_glucose_insulin_independent + cl_glucose_insulin_dependent_mtt * icss)

    # Glucose absorption rate ABSG (mg/min), paper Eqs 5-6: the Savic 2007
    # analytical transit form, with ktr = (n + 1) / MTT and the meal amount
    # and time since the meal read from the dose into `glucose` (the dummy
    # 100 g = 100000 mg meal). f(glucose) = 0 below keeps that dose from
    # entering as a bolus, so ABSG is the only meal input. ABSG drives both
    # the glucose input (Eq 4) and the incretin effect (Eq 7), so it is
    # written out here rather than as rxode2's transit(), which reads the
    # dose only inside the d/dt() of the dosed compartment. Before the
    # first meal tad(glucose) is NA and ABSG is 0. A later meal replaces
    # the earlier one's absorption, as podo() and tad() describe the last
    # dose.
    #
    # The denominator sqrt(2*pi) * n^(n + 0.5) * exp(-n) is Stirling's
    # approximation of gamma(n + 1), as Eq 5 prints it and as the NONMEM
    # fit estimated BIO = 0.252 under it. At n = 0.781 it is 0.903 of the
    # exact gamma(1.781), so this ABSG absorbs 1/0.903 = 1.108 times the
    # BIO * 100000 mg that rxode2's transit() (exact lgamma) would.
    ktr   <- (nn + 1) / mtt
    tmeal <- tad(glucose)
    absg  <- 0
    if (!is.na(tmeal)) {
      absg <- ktr * podo(glucose) * fdepot * (ktr * tmeal)^nn /
        (sqrt(2 * pi) * nn^(nn + 0.5) * exp(-nn)) * exp(-ktr * tmeal)
    }

    # Insulin-secretion rate (paper Eq 6-7). Power function in
    # (glucose_concentration / GCss) for the second-phase response,
    # modulated by the Emax incretin factor in ABSG. Small epsilons
    # prevent zero divisions when glucose_concentration = 0 or
    # ABSG = 0 at t = 0.
    glucose_conc <- glucose / vc_glucose
    glu_ratio    <- glucose_conc / (gcss + 1e-12)
    incretin     <- 1 + emax * absg / (absg50 + absg + 1e-12)
    ir_base      <- icss * cl_insulin
    ir           <- ir_base * (glu_ratio^pow_glucose_insulin_secretion) * incretin

    # ODE system (paper Eqs 4 and 6, plus shared insulin-effect Eq 3).
    # Glucose dynamics: constant production, transit-absorbed input,
    # insulin-independent and insulin-dependent elimination. Insulin
    # dynamics: secretion (power x incretin) minus first-order
    # elimination. Effect compartment as in HGC.
    d/dt(glucose) <- gp + absg - (cl_glucose_insulin_independent / vc_glucose) * glucose - (cl_glucose_insulin_dependent_mtt / vc_glucose) * glucose * effect
    d/dt(insulin) <- ir - (cl_insulin / vc_insulin) * insulin
    d/dt(effect)  <- ke0_insulin * (insulin / vc_insulin - effect)

    # Initial conditions at steady state.
    glucose(0) <- gcss * vc_glucose
    insulin(0) <- icss * vc_insulin
    effect(0)  <- icss

    # Suppress the dose bolus on the glucose compartment so ABSG, read
    # from the dose amount and time, is the meal input. Downstream users
    # supply the meal dose via the dataset (e.g.,
    # et(amt = 100000, cmt = "glucose")).
    f(glucose) <- 0

    # Observation variables.
    Gc <- glucose_conc
    Ic <- insulin / vc_insulin

    Gc ~ lnorm(expSd_Gc)
    Ic ~ lnorm(expSd_Ic)
  })
}
