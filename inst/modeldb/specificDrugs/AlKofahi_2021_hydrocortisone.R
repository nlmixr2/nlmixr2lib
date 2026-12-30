AlKofahi_2021_hydrocortisone <- function() {
  description <- "Integrated PK-PD model of oral hydrocortisone, endogenous cortisol, 17-hydroxyprogesterone (17OHP) and androstenedione in children with congenital adrenal hyperplasia (CAH): exogenous hydrocortisone follows a one-compartment model with a four-stage Erlang transit absorption and allometric weight scaling; an asymmetric dual-cosine circadian ACTH rhythm (brought forward from untreated-CAH literature) drives the zero-order production of endogenous cortisol and of the 17OHP and androstenedione precursor pools, with each production additionally suppressed by exogenous cortisol through its own sigmoid Imax function; the CAH subtype (salt-wasting vs simple-virilizing) scales each production rate. The three observations are total cortisol, 17OHP and androstenedione."
  reference <- paste(
    "Al-Kofahi M, Ahmed MA, Jaber MM, Tran TN, Willis BA, Zimmerman CL, Gonzalez-Bolanos MT, Brundage RC, Sarafoglou K.",
    "An integrated PK-PD model for cortisol and the 17-hydroxyprogesterone and androstenedione biomarkers in children with congenital adrenal hyperplasia.",
    "Br J Clin Pharmacol. 2021;87(3):1098-1110. doi:10.1111/bcp.14470.",
    sep = " "
  )
  vignette <- "AlKofahi_2021_hydrocortisone"
  units <- list(time = "h", dosing = "mg", concentration = "ug/dL")

  # Endogenous cortisol amount pool (mg), kept apart from exogenous
  # hydrocortisone in `central` as in the authors' NONMEM code (A(6)), and the
  # two precursor pools that drive the 17OHP and androstenedione responses
  # (A(7) in the 17OHP and D4A control streams). The response states `ohp17`
  # and `androstenedione` are canonical outputs, so not listed here.
  paper_specific_compartments <- c(
    "cortisol_endogenous",
    "ohp17_precursor",
    "androstenedione_precursor"
  )

  # First-order rate constant for production of each biomarker response from
  # its precursor (K_pre); specific to this paper's precursor-dependent
  # indirect-response mechanism.
  paper_specific_parameters <- c("lkpre_ohp17", "lkpre_androstenedione", "tcirc_min")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with reference 70 kg: exponent 0.75 on CL/F and on each zero-order production rate, 1 on V/F (Table 2 'CL/F (WT/70)0.75', 'V/F (WT/70)1.0', 'RINMCORT (WT/70)0.75'; control streams '(WT/70)**0.75' and '(WT/70)'). Cohort median 29 kg, range 10.8-80.6 kg (Table 1).",
      source_name = "WT"
    ),
    DIS_CAH_SALT_WASTING = list(
      description = "Salt-wasting CAH subtype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = salt-wasting congenital adrenal hyperplasia; 0 = simple-virilizing CAH. Selects the salt-wasting vs simple-virilizing zero-order production scale for cortisol, 17OHP and androstenedione (control streams 'IF(DX.EQ.2) TVCORT_RIN = THETA(5)...' with DX==1 the salt-wasting default, and 'IF(DX.EQ.1) TVOHP_Rin = THETA(1)' / 'IF(DX.EQ.2) TVOHP_Rin = THETA(2)'). 40 of 50 subjects were salt-wasting (Table 1).",
      source_name = "DX (== 1)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cortisol", units = "mg", specimen = "serum", verified = TRUE),
    cortisol_endogenous = list(analyte = "cortisol", units = "mg", specimen = "serum", verified = FALSE),
    ohp17_precursor = list(
      analyte = "17-hydroxyprogesterone precursor",
      units = "ng/dL",
      specimen = "serum",
      verified = FALSE
    ),
    ohp17 = list(analyte = "17-hydroxyprogesterone", units = "ng/dL", specimen = "serum", verified = TRUE),
    androstenedione_precursor = list(
      analyte = "androstenedione precursor",
      units = "ng/dL",
      specimen = "serum",
      verified = FALSE
    ),
    androstenedione = list(analyte = "androstenedione", units = "ng/dL", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 50L,
    n_studies = 1L,
    age_range = "1.47-18.2 years (median 7)",
    weight_range = "10.8-80.6 kg (median 29)",
    sex_female_pct = 46,
    disease_state = "Classic congenital adrenal hyperplasia (40 salt-wasting, 10 simple-virilizing) on oral hydrocortisone maintenance therapy.",
    dose_range = "Usual morning oral hydrocortisone dose taken at 08:00, median 6.25 mg (range 1.25-12.5).",
    regions = "USA (University of Minnesota)",
    n_observations = "592 cortisol samples (50 subjects), 545 17OHP samples (46 subjects), 438 androstenedione samples (38 subjects)",
    notes = "Al-Kofahi 2021 Table 1 and Results. Blood sampled over 6 h after the 08:00 dose (predose, 15/30/45/60/75 min, 1.5/2/2.5/3/4/6 h). 4 subjects with persistently undetectable 17OHP and androstenedione were excluded from both PD analyses; a further 8 with undetectable androstenedione were excluded from that analysis. Cortisol, 17OHP and androstenedione were fitted sequentially: the individual cortisol PK/PD fit drove the 17OHP and androstenedione precursor-dependent indirect-response models. 7 of 39 pre-pubertal patients had puberty suppressed with histrelin."
  )

  ini({
    # ---- Exogenous hydrocortisone PK (Table 2 final estimates; reference 70 kg) ----
    lcl <- log(22.9); label("Apparent clearance of cortisol at 70 kg (L/h)") # Table 2 'CL/F (L h-1)' = 22.9 (WT/70)^0.75
    lvc <- log(41.1); label("Apparent volume of distribution at 70 kg (L)") # Table 2 'V/F (L)' = 41.1 (WT/70)^1.0
    lktr <- log(10.4); label("Transit (Erlang absorption) rate constant (1/h)") # Table 2 'KATR (h-1)' = 10.4
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on CL/F (unitless)") # Table 2 '(WT/70)0.75' on CL/F
    cov_wt_vc <- fixed(1); label("Allometric exponent of weight on V/F (unitless)") # Table 2 '(WT/70)1.0' on V/F
    cov_wt_kin <- fixed(0.75); label("Allometric exponent of weight on each zero-order production rate (unitless)") # Table 2/3/4 '(WT/70)0.75' on RINM

    # ---- Endogenous cortisol (Table 2) ----
    lkin <- log(0.336); label("Endogenous cortisol production rate, simple-virilizing CAH, at 70 kg (mg/h)") # Table 2 RINMCORT 'Simple-virilizing group' = 0.336 (WT/70)^0.75
    lkin_salt_wasting <- log(0.066); label("Endogenous cortisol production rate, salt-wasting CAH, at 70 kg (mg/h)") # Table 2 RINMCORT 'Salt-wasting group' = 0.066 (WT/70)^0.75
    lic50 <- log(1.36); label("Exogenous cortisol concentration giving half-maximal suppression of endogenous cortisol production (ug/dL)") # Table 2 'IC50 (ug dL-1)' = 1.36
    hill <- fixed(3); label("Hill coefficient of the exogenous cortisol suppression of cortisol production (unitless)") # Table 2 'gamma' = 3 (fixed)

    # ---- Asymmetric dual-cosine circadian ACTH rhythm (ACTH_mean fixed to 1 and
    #      cancels on normalisation; brought forward from untreated-CAH literature) ----
    kin_circ_famp <- fixed(0.46); label("Fractional amplitude of the circadian ACTH rhythm (unitless)") # Results 'ACTH_AMP at 46% of the mesor'; control stream 'ACTH_AMP=0.46'
    tcirc_min <- fixed(14.9); label("Time of minimum ACTH production relative to the 08:00 dose (h)") # control stream 'TMIN_ACTH = 14.9' (minimum at 22:55)
    tacro <- fixed(23.1); label("Time of maximum ACTH production relative to the 08:00 dose (h)") # control stream 'TMAX_ACTH = 23.1' (maximum at 07:05)

    # ---- 17OHP indirect response (Table 3) ----
    lkin_ohp17 <- log(5020); label("17OHP precursor production rate, simple-virilizing CAH, at 70 kg (ng/dL/h)") # Table 3 RINM17OHP 'Simple virilizing group' = 5020 (WT/70)^0.75
    lkin_ohp17_salt_wasting <- log(3780); label("17OHP precursor production rate, salt-wasting CAH, at 70 kg (ng/dL/h)") # Table 3 RINM17OHP 'Salt-wasting group' = 3780 (WT/70)^0.75
    lkout_ohp17 <- log(0.88); label("17OHP elimination rate constant (1/h)") # Table 3 'k out17OHP (h-1)' = 0.88
    lkpre_ohp17 <- log(0.71); label("17OHP precursor-to-response rate constant (1/h)") # Table 3 'k pre17OHP (h-1)' = 0.71
    lic50_ohp17 <- log(0.45); label("Exogenous cortisol concentration giving half-maximal suppression of 17OHP production (ug/dL)") # Table 3 'IC50 (ug dL-1)' = 0.45
    hill_ohp17 <- 1.22; label("Hill coefficient of the exogenous cortisol suppression of 17OHP production (unitless)") # Table 3 'gamma' = 1.22

    # ---- Androstenedione indirect response (Table 4) ----
    lkin_androstenedione <- log(118); label("Androstenedione precursor production rate, simple-virilizing CAH, at 70 kg (ng/dL/h)") # Table 4 RINMD4A 'Simple-virilizing group' = 118 (WT/70)^0.75
    lkin_androstenedione_salt_wasting <- log(97.6); label("Androstenedione precursor production rate, salt-wasting CAH, at 70 kg (ng/dL/h)") # Table 4 RINMD4A 'Salt-wasting group' = 97.6 (WT/70)^0.75
    lkout_androstenedione <- log(0.54); label("Androstenedione elimination rate constant (1/h)") # Table 4 'K outD4A (h-1)' = 0.54
    lkpre_androstenedione <- log(0.74); label("Androstenedione precursor-to-response rate constant (1/h)") # Table 4 'k preD4A (h-1)' = 0.74
    lic50_androstenedione <- log(0.75); label("Exogenous cortisol concentration giving half-maximal suppression of androstenedione production (ug/dL)") # Table 4 'IC50 (ug dL-1)' = 0.75
    hill_androstenedione <- fixed(1); label("Hill coefficient of the exogenous cortisol suppression of androstenedione production (unitless)") # Table 4 'gamma' = 1 (fixed)

    # ---- IIV (omega^2 = log((CV/100)^2 + 1), the convention of Tables 2-4) ----
    etalcl ~ 0.078108 # Table 2 'CL/F' BSV CV 28.5%
    etalvc ~ 0.040781 # Table 2 'V/F' BSV CV 20.4%
    etalktr ~ 0.151198 # Table 2 'KATR' BSV CV 40.4%
    etalkin ~ 0.897943 # Table 2 'RINMCORT' BSV CV 120.6% (one eta shared by the two CAH-subtype scales)
    etalkin_ohp17 ~ 1.170398 # Table 3 'RINM17OHP' BSV CV 149.1%
    etalkout_ohp17 ~ 0.048539 # Table 3 'K out17OHP' BSV CV 22.3%
    etalic50_ohp17 ~ 1.410543 # Table 3 'IC50' BSV CV 176%
    etalkin_androstenedione ~ 0.778155 # Table 4 'RINMD4A' BSV CV 108.5%
    etalkout_androstenedione ~ 0.052432 # Table 4 'K outD4A' BSV CV 23.2%
    etalic50_androstenedione ~ 0.895098 # Table 4 'IC50' BSV CV 120.3%

    # ---- Residual error ----
    propSd <- 0.192; label("Proportional residual error on total cortisol (fraction)") # Table 2 'Proportional, CCV%' = 19.2
    propSd_ohp17 <- 0.239; label("Proportional residual error on 17OHP (fraction)") # Table 3 'Proportional, CCV%' = 23.9
    addSd_ohp17 <- fixed(sqrt(0.0001)); label("Additive residual error on 17OHP (ng/dL)") # Table 3 / control stream $SIGMA 'Additive error' = 0.0001 FIX (variance)
    propSd_androstenedione <- 0.175; label("Proportional residual error on androstenedione (fraction)") # Table 4 'Proportional, CCV% and SD' = 17.5
  })

  model({
    # ---- Exogenous hydrocortisone PK ----
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ktr <- exp(lktr + etalktr)
    kel <- cl / vc

    # ---- Zero-order production scales (salt-wasting vs simple-virilizing) ----
    kin_cort <- exp(lkin * (1 - DIS_CAH_SALT_WASTING) + lkin_salt_wasting * DIS_CAH_SALT_WASTING + etalkin) * (WT / 70)^cov_wt_kin
    kin_ohp17 <- exp(lkin_ohp17 * (1 - DIS_CAH_SALT_WASTING) + lkin_ohp17_salt_wasting * DIS_CAH_SALT_WASTING + etalkin_ohp17) * (WT / 70)^cov_wt_kin
    kin_andro <- exp(lkin_androstenedione * (1 - DIS_CAH_SALT_WASTING) + lkin_androstenedione_salt_wasting * DIS_CAH_SALT_WASTING + etalkin_androstenedione) * (WT / 70)^cov_wt_kin

    kout_ohp17 <- exp(lkout_ohp17 + etalkout_ohp17)
    kpre_ohp17 <- exp(lkpre_ohp17)
    ic50 <- exp(lic50)
    ic50_ohp17 <- exp(lic50_ohp17 + etalic50_ohp17)
    kout_andro <- exp(lkout_androstenedione + etalkout_androstenedione)
    kpre_andro <- exp(lkpre_androstenedione)
    ic50_andro <- exp(lic50_androstenedione + etalic50_androstenedione)

    # ---- Asymmetric dual-cosine circadian ACTH rhythm, normalised to its max.
    # t is hours since the 08:00 morning dose; tx folds it to a 24-h clock. The
    # rhythm falls from the morning peak (tacro) to the night-time trough
    # (tcirc_min) and back, with different periods on the two limbs (control
    # stream $DES 'Dual Cosine Function'). ACTH_mean = 1 cancels on normalising.
    tx <- t - 24 * floor(t / 24)
    denom_ac <- tcirc_min - tacro + 24
    denom_b <- tacro - tcirc_min
    if (tx <= tcirc_min) {
      acth_circ <- 1 + kin_circ_famp * cos(pi * (tx + 24 - tacro) / denom_ac)
    } else if (tx < tacro) {
      acth_circ <- 1 + kin_circ_famp * cos(pi * (tx - 2 * tcirc_min + tacro) / denom_b)
    } else {
      acth_circ <- 1 + kin_circ_famp * cos(pi * (tx - tacro) / denom_ac)
    }
    acth_circ <- max(acth_circ, 0)
    nacth <- acth_circ / (1 + kin_circ_famp)

    # ---- Exogenous cortisol concentration (mg / L x 100 = ug/dL; control stream
    # 'S2 = V/100') and the sigmoid Imax suppression of each production ----
    cexo <- 100 * central / vc
    cexo_pos <- max(cexo, 1e-8)
    supp_cort <- cexo_pos^hill / (cexo_pos^hill + ic50^hill)
    supp_ohp17 <- cexo_pos^hill_ohp17 / (cexo_pos^hill_ohp17 + ic50_ohp17^hill_ohp17)
    supp_andro <- cexo_pos^hill_androstenedione / (cexo_pos^hill_androstenedione + ic50_andro^hill_androstenedione)

    inhacth_cort <- nacth * (1 - supp_cort)
    inhacth_ohp17 <- nacth * (1 - supp_ohp17)
    inhacth_andro <- nacth * (1 - supp_andro)

    # ---- ODEs ----
    # Four-stage Erlang transit absorption into central (control stream $DES).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * (depot - transit1)
    d/dt(transit2) <- ktr * (transit1 - transit2)
    d/dt(transit3) <- ktr * (transit2 - transit3)
    d/dt(central) <- ktr * transit3 - kel * central
    d/dt(cortisol_endogenous) <- kin_cort * inhacth_cort - kel * cortisol_endogenous
    # Precursor-dependent indirect-response models for the two biomarkers.
    d/dt(ohp17_precursor) <- kin_ohp17 - kpre_ohp17 * inhacth_ohp17 * ohp17_precursor
    d/dt(ohp17) <- kpre_ohp17 * inhacth_ohp17 * ohp17_precursor - kout_ohp17 * ohp17
    d/dt(androstenedione_precursor) <- kin_andro - kpre_andro * inhacth_andro * androstenedione_precursor
    d/dt(androstenedione) <- kpre_andro * inhacth_andro * androstenedione_precursor - kout_andro * androstenedione

    # ---- Observations ----
    # Total cortisol = exogenous + endogenous (both amounts converted to ug/dL).
    cendo <- 100 * cortisol_endogenous / vc
    Cc <- cexo + cendo
    Cc ~ prop(propSd)
    ohp17 ~ prop(propSd_ohp17) + add(addSd_ohp17)
    androstenedione ~ prop(propSd_androstenedione)
  })
}
