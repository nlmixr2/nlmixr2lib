Jaber_2021_hydrocortisone <- function() {
  description <- "One-compartment population PK model of oral hydrocortisone in patients with congenital adrenal hyperplasia (CAH) with a per-subject absorption shape assigned from the observed profile (first-order, four-stage Erlang transit chain, or a split peak routing part of the dose through each), allometric weight scaling, and an endogenous cortisol pool whose circadian (two-harmonic Fourier) production is suppressed by exogenous cortisol through a Hill function with a CAH-subtype (salt-wasting vs simple-virilizing) production scale; the observation is total cortisol."
  reference <- paste(
    "Jaber MM, Yaman B, Sarafoglou K, Brundage RC.",
    "Application of Deep Neural Networks as a Prescreening Tool to Assign Individualized Absorption Models in Pharmacokinetic Analysis.",
    "Pharmaceutics. 2021;13(6):797. doi:10.3390/pharmaceutics13060797.",
    "Endogenous-cortisol layer (circadian production, Hill suppression, CAH-subtype effect) from the supplementary NONMEM control stream;",
    "it extends the integrated cortisol model of Al-Kofahi M, et al. Br J Clin Pharmacol. 2021;87(3):1098-1110. doi:10.1111/bcp.14470.",
    sep = " "
  )
  vignette <- "Jaber_2021_hydrocortisone"
  units <- list(time = "h", dosing = "mg", concentration = "ug/dL")

  # Every dose is entered twice with the full amount, once into `depot` and
  # once into `transit1`; f() routes it according to the absorption shape.
  dosing <- c("depot", "transit1")

  # Endogenous cortisol concentration pool (ug/dL), kept apart from the
  # exogenous hydrocortisone amount in `central` as in the authors' code (A(7)).
  paper_specific_compartments <- c("cortisol_endogenous")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with reference 70 kg: exponent 0.75 on CL and on the endogenous production scale, 1 on V (supplementary control stream, 'TVCL = LOG(THETA(1)) + .75*LOG(WT/70)', 'TVV = LOG(THETA(2)) + LOG(WT/70)', 'TVCORT = LOG(THETA(8)) + 0.75*LOG(WT/70)'). The DNN training simulations used a standard 20-kg subject (Section 2.3).",
      source_name = "WT"
    ),
    ABS_ERLANG = list(
      description = "Observed Erlang (transit-chain) absorption shape indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = the subject's profile was visually assigned the Erlang-distributed delay shape; 0 otherwise. Mutually exclusive with ABS_SPLITPEAK; both 0 = first-order shape (reference). Paper FLAG == 2 (control stream 'IF(FLAG==2) F1 = 1'). 21 of 53 subjects (Section 2.1).",
      source_name = "FLAG (== 2)"
    ),
    ABS_SPLITPEAK = list(
      description = "Observed split-peak (mixed first-order and Erlang) absorption shape indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = the subject's profile was visually assigned the split-peak shape, in which a fraction of each dose passes through the Erlang transit chain and the rest is absorbed first-order, with shape-specific KA and KTR; 0 otherwise. Mutually exclusive with ABS_ERLANG. Paper FLAG == 3 (control stream 'IF(FLAG==3) TVKA = LOG(THETA(4))', 'F1 = FR', 'F5 = 1 - FR'). 12 of 53 subjects (Section 2.1).",
      source_name = "FLAG (== 3)"
    ),
    DIS_CAH_SALT_WASTING = list(
      description = "Salt-wasting CAH subtype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "1 = salt-wasting congenital adrenal hyperplasia; 0 = simple-virilizing CAH. Selects the endogenous cortisol production scale (control stream 'IF(DX==1) TVCORT = LOG(THETA(8)) ... ELSE TVCORT = LOG(THETA(9))', THETA labels 'CORT SW' and 'CORT SV'). The paper does not report how many subjects had each subtype.",
      source_name = "DX (== 1)"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "hydrocortisone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "cortisol", units = "mg", specimen = "serum", verified = FALSE),
    cortisol_endogenous = list(analyte = "cortisol", units = "ug/dL", specimen = "serum", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    n_observations = "682 cortisol concentrations",
    disease_state = "Congenital adrenal hyperplasia (salt-wasting or simple-virilizing) treated with oral hydrocortisone; patients of the University of Minnesota 'Outcomes in Congenital Adrenal Hyperplasia' study, followed in a pediatric clinic.",
    dose_range = "Usual morning oral hydrocortisone dose taken at 08:00; individual doses not reported.",
    regions = "USA (University of Minnesota)",
    notes = "Jaber 2021 Section 2.1: 12 cortisol samples per subject at 0 (predose), 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 2.5, 3, 4 and 6 h after the 08:00 dose. Absorption shape visually assigned per subject: first-order n = 20, Erlang n = 21, split-peak n = 12. Age, weight, sex and CAH-subtype counts are not reported in this paper; the cohort is described in Al-Kofahi 2021 (doi:10.1111/bcp.14470)."
  )

  ini({
    # ---- Exogenous hydrocortisone PK (Jaber 2021 Table 1 finals; reference 70 kg) ----
    lcl <- log(22.6); label("Clearance of cortisol at 70 kg (L/h)") # Table 1 'CL (L/h/70 kg)' = 22.6
    lvc <- log(38.9); label("Volume of distribution at 70 kg (L)") # Table 1 'V (L/70 kg)' = 38.9
    lka <- log(3.3); label("First-order absorption rate constant, first-order shape (1/h)") # Table 1 'KA' First-Order = 3.3
    lka_splitpeak <- log(7.6); label("First-order absorption rate constant, split-peak shape (1/h)") # Table 1 'KA' Split-Peak = 7.6
    lktr <- log(8.2); label("Transit rate constant, Erlang shape (1/h)") # Table 1 'KTR' Erlang = 8.2
    lktr_splitpeak <- log(5.2); label("Transit rate constant, split-peak shape (1/h)") # Table 1 'KTR' Split-Peak = 5.2
    logitf_first_order <- log((1 - 0.78) / 0.78); label("Logit of the first-order fraction of a split-peak dose (unitless)") # Table 1 'Fraction (%)' Split-Peak = 78 is the share routed through the transit chain (control stream 'F1 = FR', Figure 2C 'Dose x F'); first-order share = 1 - 0.78
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of weight on CL (unitless)") # control stream '.75*LOG(WT/70)'
    cov_wt_vc <- fixed(1); label("Allometric exponent of weight on V (unitless)") # control stream '+ LOG(WT/70)'

    # ---- Endogenous cortisol (supplementary control stream $THETA; final status not confirmed by the paper) ----
    lkin <- log(3.26); label("Scale of endogenous cortisol production, simple-virilizing CAH, at 70 kg (unitless)") # control stream $THETA 9 'CORT SV' = 3.26
    lkin_salt_wasting <- log(1.15); label("Scale of endogenous cortisol production, salt-wasting CAH, at 70 kg (unitless)") # control stream $THETA 8 'CORT SW' = 1.15
    cov_wt_kin <- fixed(0.75); label("Allometric exponent of weight on the endogenous production scale (unitless)") # control stream 'TVCORT = ... + 0.75*LOG(WT/70)'
    lic50 <- log(1.55); label("Exogenous cortisol concentration giving half-maximal suppression of endogenous production (ug/dL)") # control stream $THETA 10 'IC50' = 1.55
    hill <- fixed(3); label("Hill coefficient of the suppression (unitless)") # control stream 'GAM = 3'

    # Circadian baseline f(t) = e0 + cos1*cos(2*pi*t/P) + sin1*sin(2*pi*t/P) + cos2*cos(4*pi*t/P) + sin2*sin(4*pi*t/P)
    # (control stream 'Fourier coefficient' block; fixed constants)
    e0_cortisol <- fixed(1.311); label("Constant term of the circadian cortisol Fourier baseline (unitless)") # control stream 'A0 = 1.311'
    e0_cortisol_fourier_cos1 <- fixed(0.35); label("24-h cosine coefficient of the circadian cortisol baseline (unitless)") # control stream 'A1 = 0.35'
    e0_cortisol_fourier_sin1 <- fixed(0.2445); label("24-h sine coefficient of the circadian cortisol baseline (unitless)") # control stream 'B1 = 0.2445'
    e0_cortisol_fourier_cos2 <- fixed(0.004036); label("12-h cosine coefficient of the circadian cortisol baseline (unitless)") # control stream 'A2 = 0.004036'
    e0_cortisol_fourier_sin2 <- fixed(-0.04736); label("12-h sine coefficient of the circadian cortisol baseline (unitless)") # control stream 'B2 = -0.04736'
    e0_cortisol_fourier_period <- fixed(24); label("Period of the circadian cortisol baseline (h)") # control stream 'COS(2*PI*T/24)', 'COS(2*PI*T/12)'
    lkout <- fixed(log(0.2467)); label("Turnover rate constant used to build the circadian production rate from the baseline (1/h)") # control stream 'KELA = 0.2467'

    # ---- IIV (omega^2 = (%CV/100)^2, the convention of Table 1; see vignette) ----
    etalcl ~ 0.0841 # Table 1 'CL' BSV 29%
    etalvc ~ 0.0441 # Table 1 'V' BSV 21%
    etalka ~ 0.2304 # Table 1 'KA' BSV 48%, one eta shared by the first-order and split-peak KA
    etalktr ~ 0.0529 # Table 1 'KTR' BSV 23%, one eta shared by the Erlang and split-peak KTR
    etalogitf_first_order ~ 0.64 # Table 1 'Fraction' BSV 80% (logit scale; control stream eta enters LOG(TVF/(1-TVF)), so etalogitffo = -ETA(7))
    etalkin ~ 0.98 # control stream $OMEGA 6 'CORT IN' = 0.98 (final status not confirmed by the paper)
    etalic50 ~ 0.1 # control stream $OMEGA 5 'IIV IC50' = 0.1 (final status not confirmed by the paper)

    # ---- Residual error on total cortisol ----
    propSd <- 0.165; label("Proportional residual error (fraction)") # Table 1 'RUVprop' = 16.5%
    addSd <- sqrt(0.015); label("Additive residual error (ug/dL)") # control stream $SIGMA 2 = 0.015 (variance; final status not confirmed by the paper)
  })

  model({
    # Exogenous PK
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka * (1 - ABS_SPLITPEAK) + lka_splitpeak * ABS_SPLITPEAK + etalka)
    ktr <- exp(lktr * (1 - ABS_SPLITPEAK) + lktr_splitpeak * ABS_SPLITPEAK + etalktr)
    f_first_order <- expit(logitf_first_order + etalogitf_first_order)
    kel <- cl / vc

    # Endogenous cortisol production scale and suppression
    kin <- exp(lkin * (1 - DIS_CAH_SALT_WASTING) + lkin_salt_wasting * DIS_CAH_SALT_WASTING + etalkin) * (WT / 70)^cov_wt_kin
    ic50 <- exp(lic50 + etalic50)
    kout <- exp(lkout)

    # Circadian production rate r(t) = kout * f(t) + df/dt, with t the clock
    # time in hours. The second-harmonic sine term follows the authors' code,
    # which uses the sine coefficient where the derivative calls for the
    # cosine one ('B02 = B2*KELA - (B2*2*PI/12)').
    w1 <- 2 * pi / e0_cortisol_fourier_period
    w2 <- 4 * pi / e0_cortisol_fourier_period
    c00 <- e0_cortisol * kout
    c01 <- e0_cortisol_fourier_cos1 * kout + e0_cortisol_fourier_sin1 * w1
    c02 <- e0_cortisol_fourier_cos2 * kout + e0_cortisol_fourier_sin2 * w2
    s01 <- e0_cortisol_fourier_sin1 * kout - e0_cortisol_fourier_cos1 * w1
    s02 <- e0_cortisol_fourier_sin2 * kout - e0_cortisol_fourier_sin2 * w2
    r_in <- c00 + c01 * cos(w1 * t) + s01 * sin(w1 * t) + c02 * cos(w2 * t) + s02 * sin(w2 * t)
    r_in <- max(r_in, 1e-5)

    # Exogenous cortisol concentration: mg / L x 100 = ug/dL (control stream 'S2 = V/100')
    cexo <- 100 * central / vc
    supp <- cexo^hill / (cexo^hill + ic50^hill)

    # Absorption: depot (first-order) and a four-stage Erlang transit chain
    d/dt(depot) <- -ka * depot
    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * (transit1 - transit2)
    d/dt(transit3) <- ktr * (transit2 - transit3)
    d/dt(transit4) <- ktr * (transit3 - transit4)
    d/dt(central) <- ka * depot + ktr * transit4 - kel * central
    d/dt(cortisol_endogenous) <- kin * r_in * (1 - supp) - kel * cortisol_endogenous

    # Shape-specific routing of each dose (entered into both depot and transit1)
    abs_fo <- 1 - ABS_ERLANG - ABS_SPLITPEAK
    f(depot) <- abs_fo + ABS_SPLITPEAK * f_first_order
    f(transit1) <- ABS_ERLANG + ABS_SPLITPEAK * (1 - f_first_order)

    # Total cortisol (ug/dL)
    Cc <- cexo + cortisol_endogenous
    Cc ~ add(addSd) + prop(propSd)
  })
}
