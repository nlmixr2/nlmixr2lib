Galileya_2023_rifampicin <- function() {
  description <- paste(
    "One-compartment population PK model for oral rifampicin in children",
    "with tuberculosis, with and without HIV (pooled SHINE, DNDi and DATiC",
    "studies; Galileya 2023). Absorption is a Savic transit chain (MTT",
    "0.515 h, 18.5 transit compartments) feeding a first-order absorption",
    "compartment (ka 2.72 1/h) that empties into a 1 L liver compartment, so",
    "first-pass extraction is structural. Elimination is a well-stirred liver",
    "with saturable intrinsic clearance (CLint 52.5 L/h at 14 kg and zero",
    "liver concentration, Km 9.39 mg/L, fu 0.2, hepatic blood flow 90 L/h at",
    "70 kg). Central volume 13.7 L at 14 kg. Clearances and volumes scale",
    "allometrically on body weight (0.75 / 1), intrinsic clearance matures",
    "with postmenstrual age (PMA50 11.0 months, Hill 3.25), and",
    "bioavailability rises linearly from 48.9% at birth to the adult value",
    "at 27.7 months of age. Lopinavir/ritonavir lowers intrinsic clearance",
    "by 22.3% and the R-Cin suspension lowers bioavailability by 63.3%.",
    "Between-subject variability on intrinsic clearance and four-occasion",
    "between-occasion variability on bioavailability, ka and MTT; combined",
    "proportional (24.1%) plus fixed additive (0.023 mg/L) residual error."
  )
  reference <- paste(
    "Galileya LT, Wasmann RE, Chabala C, Rabie H, Lee J, Njahira Mukui I,",
    "Hesseling A, Zar H, Aarnoutse R, Turkova A, Gibb D, Cotton MF,",
    "McIlleron H, Denti P. Evaluating pediatric tuberculosis dosing",
    "guidelines: A model-based individual data pooled analysis.",
    "PLoS Med. 2023;20(11):e1004303. doi:10.1371/journal.pmed.1004303.",
    "Parameter estimates from Table 3; model equations from the NONMEM",
    "control stream in S1 Text (Text E, Rifampicin model).",
    sep = " "
  )
  vignette <- "Galileya_2023_pediatric_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    liver = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    central = list(
      analyte = "rifampicin",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor (weight fitted better than fat-free",
        "mass, dOFV 1.42; Results). Intrinsic clearance and central volume",
        "are normalised to 14 kg (control stream TVWT = 14.0); hepatic",
        "blood flow and liver volume to 70 kg (Table 3 footnote 2). Cohort",
        "median (range) 10.9 (3.2-59.3) kg, Table 2."
      ),
      source_name = "WEIGHT"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted to months inside the model (control stream AGEM =",
        "AGE*12). Postmenstrual age for clearance maturation is AGEM + 9",
        "months (Table 3 footnote 6: post-natal age + gestation); the age",
        "effect on bioavailability uses postnatal age in months. Cohort",
        "median (range) 2.2 (0.2-15.0) years, Table 2."
      ),
      source_name = "AGE"
    ),
    CONMED_LOPINAVIR = list(
      description = "1 = child on lopinavir/ritonavir-based antiretroviral therapy, 0 = not",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no lopinavir/ritonavir)",
      notes = paste(
        "Control stream: IF (LOPINAVIR_RITONAVIR.EQ.1) LPV_CL = THETA(14),",
        "added on the log scale to the intrinsic clearance. Table 3:",
        "-22.3% (-12.8 to -28.0), p < 0.001. All DNDi children were on",
        "super-boosted lopinavir/ritonavir (4:4) with rifampicin; 122",
        "children in total were on lopinavir/ritonavir (Table 2)."
      ),
      source_name = "LOPINAVIR_RITONAVIR"
    ),
    FORM_RIFAMPICIN_RCIN = list(
      description = "1 = rifampicin given as the R-Cin rifampicin-only suspension (100 mg/5 mL, Aspen Pharmacare), 0 = any other rifampicin formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other rifampicin formulations pooled)",
      notes = paste(
        "Control stream: IF (FORMULATION.EQ.1) FORM_BIO = THETA(15) ('DATIC",
        "R_CIN'). Table 3: -63.3% (-57.4 to -69.2) on bioavailability",
        "(footnote 3). Used by 59 of 180 DATiC children (Table 2)."
      ),
      source_name = "FORMULATION"
    ),
    ASSAY_LAB_INDIA = list(
      description = "1 = sample assayed at the National Institute for Research in Tuberculosis laboratory in India, 0 = assayed at the University of Cape Town laboratory",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (University of Cape Town laboratory)",
      notes = paste(
        "Control stream $ERROR: IF (LAB.EQ.2) IPRED = (A(3)/V)*THETA(13).",
        "Table 3 'Lab_Scaling' 1.22-fold (footnote 7: samples from the",
        "SHINE India sites, about 5% of all samples). A bioanalytical",
        "laboratory effect, not a patient property: set to 0 when",
        "simulating new patients."
      ),
      source_name = "LAB"
    ),
    OCC = list(
      description = "Occasion index (1 to 4) for the between-occasion variability on bioavailability, ka and mean transit time",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "The control stream multiplexes the etas with IF (OCC.EQ.1) ...",
        "IF (OCC.EQ.4) over four occasions, each set sharing one variance",
        "($OMEGA BLOCK(1) followed by SAME). Any other OCC value switches",
        "the between-occasion variability off."
      ),
      source_name = "OCCASSION"
    )
  )

  covariatesDataExcluded <- list(
    HIV_POS = list(
      description = "HIV-positive indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV-negative)",
      notes = "Tested; HIV itself did not change rifampicin pharmacokinetics once antiretroviral co-treatment was accounted for (Discussion). 151 of 387 children were living with HIV (Table 2)."
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as the allometric descriptor; total body weight fitted better (dOFV 1.42, Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 387L,
    n_studies = 3L,
    age_range = "0.2-15.0 years (median 2.2)",
    weight_range = "3.2-59.3 kg (median 10.9)",
    sex_female_pct = 46.8,
    race_ethnicity = "Not reported; children enrolled in South Africa, Zambia, Malawi and India",
    disease_state = paste(
      "Children with tuberculosis (SHINE: minimal, non-severe TB) with or",
      "without HIV; 39% living with HIV, 95% of them on antiretroviral",
      "therapy (lopinavir/ritonavir, efavirenz or nevirapine)."
    ),
    dose_range = paste(
      "Rifampicin once daily per the 2010 WHO paediatric guidelines, median",
      "14.0 (range 8.6-20.5) mg/kg, as paediatric or adult fixed-dose",
      "combinations or single-drug suspensions (Table 2)."
    ),
    regions = "South Africa, Zambia, Malawi, India",
    notes = paste(
      "Pooled SHINE (n = 116), DNDi (n = 91) and DATiC (n = 180) studies",
      "(Tables 1 and 2). 2,625 rifampicin concentrations, 21% below the",
      "LLOQ (0.117 mg/L at UCT, 0.250 mg/L in India). Intensive sampling",
      "pre-dose to 10-12 h post-dose at steady state."
    )
  )

  ini({
    # Typical values refer to a 14 kg child (Table 3 footnote 1); hepatic
    # blood flow and liver volume to a 70 kg adult male (footnote 2). The S1
    # Text control stream $THETA agrees with Table 3 within rounding except
    # where noted; Table 3 is used for every estimated value.
    lclint_max <- log(52.5)
    label("Intrinsic hepatic clearance at zero liver concentration, 14 kg, fully mature (L/h)") # Table 3 'Clearance-CL' rifampicin 52.5 L/h (46.7-59.0), footnote 1 'For rifampicin, the value reported is the intrinsic clearance'; control stream THETA(5) = 3.95571 (exp = 52.2)
    lkm <- log(9.39)
    label("Michaelis-Menten constant of the saturable intrinsic clearance (mg/L)") # Table 3 'Michaelis-Menten rate constant Km' 9.39 mg/L (7.96-11.1); control stream THETA(19) = 2.2386 (exp = 9.38)
    lvc <- log(13.7)
    label("Central volume of distribution at 14 kg (L)") # Table 3 'Central volume of distribution-V' 13.7 L (12.7-14.9); control stream THETA(6) = 2.62098 (exp = 13.7)
    lka <- log(2.72)
    label("First-order absorption rate constant into the liver compartment (1/h)") # Table 3 'Ka' 2.72 1/h (1.72, 2.29 as printed); control stream THETA(8) = 1.00456 (exp = 2.73)
    lmtt <- log(0.515)
    label("Mean absorption transit time (h)") # Table 3 'MTT' 0.515 h (0.439-0.603); control stream THETA(11) = -0.663645 (exp = 0.515)
    lntr <- log(18.5)
    label("Number of absorption transit compartments (unitless)") # Table 3 'NN' 18.5 (15.4-22.3); control stream THETA(12) = 2.9205 (exp = 18.5)
    lfdepot <- fixed(log(1))
    label("Oral bioavailability at adult age (unitless)") # Table 3 'Bioavailability-F' 1 FIXED; control stream THETA(7) = 0 FIX on the log scale

    # Hepatic physiology held constant at the values of a 70 kg adult male
    # (Table 3 footnote 2), scaled allometrically on weight.
    lq_liver <- fixed(log(90))
    label("Hepatic blood flow at 70 kg (L/h)") # Table 3 'Hepatic blood flow-QH' 90 FIXED; control stream THETA(16) = 4.49980967 FIX = log(90)
    lv_liver <- fixed(log(1))
    label("Liver compartment volume at 70 kg (L)") # Table 3 'Hepatic volume-VH' 1 FIXED; control stream THETA(18) = 0 FIX = log(1)
    lfu <- fixed(log(0.2))
    label("Fraction of rifampicin unbound in plasma (unitless)") # Table 3 'Fraction of unbound drug-Fu' 0.2 FIXED; control stream THETA(17) = -1.60943791 FIX = log(0.2)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on clearance terms (unitless)") # Methods 'allometrically scaled ... with exponents of 0.75 and 1'; control stream ALLMCL_WT = (WT/TVWT)**0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volume terms (unitless)") # Methods; control stream ALLMV_WT = (WT/TVWT)

    # Clearance maturation on postmenstrual age (sigmoid Emax). The control
    # stream estimates log(PMA50) and log(gamma) with NWPRI priors.
    ltmat50 <- log(11.0)
    label("Postmenstrual age at 50% of adult intrinsic clearance (month)") # Table 3 'Post-menstrual age at 50% adult CL' 11.0 months (9.90-12.3); control stream THETA(1) = 2.3969 (exp = 11.0)
    lhill_cl <- log(3.25)
    label("Shape (Hill) coefficient of the clearance maturation function (unitless)") # Table 3 'Gamma' 3.25 (2.72-3.89); control stream THETA(2) = 1.18484 (exp = 3.27), used as EXP(GAMMA)

    # Linear increase of bioavailability with postnatal age up to an age
    # beyond which the adult value applies.
    fdepot_pna0 <- 0.489
    label("Bioavailability at birth as a fraction of the adult value (unitless)") # Table 3 'F at Birth' 48.9% (36.0-61.8); control stream THETA(4) = 0.48919
    lage_hinge <- log(27.7)
    label("Postnatal age at which adult bioavailability is reached (month)") # Table 3 'Age at adult F' 27.7 months (20.7-37.0); control stream THETA(3) = 3.32132 (exp = 27.7)

    # Covariate effects.
    cov_lopinavir_clint_max <- -0.223
    label("Fractional change in intrinsic clearance with lopinavir/ritonavir (unitless)") # Table 3 'Lopinavir/ritonavir on CL' -22.3% (-12.8 to -28.0); control stream THETA(14) = 0.796128 (-20.4%)
    cov_form_rifampicin_rcin_fdepot <- -0.633
    label("Fractional change in bioavailability with the R-Cin suspension (unitless)") # Table 3 'Formulation on F' -63.3% (-57.4 to -69.2), footnote 3 R-Cin; control stream THETA(15) = 0.367488
    cov_assay_lab_india_cc <- 1.22
    label("Fold scaling of concentrations assayed in the India laboratory (unitless)") # Table 3 'Lab_Scaling' 1.22 (0.933-1.47), footnote 7; control stream THETA(13) = 1.1979

    # Random effects. Table 3 percentages are omega standard deviations on
    # the log scale: the S1 Text $OMEGA values reproduce them as
    # sqrt(omega) (0.122149 -> 34.9%, 2.62634 -> 162%). Variances below are
    # (Table 3 %/100)^2. The control stream's 0.0001 FIX etas on V, F, ka,
    # MTT, NN, QH, fu, VH and Km are omitted (Table 3 reports no BSV there).
    etalclint_max ~ 0.121801 # Table 3 BSV CL 34.9% (30.1-39.2); 0.349^2
    etaiov_fdepot_1 ~ 0.125316 # Table 3 BOV F 35.4% (32.9-37.6); 0.354^2
    etaiov_fdepot_2 ~ fix(0.125316) # control stream $OMEGA BLOCK(1) SAME
    etaiov_fdepot_3 ~ fix(0.125316) # control stream $OMEGA BLOCK(1) SAME
    etaiov_fdepot_4 ~ fix(0.125316) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 2.6244 # Table 3 BOV Ka 162% (143-180); 1.62^2
    etaiov_ka_2 ~ fix(2.6244) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_3 ~ fix(2.6244) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_4 ~ fix(2.6244) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_1 ~ 0.177241 # Table 3 BOV MTT 42.1% (33.1-49.4); 0.421^2
    etaiov_mtt_2 ~ fix(0.177241) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_3 ~ fix(0.177241) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_4 ~ fix(0.177241) # control stream $OMEGA BLOCK(1) SAME

    # Control stream $ERROR: PROP = IPRED*THETA(9); ADD = THETA(10) +
    # 0.2*LLOQ with THETA(10) = 0 FIX and LLOQ = 0.117 mg/L (UCT);
    # W = SQRT(ADD**2 + PROP**2), nlmixr2's combined add() + prop().
    propSd <- 0.241
    label("Proportional residual error (fraction)") # Table 3 proportional error 24.1% (23.3-24.9); control stream THETA(9) = 0.241248
    addSd <- fixed(0.023)
    label("Additive residual error (mg/L)") # Table 3 additive error 0.023 FIXED (= 0.2 x 0.117 mg/L LLOQ)
  })
  model({
    # Occasion indicators for the four-occasion BOV (control stream
    # IF (OCC.EQ.n) multiplexers).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2 +
      oc3 * etaiov_ka_3 + oc4 * etaiov_ka_4
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 +
      oc3 * etaiov_mtt_3 + oc4 * etaiov_mtt_4

    # Age in months and postmenstrual age (+9 months of gestation).
    agem <- AGE * 12
    pma <- agem + 9

    # Sigmoid maturation of intrinsic clearance:
    # MATCL = 1/(1+EXP(-EXP(GAMMA)*(LOG(PGA)-LOGPGA50))).
    tm50_cl <- exp(ltmat50)
    hill_cl <- exp(lhill_cl)
    mat_cl <- pma^hill_cl / (pma^hill_cl + tm50_cl^hill_cl)

    # Bioavailability rises linearly from fdepot_pna0 at birth to 1 at
    # age_hinge months and stays at 1 thereafter.
    age_hinge <- exp(lage_hinge)
    f_age <- 1
    if (agem < age_hinge) {
      f_age <- fdepot_pna0 + (1 - fdepot_pna0) / age_hinge * agem
    }
    f_form <- 1 + cov_form_rifampicin_rcin_fdepot * FORM_RIFAMPICIN_RCIN
    fdepot <- exp(lfdepot + iov_fdepot) * f_age * f_form

    # Individual parameters. Intrinsic clearance and V are normalised to
    # 14 kg; the fixed hepatic physiology to 70 kg.
    clint_max <- exp(lclint_max + etalclint_max) * mat_cl * (WT / 14)^cov_wt_cl *
      (1 + cov_lopinavir_clint_max * CONMED_LOPINAVIR)
    vc <- exp(lvc) * (WT / 14)^cov_wt_vc
    q_liver <- exp(lq_liver) * (WT / 70)^cov_wt_cl
    v_liver <- exp(lv_liver) * (WT / 70)^cov_wt_vc
    fu <- exp(lfu)
    km <- exp(lkm)
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)

    # Savic transit input into the absorption compartment, as the control
    # stream $PK/$DES write it:
    #   KTR = (NN+1)/MTT; PIZZA = LOG(BIO*PD*KTR) - GAMLN(NN+1)
    #   TRANSIT = EXP(PIZZA + NN*LOG(KTR*TEMPO) - KTR*TEMPO) for TEMPO > 0
    # with PD the latest dose amount and TEMPO the time since it (podo()
    # and tad()). F1 = 0: the dose enters only through this term.
    tdos <- tad(depot)
    ktr <- (ntr + 1) / mtt
    ktt <- ktr * tdos
    trin <- 0
    if (ktt > 0) {
      trin <- exp(log(fdepot * podo(depot) * ktr) - lgamma(ntr + 1) +
        ntr * log(ktt) - ktt)
    }

    # Well-stirred liver with saturable intrinsic clearance (control stream
    # $DES): VMAX = CLINT*KM; SAT_CL = VMAX/(CH+KM);
    # EH = SAT_CL*FU/(SAT_CL*FU + QH); K20 = QH*EH/VH; K23 = QH*FH/VH;
    # K32 = QH/V.
    vmax <- clint_max * km
    c_liver <- liver / v_liver
    clint <- 0
    if (c_liver > 0) {
      clint <- vmax / (c_liver + km)
    }
    eh <- clint * fu / (clint * fu + q_liver)
    fh <- 1 - eh
    kliver_el <- q_liver * eh / v_liver
    kliver_c <- q_liver * fh / v_liver
    kc_liver <- q_liver / vc

    d/dt(depot) <- trin - ka * depot
    d/dt(liver) <- ka * depot - kliver_el * liver - kliver_c * liver + kc_liver * central
    d/dt(central) <- kliver_c * liver - kc_liver * central

    f(depot) <- 0

    # The India-laboratory scaling multiplies the prediction (control stream
    # IPRED = (A(3)/V)*THETA(13) when LAB = 2).
    Cc <- central / vc * cov_assay_lab_india_cc^ASSAY_LAB_INDIA
    Cc ~ add(addSd) + prop(propSd)
  })
}
