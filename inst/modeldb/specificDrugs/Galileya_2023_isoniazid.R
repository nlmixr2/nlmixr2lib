Galileya_2023_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model for oral isoniazid in children",
    "with tuberculosis, with and without HIV (pooled SHINE, DNDi and DATiC",
    "studies; Galileya 2023). Absorption is a chain of 11 transit",
    "compartments (MTT 0.300 h, NN fixed to 10) feeding a first-order",
    "absorption compartment (ka 3.56 1/h). Clearance is trimodal in the NAT2",
    "acetylator phenotype (4.01 / 6.16 / 7.06 L/h for slow / intermediate /",
    "fast at 14 kg, fully mature); central volume 13.8 L,",
    "intercompartmental clearance 0.509 L/h and peripheral volume 5.73 L at",
    "14 kg, all scaled allometrically on body weight (0.75 / 1). Clearance",
    "matures with postmenstrual age (PMA50 10.9 months, Hill 3.31) and",
    "bioavailability rises linearly from 64.5% at birth to the adult value",
    "at 26.5 months of age. Bioavailability is 39.2% lower when",
    "lopinavir/ritonavir is ingested at the same time, 37.2% lower on",
    "efavirenz and 33.9% lower with the McLeod's adult fixed-dose",
    "combination. Between-subject variability on clearance and central",
    "volume; four-occasion between-occasion variability on bioavailability",
    "(1.76-fold larger in the DNDi study), ka and MTT; combined proportional",
    "(14.2%) plus fixed additive (0.0195 mg/L) residual error."
  )
  reference <- paste(
    "Galileya LT, Wasmann RE, Chabala C, Rabie H, Lee J, Njahira Mukui I,",
    "Hesseling A, Zar H, Aarnoutse R, Turkova A, Gibb D, Cotton MF,",
    "McIlleron H, Denti P. Evaluating pediatric tuberculosis dosing",
    "guidelines: A model-based individual data pooled analysis.",
    "PLoS Med. 2023;20(11):e1004303. doi:10.1371/journal.pmed.1004303.",
    "Parameter estimates from Table 3; model equations from the NONMEM",
    "control stream in S1 Text (Text E, Isoniazid model).",
    sep = " "
  )
  vignette <- "Galileya_2023_pediatric_tb_drugs"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "transit1"

  compartmentData <- list(
    transit1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit2 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit3 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit4 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit5 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit6 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit7 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit8 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit9 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit10 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    transit11 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    depot = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "isoniazid",
      units = "mg",
      specimen = "tissue",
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
        "Allometric size descriptor on CL, V, Q and V2, normalised to 14 kg",
        "(control stream TVWT = 14). Weight was kept over fat-free mass",
        "(dOFV 0.390; Results). Cohort median (range) 10.9 (3.2-59.3) kg,",
        "Table 2."
      ),
      source_name = "WEIGHT"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Converted to months inside the model. Postmenstrual age for",
        "clearance maturation is age in months + 9 (Table 3 footnote 6);",
        "the age effect on bioavailability uses postnatal age in months",
        "(control stream AGEM). Cohort median (range) 2.2 (0.2-15.0) years,",
        "Table 2."
      ),
      source_name = "AGE"
    ),
    NAT2_SLOW = list(
      description = "NAT2 slow-acetylator indicator: 1 = slow, 0 = intermediate or fast. Paired with NAT2_RAPID; both 0 denotes an intermediate acetylator.",
      units = "(binary)",
      type = "binary",
      reference_category = "No single reference level; the model selects one of three typical clearances.",
      notes = paste(
        "Control stream NAT2 coded 0 = fast, 1 = intermediate, 2 = slow,",
        "-1 = missing; derive NAT2_SLOW = as.integer(NAT2 == 2). Genotype",
        "was available for 142 DATiC children (35 slow, 81 intermediate,",
        "26 fast; Results). For the others the authors used a $MIX",
        "mixture model with the proportions fixed to 44% slow, 42%",
        "intermediate and 14% fast (Table 3 footnotes; control stream",
        "P(1) = 0.14 fast, P(2) = 0.42 intermediate). The mixture is a",
        "device for missing genotype and is not encoded here: supply the",
        "phenotype, or sample it with those proportions when it is unknown."
      ),
      source_name = "NAT2_PRED"
    ),
    NAT2_RAPID = list(
      description = "NAT2 rapid (fast) acetylator indicator: 1 = fast, 0 = intermediate or slow. Paired with NAT2_SLOW; both 0 denotes an intermediate acetylator.",
      units = "(binary)",
      type = "binary",
      reference_category = "No single reference level; see NAT2_SLOW.",
      notes = "Derive NAT2_RAPID = as.integer(NAT2 == 0) from the control stream coding (0 = fast). See NAT2_SLOW for the mixture proportions used when the genotype is unknown.",
      source_name = "NAT2_PRED"
    ),
    CONMED_LOPINAVIR_SIMULTANEOUS = list(
      description = "1 = lopinavir/ritonavir dose ingested at the same time as the isoniazid dose, 0 = no lopinavir/ritonavir or lopinavir/ritonavir taken at least 2 h apart from isoniazid",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no simultaneous lopinavir/ritonavir)",
      notes = paste(
        "Control stream: IF (LOPINAVIR_RITONAVIR.EQ.1) LPV_BIO = THETA(22).",
        "Table 3 'Lopinavir/ritonavir on F (if ingested simultaneously)'",
        "-39.2% (-32.1 to -45.2). Results: lower bioavailability 'in",
        "children taking their lopinavir/ritonavir dose at the same time as",
        "isoniazid (but not when the administration was at least 2 h",
        "apart)'. The authors hypothesise an interaction with the fructose",
        "in the lopinavir/ritonavir oral solution (Discussion)."
      ),
      source_name = "LOPINAVIR_RITONAVIR"
    ),
    CONMED_EFV = list(
      description = "1 = child on efavirenz-based antiretroviral therapy, 0 = not on efavirenz",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on efavirenz; all other children, HIV-negative included)",
      notes = paste(
        "Control stream: IF (EFAVIRENZ.EQ.1) EFV_BIO = THETA(15). Table 3",
        "'Efavirenz on F' -37.2% (-21.8 to -51.9). 21 children were on",
        "efavirenz (Table 2), given within the same time frame as",
        "isoniazid (Discussion)."
      ),
      source_name = "EFAVIRENZ"
    ),
    FORM_ISONIAZID_ADULT_FDC = list(
      description = "1 = isoniazid given as the McLeod's adult fixed-dose combination (rifampicin/isoniazid/pyrazinamide 150/75/400 mg or rifampicin/isoniazid 150/75 mg), 0 = any other isoniazid formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other isoniazid formulations pooled)",
      notes = paste(
        "Control stream: IF (FORMULATION.EQ.1) FORM_BIO = THETA(16) ('RHZE",
        "or RH_McLeod's formulation'). Table 3 'Formulation on F' -33.9%",
        "(-20.0 to -46.5), footnote 3 'the McLeod's adult formulation for",
        "isoniazid'. Used by 23 SHINE children (Table 2)."
      ),
      source_name = "FORMULATION"
    ),
    STUDY_DNDI = list(
      description = "1 = record from the DNDi super-boosted lopinavir/ritonavir study (NCT02348177), 0 = SHINE or DATiC",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SHINE or DATiC)",
      notes = paste(
        "Control stream: IF (STUDY.EQ.2) BOVBIO_DN = BOVBIO*THETA(21).",
        "Table 3 'Study or site on BOV on F' 1.76-fold (1.45-2.11) for the",
        "DNDi study: the occasion deviate on bioavailability is scaled, so",
        "its standard deviation is 1.76 times larger. Set to 0 when",
        "simulating new patients."
      ),
      source_name = "STUDY"
    ),
    OCC = list(
      description = "Occasion index (1 to 4) for the between-occasion variability on bioavailability, ka and mean transit time",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "The control stream multiplexes the etas with IF (OCCASSION.EQ.n)",
        "over four occasions, each set sharing one variance ($OMEGA",
        "BLOCK(1) followed by SAME). Any other OCC value switches the",
        "between-occasion variability off."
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
      notes = "Tested; bioavailability was similar in HIV-negative children and in HIV-positive children not yet on ART, so the reduction was attributed to the antiretrovirals (Results; S1 Text Figure D)."
    ),
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Tested as the allometric descriptor; weight was kept (dOFV 0.390, Results)."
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
      "Isoniazid once daily per the 2010 WHO paediatric guidelines, median",
      "11.7 (range 3.9-21.5) mg/kg, as paediatric or adult fixed-dose",
      "combinations or single-drug formulations (Table 2)."
    ),
    regions = "South Africa, Zambia, Malawi, India",
    notes = paste(
      "Pooled SHINE (n = 116), DNDi (n = 91) and DATiC (n = 180) studies",
      "(Tables 1 and 2). 1,996 isoniazid concentrations, 19.5% below the",
      "LLOQ (0.0977 mg/L at UCT). NAT2 genotype known for 142 DATiC",
      "children (25% slow, 57% intermediate, 18% fast)."
    )
  )

  ini({
    # Typical values refer to a 14 kg child (Table 3 footnote 1). The S1
    # Text control stream $THETA matches Table 3 within rounding except
    # for the efavirenz and formulation effects (see comments); Table 3 is
    # used for every estimated value.
    lcl_slow <- log(4.01)
    label("Clearance in NAT2 slow acetylators at 14 kg, fully mature (L/h)") # Table 3 'Clearance' isoniazid slow 4.01 L/h (3.61-4.61); control stream THETA(20) = 4.03074
    lcl_int <- log(6.16)
    label("Clearance in NAT2 intermediate acetylators at 14 kg, fully mature (L/h)") # Table 3 intermediate 6.16 L/h (5.46-6.85); control stream THETA(13) = 6.15631
    lcl_rapid <- log(7.06)
    label("Clearance in NAT2 fast acetylators at 14 kg, fully mature (L/h)") # Table 3 fast 7.06 L/h (6.33-7.91); control stream THETA(3) = 7.06086
    lvc <- log(13.8)
    label("Central volume of distribution at 14 kg (L)") # Table 3 'Central volume of distribution-V' 13.8 L (12.9-14.8); control stream THETA(4) = 13.8101
    lq <- log(0.509)
    label("Intercompartmental clearance at 14 kg (L/h)") # Table 3 'Intercompartmental clearance-Q' 0.509 L/h (0.438-0.584); control stream THETA(11) = 0.508755
    lvp <- log(5.73)
    label("Peripheral volume of distribution at 14 kg (L)") # Table 3 'Peripheral volume of distribution' 5.73 L (4.85-6.71); control stream THETA(10) = 5.72896
    lka <- log(3.56)
    label("First-order absorption rate constant (1/h)") # Table 3 'Ka' 3.56 1/h (3.03-3.79); control stream THETA(5) = 3.56262
    lmtt <- log(0.300)
    label("Mean absorption transit time (h)") # Table 3 'MTT' 0.300 h (0.245-0.362); control stream THETA(9) = 0.300294
    lntr <- fixed(log(10))
    label("Transit-compartment number NN; the chain has NN + 1 = 11 compartments (unitless)") # Table 3 'NN' 10 FIXED; control stream THETA(12) = 10 FIX, KTR = (NN+1)/MTT, 11 TRANSIT compartments
    lfdepot <- fixed(log(1))
    label("Oral bioavailability at adult age (unitless)") # Table 3 'Bioavailability-F' 1 FIXED; control stream THETA(6) = 1 FIX

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL and Q (unitless)") # Methods; control stream ALLMCL_WT = (WT/TVWT)**0.75
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V and V2 (unitless)") # Methods; control stream ALLMV_WT = (WT/TVWT)

    ltmat50 <- log(10.9)
    label("Postmenstrual age at 50% of adult clearance (month)") # Table 3 'Post-menstrual age at 50% adult CL' 10.9 months (10.1-11.7); control stream THETA(1) = 2.3885 (exp = 10.9)
    lhill_cl <- log(3.31)
    label("Shape (Hill) coefficient of the clearance maturation function (unitless)") # Table 3 'Gamma' 3.31 (2.86-3.95); control stream THETA(2) = 1.19336 (exp = 3.30), used as EXP(GAMMA)

    fdepot_pna0 <- 0.645
    label("Bioavailability at birth as a fraction of the adult value (unitless)") # Table 3 'F at Birth' 64.5% (52.1-78.9); control stream THETA(17) = 0.647307
    lage_hinge <- log(26.5)
    label("Postnatal age at which adult bioavailability is reached (month)") # Table 3 'Age at adult F' 26.5 months (14.2-41.0); control stream THETA(18) = 26.4461

    cov_lopinavir_simultaneous_fdepot <- -0.392
    label("Fractional change in bioavailability with simultaneously ingested lopinavir/ritonavir (unitless)") # Table 3 'Lopinavir/ritonavir on F (if ingested simultaneously)' -39.2% (-32.1 to -45.2); control stream THETA(22) = 0.609381
    cov_efv_fdepot <- -0.372
    label("Fractional change in bioavailability with efavirenz (unitless)") # Table 3 'Efavirenz on F' -37.2% (-21.8 to -51.9); control stream THETA(15) = 0.604936 (-39.5%)
    cov_form_isoniazid_adult_fdc_fdepot <- -0.339
    label("Fractional change in bioavailability with the McLeod's adult fixed-dose combination (unitless)") # Table 3 'Formulation on F' -33.9% (-20.0 to -46.5), footnote 3; control stream THETA(16) = 0.626442 (-37.4%)
    cov_study_dndi_iov_fdepot <- 1.76
    label("Fold scaling of the occasion deviate on bioavailability in the DNDi study (unitless)") # Table 3 'Study or site on BOV on F' 1.76 (1.45-2.11), footnote 'for the DNDi study'; control stream THETA(21) = 1.76164

    # Random effects: Table 3 percentages are omega standard deviations on
    # the log scale (S1 Text $OMEGA 0.0744763 -> 27.3%, 0.672536 -> 82.0%);
    # variances are (Table 3 %/100)^2.
    etalcl ~ 0.074529 # Table 3 BSV CL 27.3% (23.2-31.5); 0.273^2
    etalvc ~ 0.046225 # Table 3 BSV V 21.5% (17.0-25.1); 0.215^2
    etaiov_fdepot_1 ~ 0.200704 # Table 3 BOV F 44.8% (40.9-52.0); 0.448^2
    etaiov_fdepot_2 ~ fix(0.200704) # control stream $OMEGA BLOCK(1) SAME
    etaiov_fdepot_3 ~ fix(0.200704) # control stream $OMEGA BLOCK(1) SAME
    etaiov_fdepot_4 ~ fix(0.200704) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_1 ~ 0.6724 # Table 3 BOV Ka 82.0% (65.0-98.2); 0.820^2
    etaiov_ka_2 ~ fix(0.6724) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_3 ~ fix(0.6724) # control stream $OMEGA BLOCK(1) SAME
    etaiov_ka_4 ~ fix(0.6724) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_1 ~ 0.659344 # Table 3 BOV MTT 81.2% (70.3-94.6); 0.812^2
    etaiov_mtt_2 ~ fix(0.659344) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_3 ~ fix(0.659344) # control stream $OMEGA BLOCK(1) SAME
    etaiov_mtt_4 ~ fix(0.659344) # control stream $OMEGA BLOCK(1) SAME

    # Control stream $ERROR: PROP = IPRED*THETA(7); ADD = THETA(8) +
    # 0.2*LLOQ with THETA(8) = 0 FIX and LLOQ = 0.0977 mg/L (DATiC);
    # W = SQRT(ADD**2 + PROP**2).
    propSd <- 0.142
    label("Proportional residual error (fraction)") # Table 3 proportional error 14.2% (13.5-14.9); control stream THETA(7) = 0.142232
    addSd <- fixed(0.0195)
    label("Additive residual error (mg/L)") # Table 3 additive error 0.0195 FIXED (= 0.2 x 0.0977 mg/L LLOQ)
  })
  model({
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

    agem <- AGE * 12
    pma <- agem + 9

    tm50_cl <- exp(ltmat50)
    hill_cl <- exp(lhill_cl)
    mat_cl <- pma^hill_cl / (pma^hill_cl + tm50_cl^hill_cl)

    # NAT2 phenotype selects one of three typical clearances (the control
    # stream's NAT2_MIX branches).
    nat2_int <- (1 - NAT2_SLOW) * (1 - NAT2_RAPID)
    lcl_typ <- NAT2_SLOW * lcl_slow + nat2_int * lcl_int + NAT2_RAPID * lcl_rapid

    # Bioavailability: linear in postnatal age up to age_hinge months, then 1.
    age_hinge <- exp(lage_hinge)
    f_age <- 1
    if (agem < age_hinge) {
      f_age <- fdepot_pna0 + (1 - fdepot_pna0) / age_hinge * agem
    }
    f_cov <- (1 + cov_efv_fdepot * CONMED_EFV) *
      (1 + cov_form_isoniazid_adult_fdc_fdepot * FORM_ISONIAZID_ADULT_FDC) *
      (1 + cov_lopinavir_simultaneous_fdepot * CONMED_LOPINAVIR_SIMULTANEOUS)
    # The DNDi occasion deviate on F is scaled by cov_study_dndi_iov_fdepot
    # (control stream BOVBIO_DN = BOVBIO*THETA(21)).
    iov_fdepot_scaled <- iov_fdepot * cov_study_dndi_iov_fdepot^STUDY_DNDI
    fdepot <- exp(lfdepot + iov_fdepot_scaled) * f_age * f_cov

    cl <- exp(lcl_typ + etalcl) * (WT / 14)^cov_wt_cl * mat_cl
    vc <- exp(lvc + etalvc) * (WT / 14)^cov_wt_vc
    q <- exp(lq) * (WT / 14)^cov_wt_cl
    vp <- exp(lvp) * (WT / 14)^cov_wt_vc
    ka <- exp(lka + iov_ka)
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)

    ktr <- (ntr + 1) / mtt
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Eleven transit compartments (control stream TRANSIT1-TRANSIT11, all
    # at KTR), then the absorption compartment emptying at KA.
    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(transit3) <- ktr * transit2 - ktr * transit3
    d/dt(transit4) <- ktr * transit3 - ktr * transit4
    d/dt(transit5) <- ktr * transit4 - ktr * transit5
    d/dt(transit6) <- ktr * transit5 - ktr * transit6
    d/dt(transit7) <- ktr * transit6 - ktr * transit7
    d/dt(transit8) <- ktr * transit7 - ktr * transit8
    d/dt(transit9) <- ktr * transit8 - ktr * transit9
    d/dt(transit10) <- ktr * transit9 - ktr * transit10
    d/dt(transit11) <- ktr * transit10 - ktr * transit11
    d/dt(depot) <- ktr * transit11 - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # The dose enters TRANSIT1 with F1 = BIO.
    f(transit1) <- fdepot

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
