Gausi_2021_efavirenz <- function() {
  description <- paste(
    "Two-compartment population PK model for oral efavirenz (600 mg daily)",
    "in pregnant and postpartum women living with HIV (Gausi 2021, IMPAACT",
    "P1078 TB APPRISE; n = 786), with first-pass extraction through a",
    "well-stirred liver. Absorption is a Savic transit chain (MTT 1.78 h,",
    "48.4 transit compartments) feeding a first-order absorption",
    "compartment (ka 1.75 1/h, fixed). Intrinsic clearance depends on the",
    "composite CYP2B6 genotype (2690, 1940 and 545 L/h for normal,",
    "intermediate and slow metabolizers), is 15.9% higher during pregnancy",
    "and is lower with concomitant isoniazid (by 6.87% in normal and 13.4%",
    "in intermediate and slow metabolizers); hepatic plasma flow and the",
    "unbound fraction (0.005) are fixed. Clearances (CLint, Q, hepatic",
    "flow) scale allometrically with fat-free mass (reference 39 kg) and",
    "volumes with total body weight (reference 67 kg). Random effects are",
    "between-subject variability on intrinsic clearance and",
    "between-occasion (per-dose) variability on ka, MTT and pre-hepatic",
    "bioavailability.",
    sep = " "
  )
  reference <- paste(
    "Gausi K, Wiesner L, Norman J, Wallis CL, Onyango-Makumbi C, Chipato T,",
    "Haas DW, Browning R, Chakhtoura N, Montepiedra G, Aaron L, McCarthy K,",
    "Bradford S, Vhembo T, Stranix-Chibanda L, Masheto GR, Violari A,",
    "Mmbaga BT, Aurpibul L, Bhosale R, Nevrekhar N, Rouzier V, Kabugho E,",
    "Mutambanengwe M, Chanaiwa V, Nyati M, Mhembere T, Tongprasert F,",
    "Hesseling A, Shin K, Zimmer B, Costello D, Jean-Philippe P, Sterling TR,",
    "Theron G, Weinberg A, Gupta A, Denti P; IMPAACT P1078 (TB APPRISE)",
    "Study Group Team.",
    "Pharmacokinetics and Drug-Drug Interactions of Isoniazid and Efavirenz",
    "in Pregnant Women Living With HIV in High TB Incidence Settings:",
    "Importance of Genotyping.",
    "Clin Pharmacol Ther. 2021;109(4):1034-1044.",
    "doi:10.1002/cpt.2044",
    sep = " "
  )
  vignette <- "Gausi_2021_isoniazid_efavirenz"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "efavirenz", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "efavirenz", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "efavirenz", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor (exponent 0.75) on every clearance",
        "parameter: intrinsic clearance, intercompartmental clearance and",
        "hepatic plasma flow (Results, 'Efavirenz pharmacokinetics: Covariate",
        "effects': fat-free mass instead of total body weight for clearance",
        "but not volume parameters, dOFV -12.5). Table 3 footnote c: typical",
        "values reported for 39 kg, the median fat-free mass of the study",
        "population. The paper does not print its FFM equation; the",
        "Janmahasatian formula is the one the same group uses in its sibling",
        "models (female form 9270 * WT / (8780 + 244 * BMI)).",
        sep = " "
      ),
      source_name = "FFM"
    ),
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size descriptor (exponent 1) on the central and",
        "peripheral volumes. Table 3 footnote d: typical values reported for",
        "67 kg, the median weight of the study population. Weight at the PK",
        "visit (Table 1 medians 67 kg pregnant, 61 kg postpartum).",
        sep = " "
      ),
      source_name = "WT"
    ),
    CYP2B6_IM = list(
      description = "CYP2B6 intermediate-metabolizer composite genotype indicator: 1 = intermediate, 0 = normal or slow",
      units = "(binary)",
      type = "binary",
      reference_category = "0; normal metabolizers are CYP2B6_IM = 0 and CYP2B6_PM = 0",
      notes = paste(
        "Gausi 2021 composite genotype over 15582C>T, 516G>T and 983T>C",
        "(Methods, 'Sample collection'): intermediate = 15582TT-516GG-983TT,",
        "15582CC-516GT-983TT, 15582CC-516GG-983CT, 15582CT-516GT-983TT or",
        "15582CT-516GG-983CT. Normal = 15582CC-516GG-983TT or",
        "15582CT-516GG-983TT. The 15582C>T variant extends the 516|983",
        "SNP-vector definition the register describes. Selects the",
        "intermediate-metabolizer intrinsic clearance (CYP2B6 genotype dOFV",
        "-399, 2 df) and the larger isoniazid interaction. Participants with",
        "no genotype were assigned a phenotype by a mixture model whose",
        "mixing proportions are not reported, so the packaged model needs",
        "the genotype.",
        sep = " "
      ),
      source_name = "CYP2B6"
    ),
    CYP2B6_PM = list(
      description = "CYP2B6 slow-metabolizer composite genotype indicator (ultra-slow pooled): 1 = slow, 0 = normal or intermediate",
      units = "(binary)",
      type = "binary",
      reference_category = "0; normal metabolizers are CYP2B6_IM = 0 and CYP2B6_PM = 0",
      notes = paste(
        "Gausi 2021 'slow metabolizer' = 15582CC-516TT-983TT,",
        "15582CC-516GT-983CT or 15582CC-516GG-983CC, each with or without",
        "the -48 variant (Methods). The 983CC carriers, called ultra-slow in",
        "Table 1 (3 participants), belong to the slow group by this",
        "definition and Table 3 estimates no separate ultra-slow clearance,",
        "so slow and ultra-slow are pooled as the register's CYP2B6_PM.",
        "Table S1: 197 normal (28%), 361 intermediate (51%), 154 slow (22%)",
        "and 2 ultra-slow of 714 genotyped participants.",
        sep = " "
      ),
      source_name = "CYP2B6"
    ),
    PREG = list(
      description = "Pregnancy indicator: 1 = pregnant (antepartum PK visit), 0 = postpartum",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (postpartum, about 16 weeks after delivery)",
      notes = paste(
        "Time-varying within subject: PK was sampled at a pregnancy visit",
        "(28-40 weeks' gestation) and at week 16 postpartum (Methods).",
        "Fractional effect on intrinsic clearance, +15.9% during pregnancy",
        "(Table 3; dOFV -75.5, 1 df).",
        sep = " "
      ),
      source_name = "pregnancy status"
    ),
    CONMED_ISONIAZID = list(
      description = "Concomitant isoniazid indicator: 1 = taking isoniazid 300 mg daily, 0 = not (placebo period)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no isoniazid)",
      notes = paste(
        "Time-varying within subject: the randomised arms took isoniazid",
        "either in pregnancy or from week 12 postpartum, so a woman's PK",
        "visits differ in isoniazid status. Fractional effect on intrinsic",
        "clearance that depends on CYP2B6 genotype: -6.87% in normal and",
        "-13.4% in intermediate and slow metabolizers, independent of",
        "pregnancy (Table 3; Results, dOFV -39.2, 2 df).",
        sep = " "
      ),
      source_name = "INH co-administration"
    ),
    OCC = list(
      description = "Dosing-occasion index: 1, 2, ... for the 1st, 2nd, ... dose",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Consumed by the ini() nesting syntax '<eta> ~ ... | OCC' for the",
        "between-occasion variability on ka, MTT and pre-hepatic",
        "bioavailability. The paper defines an occasion as each dose",
        "(Methods, 'Data analysis'), so OCC = k from the k-th dose up to the",
        "next one.",
        sep = " "
      ),
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    CYP2A6_IM = list(
      description = "CYP2A6 intermediate- or slow-metabolizer genotype",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "CYP2A6 genotype was tested on efavirenz clearance and",
        "bioavailability among CYP2B6 slow metabolizers and had no",
        "significant effect (Results).",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 786L,
    n_studies = 1L,
    age_range = "18-45 years (median 29)",
    weight_range = "37-164 kg (median 67 pregnant, 61 postpartum)",
    ffm_reference = "39 kg (median fat-free mass of the study population)",
    sex_female_pct = 100,
    race_ethnicity = "Not reported by race; sites in sub-Saharan Africa, India, Thailand and Haiti",
    disease_state = "Women living with HIV on efavirenz-based antiretroviral therapy, with or without isoniazid preventive therapy, sampled during pregnancy and/or postpartum.",
    pregnancy = "PK visits in pregnancy (28-40 weeks' gestation) and at week 16 postpartum; 596 women contributed efavirenz profiles at both visits.",
    cyp2b6_genotype = "Table S1, genotyped participants: 197 normal (28%), 361 intermediate (51%), 154 slow (22%), 2 ultra-slow; 22% not genotyped (mixture model).",
    dose_range = "Efavirenz 600 mg orally once daily, typically taken in the evening.",
    regions = "South Africa, Tanzania, Botswana, Zimbabwe, Uganda, India, Thailand, Haiti (13 sites)",
    co_medication = "Isoniazid 300 mg daily for 28 weeks, in pregnancy (arm A) or from week 12 postpartum (arm B); placebo otherwise.",
    notes = paste(
      "IMPAACT P1078 (TB APPRISE). 21 women had intensive sampling (266",
      "observations) and 765 sparse sampling (1363 observations, 15 removed",
      "as outliers with |CWRES| >= 4). Efavirenz dosing time was missing for",
      "32% of women at one or more visits and was imputed. LC-MS/MS assay,",
      "calibration 0.0195-20.0 mg/L. NONMEM 7.4.3.",
      sep = " "
    )
  )

  ini({
    # Typical values from Gausi 2021 Table 3, for a participant with
    # fat-free mass 39 kg (clearances, footnote c) and weight 67 kg
    # (volumes, footnote d).
    lclint <- log(2690)
    label("Intrinsic clearance in CYP2B6 normal metabolizers at FFM 39 kg (L/h)")             # Table 3 'CLint, L/hour, CYP2B6 normal' 2,690 (2,300-3,030)
    lclint_im <- log(1940)
    label("Intrinsic clearance in CYP2B6 intermediate metabolizers at FFM 39 kg (L/h)")       # Table 3 'CLint, L/hour, CYP2B6 intermediate' 1,940 (1,790-2,100)
    lclint_pm <- log(545)
    label("Intrinsic clearance in CYP2B6 slow metabolizers at FFM 39 kg (L/h)")               # Table 3 'CLint, L/hour, CYP2B6 slow' 545 (487-624)
    lvc <- log(135)
    label("Central volume of distribution at WT 67 kg (L)")                                   # Table 3 'Vc, L' 135 (109-165)
    lvp <- log(512)
    label("Peripheral volume of distribution at WT 67 kg (L)")                                # Table 3 'Vp, L' 512 (487-623)
    lq <- log(26.9)
    label("Intercompartmental clearance at FFM 39 kg (L/h)")                                  # Table 3 'Q/F, L/hour' 26.9 (19.8-36.5)
    lka <- fixed(log(1.75))
    label("First-order absorption rate constant (1/h)")                                       # Table 3 'Ka, 1/hour' 1.75 Fixed (from the intensive-data analysis, Results)
    lmtt <- log(1.78)
    label("Mean transit time of the Savic absorption chain (h)")                              # Table 3 'MTT, hour' 1.78 (1.20-2.39)
    lntr <- log(48.4)
    label("Number of transit compartments in the Savic chain (unitless)")                     # Table 3 'NN' 48.4 (11.3-64.7)
    lfdepot <- fixed(log(1))
    label("Pre-hepatic relative bioavailability (fraction)")                                  # Table 3 'Prehepatic relative bioavailability' 1 Fixed

    # Well-stirred liver constants. Table 3 prints the hepatic BLOOD flow
    # 'QH 90 Fixed'; Tables S2 and S3 state that the hepatic PLASMA flow
    # entering the well-stirred equations is 37.4 L/h for the typical
    # individual, scaled by fat-free mass, and their CLh, Eh and Fh columns
    # reproduce only with 37.4 (see the vignette).
    lq_liver <- fixed(log(37.4))
    label("Hepatic plasma flow at FFM 39 kg (L/h)")                                           # Table S3 footnote 'liver hepatic plasma flow (Qh) 37.4 L/h' (Table 3 'QH, L/hour' 90 Fixed is blood flow)
    fu <- fixed(0.005)
    label("Unbound fraction of efavirenz in plasma (fraction)")                               # Table 3 'fu, %' 0.5 Fixed; Methods 'fixed to 0.5%'

    cov_preg_clint <- 0.159
    label("Fractional increase in intrinsic clearance during pregnancy (fraction)")           # Table 3 'Pregnancy effect on CL, %' +15.9 (9.75 to 21.9)
    cov_conmed_isoniazid_clint <- -0.0687
    label("Fractional change in intrinsic clearance with isoniazid, CYP2B6 normal metabolizers (fraction)")           # Table 3 'INH effect on CL/F ... in CYP2B6 fast metabolizers, %' -6.87 (-12.1 to -1.13)
    cov_conmed_isoniazid_clint_impm <- -0.134
    label("Fractional change in intrinsic clearance with isoniazid, CYP2B6 intermediate and slow metabolizers (fraction)") # Table 3 'INH effect on CL/F ... in CYP2B6 intermediate and slow metabolizers, %' -13.4 (-17.3 to -9.06)

    # Allometric exponents: the paper states allometric scaling on all
    # clearance and volume parameters (Methods, ref 27) without printing
    # the exponents; 0.75 and 1 are the theory-based values the same group
    # fixes.
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on clearances and hepatic flow (unitless)")   # Methods 'Allometric scaling was applied on all clearance and volume of distribution parameters'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volumes (unitless)")                         # Methods 'Allometric scaling was applied on all clearance and volume of distribution parameters'

    # Table 3 footnote b: 'approximate percentage CV' of a log-normal
    # distribution, so each variance is (%CV / 100)^2.
    etalclint ~ 0.289444 # Table 3 BSV on CLint 53.8% (48.9-59.2), footnote e; 0.538^2

    # Between-occasion variability, each dose an occasion (Methods).
    etaiov_lka ~ 3.24 | OCC        # Table 3 BOV on Ka 180% (114.9-227), footnote f; 1.80^2
    etaiov_lmtt ~ 1.7161 | OCC     # Table 3 BOV on MTT 131% (103-166), footnote f; 1.31^2
    etaiov_lfdepot ~ 0.053824 | OCC # Table 3 BOV on prehepatic bioavailability 23.2% (20.7-26.1), footnote f; 0.232^2

    propSd <- 0.0691
    label("Proportional residual error (fraction)")                                           # Table 3 'Proportional error, %' 6.91 (4.72-9.45)
    addSd <- 0.353
    label("Additive residual error (mg/L)")                                                   # Table 3 'Additive error, mg/L' 0.353 (0.303-0.408)
  })

  model({
    # Composite CYP2B6 genotype selects one of three typical intrinsic
    # clearances; normal metabolizers are the joint CYP2B6_IM = 0,
    # CYP2B6_PM = 0 state.
    cyp2b6_nm <- (1 - CYP2B6_IM) * (1 - CYP2B6_PM)
    lclint_typ <- cyp2b6_nm * lclint + CYP2B6_IM * lclint_im + CYP2B6_PM * lclint_pm

    # Isoniazid lowers intrinsic clearance by a genotype-dependent fraction,
    # independent of pregnancy (Results). Both effects act on CLint, so each
    # moves the oral clearance CL/F = fu * CLint by exactly its printed
    # percentage.
    e_inh <- cyp2b6_nm * cov_conmed_isoniazid_clint + (CYP2B6_IM + CYP2B6_PM) * cov_conmed_isoniazid_clint_impm
    clint <- exp(lclint_typ + etalclint) * (FFM / 39)^cov_ffm_cl *
      (1 + cov_preg_clint * PREG) * (1 + e_inh * CONMED_ISONIAZID)
    vc <- exp(lvc) * (WT / 67)^cov_wt_vc
    vp <- exp(lvp) * (WT / 67)^cov_wt_vc
    q <- exp(lq) * (FFM / 39)^cov_ffm_cl
    q_liver <- exp(lq_liver) * (FFM / 39)^cov_ffm_cl
    ka <- exp(lka + etaiov_lka)
    mtt <- exp(lmtt + etaiov_lmtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + etaiov_lfdepot)

    # Well-stirred liver (Figure 2): eh = clint * fu / (clint * fu + qh).
    # Absorbed drug passes the liver once (fraction fh = 1 - eh reaches the
    # central compartment) and systemic drug is cleared at clh = qh * eh.
    # The liver has no volume of its own.
    eh <- (clint * fu) / (clint * fu + q_liver)
    fh <- 1 - eh
    clh <- q_liver * eh
    kel <- clh / vc
    k12 <- q / vc
    k21 <- q / vp

    # Savic transit chain in closed form, ktr = (ntr + 1) / mtt, driven by
    # the most recent dose amount and the time since it. The bolus into
    # depot is suppressed with f(depot) <- 0 so the chain is the only input.
    tdos <- tad(depot)
    ktr <- (ntr + 1) / mtt
    ktt <- ktr * tdos
    trin <- 0
    if (ktt > 0) {
      trin <- exp(log(fdepot * podo(depot) * ktr) - lgamma(ntr + 1) + ntr * log(ktt) - ktt)
    }

    d/dt(depot) <- trin - ka * depot
    d/dt(central) <- ka * depot * fh - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- 0

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
