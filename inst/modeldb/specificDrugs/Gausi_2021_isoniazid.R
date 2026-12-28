Gausi_2021_isoniazid <- function() {
  description <- paste(
    "Two-compartment population PK model for oral isoniazid preventive",
    "therapy (300 mg daily) in pregnant and postpartum women living with HIV",
    "(Gausi 2021, IMPAACT P1078 TB APPRISE; n = 847), with first-pass",
    "extraction through a well-stirred liver. Absorption is a Savic transit",
    "chain (MTT 0.342 h, 48.4 transit compartments) feeding a first-order",
    "absorption compartment (ka 2.69 1/h). Intrinsic clearance depends on",
    "the NAT2 acetylator genotype (14.5, 38.5 and 72.3 L/h for slow,",
    "intermediate and rapid acetylators) and is 26.2% higher during",
    "pregnancy; hepatic plasma flow and the unbound fraction (0.95) are",
    "fixed. Clearances (CLint, Q, hepatic flow) scale allometrically with",
    "fat-free mass (reference 39 kg) and volumes with total body weight",
    "(reference 67 kg). Random effects are between-subject variability on",
    "intrinsic clearance and between-occasion (per-dose) variability on ka,",
    "MTT and pre-hepatic bioavailability.",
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
    depot = list(analyte = "isoniazid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isoniazid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "isoniazid", units = "mg", specimen = "tissue", verified = TRUE)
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
        "hepatic plasma flow (Results, 'Isoniazid pharmacokinetics: Covariate",
        "effects': fat-free mass replaced body weight for clearance but not",
        "volume parameters, dOFV -6.27). Table 2 footnote c: typical values",
        "reported for 39 kg, the median fat-free mass of the study",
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
        "peripheral volumes. Table 2 footnote d: typical values reported for",
        "67 kg, the median weight of the study population. Weight at the PK",
        "visit, so it differs between the pregnancy and postpartum visits",
        "(Table 1 medians 68 and 62 kg).",
        sep = " "
      ),
      source_name = "WT"
    ),
    NAT2_SLOW = list(
      description = "NAT2 slow-acetylator genotype indicator: 1 = slow, 0 = intermediate or rapid",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermediate or rapid); intermediate is the joint NAT2_SLOW = 0, NAT2_RAPID = 0 state",
      notes = paste(
        "Genotype from rs1801279 (NAT2*14), rs1801280 (NAT2*5), rs1799930",
        "(NAT2*6) and rs1799931 (NAT2*7): slow = homozygous variant at any of",
        "the four loci or heterozygous at two or more (Methods, 'Sample",
        "collection'). Selects the slow-acetylator intrinsic clearance",
        "(NAT2 genotype dOFV -273, 2 df). Participants with no genotype were",
        "assigned a phenotype by a mixture model whose mixing proportions",
        "are not reported, so the packaged model needs the genotype.",
        sep = " "
      ),
      source_name = "NAT2"
    ),
    NAT2_RAPID = list(
      description = "NAT2 rapid-acetylator genotype indicator: 1 = rapid, 0 = intermediate or slow",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (intermediate or slow); intermediate is the joint NAT2_SLOW = 0, NAT2_RAPID = 0 state",
      notes = paste(
        "Rapid = no variant allele at any of the four typed loci;",
        "intermediate = heterozygous at a single locus (Methods). Table S1:",
        "103 rapid (14%), 301 intermediate (42%) and 314 slow (44%) of the",
        "714 genotyped participants.",
        sep = " "
      ),
      source_name = "NAT2"
    ),
    PREG = list(
      description = "Pregnancy indicator: 1 = pregnant (antepartum PK visit), 0 = postpartum",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (postpartum, about 16 weeks after delivery)",
      notes = paste(
        "Time-varying within subject: PK was sampled at a pregnancy visit",
        "(28-40 weeks' gestation) and at week 16 postpartum (Methods,",
        "'Sample collection'). Fractional effect on intrinsic clearance,",
        "+26.2% during pregnancy (Table 2; dOFV -49.6, 1 df).",
        sep = " "
      ),
      source_name = "pregnancy status"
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
    CONMED_EFV = list(
      description = "Concomitant antiretroviral regimen (efavirenz, nevirapine, lopinavir/ritonavir or atazanavir/ritonavir)",
      units = "(binary)",
      type = "binary",
      notes = paste(
        "The ART regimen was tested on isoniazid clearance and not retained",
        "(dOFV -6.34, 3 df, P = 0.0964). 88% of participants were on",
        "efavirenz-based ART.",
        sep = " "
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 847L,
    n_studies = 1L,
    age_range = "18-45 years (median 29)",
    weight_range = "38-167 kg (median 68 pregnant, 62 postpartum)",
    ffm_reference = "39 kg (median fat-free mass of the study population)",
    sex_female_pct = 100,
    race_ethnicity = "Not reported by race; sites in sub-Saharan Africa, India, Thailand and Haiti",
    disease_state = "Women living with HIV on antiretroviral therapy receiving isoniazid preventive therapy, sampled during pregnancy and/or postpartum.",
    pregnancy = "PK visits in pregnancy (28-40 weeks' gestation) and at week 16 postpartum; 210 women contributed isoniazid profiles at both visits.",
    nat2_genotype = "Table S1, genotyped participants: 103 rapid (14%), 301 intermediate (42%), 314 slow (44%); 21% not genotyped (mixture model).",
    dose_range = "Isoniazid 300 mg orally once daily for 28 weeks, started in pregnancy (arm A) or at week 12 postpartum (arm B).",
    regions = "South Africa, Tanzania, Botswana, Zimbabwe, Uganda, India, Thailand, Haiti (13 sites)",
    co_medication = "Efavirenz 600 mg (748 women), nevirapine (80), lopinavir/ritonavir (17) or atazanavir/ritonavir (2) based ART.",
    notes = paste(
      "IMPAACT P1078 (TB APPRISE), a randomised, double-blind,",
      "placebo-controlled trial. 32 women had intensive sampling (pre-dose",
      "and 1, 2, 4, 6, 8 and 12 h; 300 observations) and 815 sparse sampling",
      "(at least 2 h post-dose; 1015 observations, 88 removed as outliers",
      "with |CWRES| >= 4). LC-MS/MS assay, calibration 0.105-25.0 mg/L; BLQ",
      "handled similarly to Beal M6. NONMEM 7.4.3.",
      sep = " "
    )
  )

  ini({
    # Typical values from Gausi 2021 Table 2, for a participant with
    # fat-free mass 39 kg (clearances, footnote c) and weight 67 kg
    # (volumes, footnote d).
    lclint_slow <- log(14.5)
    label("Intrinsic clearance in NAT2 slow acetylators at FFM 39 kg (L/h)")                  # Table 2 'CLint, L/hour, NAT2 slow' 14.5 (13.1-16.0)
    lclint_int <- log(38.5)
    label("Intrinsic clearance in NAT2 intermediate acetylators at FFM 39 kg (L/h)")          # Table 2 'CLint, L/hour, NAT2 intermediate' 38.5 (34.6-43.2)
    lclint_rapid <- log(72.3)
    label("Intrinsic clearance in NAT2 rapid acetylators at FFM 39 kg (L/h)")                 # Table 2 'CLint, L/hour, NAT2 rapid' 72.3 (61.5-86.7)
    lvc <- log(37.6)
    label("Central volume of distribution at WT 67 kg (L)")                                   # Table 2 'Vc, L' 37.6 (33.9-40.7)
    lvp <- log(13.3)
    label("Peripheral volume of distribution at WT 67 kg (L)")                                # Table 2 'Vp, L' 13.3 (10.5-16.9)
    lq <- log(3.32)
    label("Intercompartmental clearance at FFM 39 kg (L/h)")                                  # Table 2 'Q/F, L/hour' 3.32 (2.53-4.54)
    lka <- log(2.69)
    label("First-order absorption rate constant (1/h)")                                       # Table 2 'ka, 1/hour' 2.69 (1.91-3.51)
    lmtt <- log(0.342)
    label("Mean transit time of the Savic absorption chain (h)")                              # Table 2 'MTT, hours' 0.342 (0.209-0.459)
    lntr <- log(48.4)
    label("Number of transit compartments in the Savic chain (unitless)")                     # Table 2 'NN' 48.4 (22.2-83.8)
    lfdepot <- fixed(log(1))
    label("Pre-hepatic relative bioavailability (fraction)")                                  # Table 2 'Prehepatic relative bioavailability' 1 FIXED

    # Well-stirred liver constants. Table 2 prints the hepatic BLOOD flow
    # 'QH 90 FIXED'; Tables S2 and S3 state that the hepatic PLASMA flow
    # entering the well-stirred equations is 37.4 L/h for the typical
    # individual, scaled by fat-free mass, and their CLh, Eh and Fh columns
    # reproduce only with 37.4 (see the vignette).
    lq_liver <- fixed(log(37.4))
    label("Hepatic plasma flow at FFM 39 kg (L/h)")                                           # Table S2 footnote 'liver hepatic plasma flow (Qh) 37.4 L/h' (Table 2 'QH, L/hour' 90 FIXED is blood flow)
    fu <- fixed(0.95)
    label("Unbound fraction of isoniazid in plasma (fraction)")                               # Table 2 'fu, %' 95 FIXED; Methods 'fixed to ... 95%'

    cov_preg_clint <- 0.262
    label("Fractional increase in intrinsic clearance during pregnancy (fraction)")           # Table 2 'Pregnancy effect on CL, %' +26.2 (19.8-33.2)

    # Allometric exponents: the paper states allometric scaling on all
    # clearance and volume parameters (Methods, ref 27) without printing
    # the exponents; 0.75 and 1 are the theory-based values the same group
    # fixes.
    cov_ffm_cl <- fixed(0.75)
    label("Allometric exponent of fat-free mass on clearances and hepatic flow (unitless)")   # Methods 'Allometric scaling was applied on all clearance and volume of distribution parameters'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volumes (unitless)")                         # Methods 'Allometric scaling was applied on all clearance and volume of distribution parameters'

    # Table 2 footnote b: 'approximate percentage CV' of a log-normal
    # distribution, so each variance is (%CV / 100)^2.
    etalclint ~ 0.478864 # Table 2 BSV on CLint 69.2% (64.2-74.2), footnote e; 0.692^2

    # Between-occasion variability, each dose an occasion (Methods).
    etaiov_lka ~ 2.1025 | OCC      # Table 2 BOV on ka 145% (116-172), footnote f; 1.45^2
    etaiov_lmtt ~ 1.3456 | OCC     # Table 2 BOV on MTT 116% (98.7-150), footnote f; 1.16^2
    etaiov_lfdepot ~ 0.015129 | OCC # Table 2 BOV on prehepatic bioavailability 12.3% (8.20-15.7), footnote f; 0.123^2

    propSd <- 0.132
    label("Proportional residual error (fraction)")                                           # Table 2 'Proportional error, %' 13.2 (11.3-15.3)
    addSd <- 0.0378
    label("Additive residual error (mg/L)")                                                   # Table 2 'Additive error, mg/L' 0.0378 (0.0335-0.0449)
  })

  model({
    # NAT2 genotype selects one of three typical intrinsic clearances.
    nat2_int <- (1 - NAT2_SLOW) * (1 - NAT2_RAPID)
    lclint_typ <- NAT2_SLOW * lclint_slow + nat2_int * lclint_int + NAT2_RAPID * lclint_rapid

    clint <- exp(lclint_typ + etalclint) * (FFM / 39)^cov_ffm_cl * (1 + cov_preg_clint * PREG)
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
    # The liver has no volume of its own, as in the same group's isoniazid
    # models (Kengo_2024_isoniazid.R, Calderin_2025_isoniazid.R).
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
