Adehin_2026_artesunate <- function() {
  description <- paste(
    "Joint parent-metabolite population PK model of intravenous and rectal",
    "artesunate (ARS) and its active metabolite dihydroartemisinin (DHA) in 82",
    "African children with severe falciparum malaria (Adehin 2026), with the",
    "borrowed Lohy Das 2018 parasite-killing layer the authors attached for",
    "simulation. ARS: rectal depot with logit-normal bioavailability and one",
    "transit compartment, two-compartment disposition, complete conversion of",
    "ARS clearance into DHA. DHA: two-compartment disposition. Allometric",
    "body-weight scaling (70 kg; exponents 0.75 on clearances and 1 on",
    "volumes) and a fixed exponential UGT maturation of DHA clearance with",
    "age. PD: a DHA effect compartment drives Emax killing of an",
    "artemisinin-sensitive and an artemisinin-resistant parasite population,",
    "each growing tenfold per 48 h cycle and expressed as a fraction of the",
    "admission biomass. Doses in nmol of artesunate, concentrations in nmol/L."
  )
  reference <- paste(
    "Adehin A, Onyamboko MA, Fanello C, White NJ, Day NP, Hoglund RM,",
    "Tarning J (2026). Pharmacometric evaluation of pre-referral rectal",
    "artesunate in children with severe malaria. Br J Clin Pharmacol.",
    "doi:10.1002/bcp.70723. Pharmacodynamic parameters from Lohy Das JP,",
    "Kyaw MP, Nyunt MH, et al. (2018). Population pharmacokinetic and",
    "pharmacodynamic properties of artesunate in patients with artemisinin",
    "sensitive and resistant infections in Southern Myanmar. Malar J",
    "17:126. doi:10.1186/s12936-018-2278-5."
  )
  vignette <- "Adehin_2026_artesunate"
  units <- list(time = "h", dosing = "nmol", concentration = "nmol/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling of all clearances (exponent 0.75) and volumes",
        "(exponent 1.0), both fixed, centred on 70 kg (Methods; supplement",
        "NONMEM code MEDIAN_WT = 70). Also enters the DHA maturation",
        "expression (supplement NONMEM code LTVCLM). Baseline value."
      ),
      source_name = "WT"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives the fixed exponential UGT maturation of DHA clearance taken",
        "from Jamsen 2011, whose rate 0.082 is per month of age. The printed",
        "NONMEM code writes EXP(-0.082*AGE) without stating the unit of AGE;",
        "model() converts years to months (AGE * 12), which reproduces the",
        "published intravenous DHA AUC (see the vignette)."
      ),
      source_name = "AGE"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "artesunate", units = "nmol", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "artesunate", units = "nmol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artesunate", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "artesunate", units = "nmol", specimen = "plasma", verified = TRUE),
    central_dihydroart = list(analyte = "dihydroartemisinin", units = "nmol", specimen = "plasma", verified = TRUE),
    peripheral1_dihydroart = list(analyte = "dihydroartemisinin", units = "nmol", specimen = "plasma", verified = TRUE),
    effect = list(analyte = "dihydroartemisinin", units = "nmol/L", specimen = "not applicable", verified = TRUE),
    parasite_sensitive = list(
      analyte = "Plasmodium falciparum parasites, artemisinin-sensitive",
      units = "fraction of admission biomass",
      specimen = "not applicable",
      verified = TRUE
    ),
    parasite_resistant = list(
      analyte = "Plasmodium falciparum parasites, artemisinin-resistant",
      units = "fraction of admission biomass",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 82L,
    n_studies = 1L,
    age_range = "children; median 4 years (IQR 2-8)",
    age_median = "4 years",
    weight_range = "6.0-34.0 kg by enrolment strata (median 15, IQR 12-25)",
    weight_median = "15 kg",
    sex_female_pct = 50,
    race_ethnicity = "Black African (Democratic Republic of Congo)",
    disease_state = paste(
      "Severe falciparum malaria (RDT-confirmed); 79% prostration, 78%",
      "respiratory distress, 31% haemoglobin < 5 g/dL, 17% coma; median",
      "haematocrit 0.19, median parasite density 72,534/uL, median plasma",
      "PfHRP2 1469 ng/mL (Table 1)."
    ),
    dose_range = paste(
      "Randomized crossover: about 10 mg/kg rectal artesunate (100-mg",
      "suppositories) and 2.4 mg/kg intravenous artesunate 12 h apart, in",
      "either order; all children also received intravenous quinine."
    ),
    regions = "Kinshasa, Democratic Republic of Congo (2015)",
    notes = paste(
      "1687 ARS and 1687 DHA observations from 1684 samples; 34.6% of ARS",
      "and 17.2% of DHA observations below LLOQ (M3). The PD layer is not",
      "fitted to these children: its parameters are fixed from Lohy Das",
      "2018 (adults with uncomplicated malaria, southern Myanmar)."
    )
  )

  ini({
    # Artesunate absorption (Adehin 2026 Table 2). The supplement NONMEM code
    # estimates F on the logit scale: BIO1 = LOG(TVF1/(1-TVF1)), F1 =
    # 1/(1+EXP(-(BIO1 + ETA(4)))).
    logitfdepot <- logit(0.195)
    label("Logit of rectal artesunate bioavailability, F_RC = 19.5% (unitless)") # Table 2 'F RC (%)' = 19.5 (RSE 16.4%)
    lmtt <- log(1.1)
    label("Mean transit time of rectal absorption, one transit compartment (h)") # Table 2 'MTT (h)' = 1.1 (RSE 6.5%)

    # Artesunate disposition at 70 kg (Table 2). Q and Vp were estimated from
    # the intravenous-first children (Table S1) and fixed (Table 2 footnote a;
    # supplement $THETA 2.7 FIX and 2.64 FIX on the log scale).
    lcl <- log(270.4)
    label("Artesunate clearance, all converted to DHA, at 70 kg (L/h)") # Table 2 'CLARS (L/h)' = 270.4 (RSE 6.9%)
    lvc <- log(39.7)
    label("Artesunate central volume at 70 kg (L)") # Table 2 'VCentral (ARS) (L)' = 39.7 (RSE 11.3%)
    lq <- fixed(log(14.0))
    label("Artesunate intercompartmental clearance at 70 kg (L/h)") # Table 2 'QARS (L/h)' = 14.0 fixed; Table S1 14.0
    lvp <- fixed(log(14.9))
    label("Artesunate peripheral volume at 70 kg (L)") # Table 2 'VPeripheral (ARS) (L)' = 14.9 fixed; Table S1 14.9

    # Dihydroartemisinin disposition at 70 kg, mature (Table 2).
    lcl_dihydroart <- log(85.6)
    label("DHA clearance at 70 kg, fully matured (L/h)") # Table 2 'CLDHA (L/h)' = 85.6 (RSE 5.5%)
    lvc_dihydroart <- log(71.5)
    label("DHA central volume at 70 kg (L)") # Table 2 'VCentral (DHA) (L)' = 71.5 (RSE 6.1%)
    lq_dihydroart <- log(4.1)
    label("DHA intercompartmental clearance at 70 kg (L/h)") # Table 2 'QDHA (L/h)' = 4.1 (RSE 16.3%)
    lvp_dihydroart <- log(13.3)
    label("DHA peripheral volume at 70 kg (L)") # Table 2 'VPeripheral (DHA) (L)' = 13.3 (RSE 27.9%)

    # Fixed allometric exponents (Methods; supplement NONMEM code).
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on clearances (unitless)") # Methods: exponent 0.75; NONMEM 0.75*LOG(WT/MEDIAN_WT)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volumes (unitless)") # Methods: exponent 1.0; NONMEM 1.00*LOG(WT/MEDIAN_WT)

    # Fixed UGT maturation of DHA clearance (Methods, after Jamsen 2011;
    # supplement NONMEM LTVCLM: (WT/70)^0.75/3.1*EXP(-0.082*AGE) +
    # (WT/70)^0.75*(1 - EXP(-0.082*AGE))).
    cl_pna_famp_dihydroart <- fixed(1 / 3.1 - 1)
    label("Fractional difference of DHA clearance at birth from mature clearance (unitless)") # NONMEM LTVCLM: CL/3.1 at age 0 -> 1/3.1 - 1 = -0.677
    lcl_pna_kdes_dihydroart <- fixed(log(0.082))
    label("Rate of DHA clearance maturation with age (1/month)") # NONMEM LTVCLM: EXP(-0.082*AGE); Jamsen 2011 rate per month of age

    # Pharmacodynamics, fixed from Lohy Das 2018 Table 2 (Adehin 2026 Methods
    # and Simulations; EC50 restated as 8.63 ng/mL = 30.4 nM DHA). Mixture
    # class 1 is the artemisinin-sensitive and class 2 the artemisinin-resistant
    # parasite population, as in Lohy Das 2018 Eq. 6.
    lkgrow <- fixed(log(log(10) / 48))
    label("First-order parasite growth rate, tenfold per 48 h cycle (1/h)") # Lohy Das 2018 Table 2 'KGROWTH (48 h-1)' = 10 fix
    lke0 <- fixed(log(0.123))
    label("Effect-compartment equilibration rate constant (1/h)") # Lohy Das 2018 Table 2 'ke0 (h-1)' = 0.123
    lec50 <- fixed(log(30.4))
    label("DHA effect-site concentration giving half-maximal killing (nmol/L)") # Lohy Das 2018 Table 2 'EC50 (nM)' = 30.4; Adehin 2026 '8.63 ng/mL'
    lemax_mix1 <- fixed(log(0.268))
    label("Maximum killing rate, artemisinin-sensitive parasites (1/h)") # Lohy Das 2018 Table 2 'EmaxS (h-1)' = 0.268
    lemax_mix2 <- fixed(log(0.155))
    label("Maximum killing rate, artemisinin-resistant parasites (1/h)") # Lohy Das 2018 Table 2 'EmaxR (h-1)' = 0.155

    # Between-subject variability, variances (Table 2). Variances printed as
    # 0.0225 fixed are retained as fixed, as in the supplement $OMEGA.
    etalogitfdepot ~ 2.82 # Table 2 'F RC' BSV variance 2.82 (RSE 26.0%), logit scale
    etalmtt ~ 0.35 # Table 2 'MTT' BSV variance 0.35 (RSE 21.1%)
    etalcl ~ 0.25 # Table 2 'CLARS' BSV variance 0.25 (RSE 38.0%)
    etalvc ~ fixed(0.0225) # Table 2 'VCentral (ARS)' BSV 0.0225, not estimated
    etalq ~ fixed(0.0225) # Table 2 'QARS' BSV 0.0225, not estimated
    etalvp ~ fixed(0.0225) # Table 2 'VPeripheral (ARS)' BSV 0.0225, not estimated
    etalcl_dihydroart ~ 0.135 # Table 2 'CLDHA' BSV variance 0.135 (RSE 23.0%)
    etalvc_dihydroart ~ fixed(0.0225) # Table 2 'VCentral (DHA)' BSV 0.0225, not estimated
    etalq_dihydroart ~ fixed(0.0225) # Table 2 'QDHA' BSV 0.0225, not estimated
    etalvp_dihydroart ~ 0.679 # Table 2 'VPeripheral (DHA)' BSV variance 0.679 (RSE 66.5%)

    # Residual error: additive on log-transformed concentrations (Methods),
    # printed as standard deviations (Table 2).
    expSd <- 1.4
    label("Residual SD of log artesunate concentration (unitless)") # Table 2 'sigma ARS' = 1.4 (RSE 8.6%)
    expSd_dihydroart <- 0.6
    label("Residual SD of log DHA concentration (unitless)") # Table 2 'sigma DHA' = 0.6 (RSE 6.8%)
  })

  model({
    # Allometric size factors (70 kg reference) and DHA maturation, age in
    # months for the per-month Jamsen 2011 rate.
    size_cl <- (WT / 70)^cov_wt_cl
    size_v <- (WT / 70)^cov_wt_vc
    age_mo <- AGE * 12
    mat_cl_dihydroart <- 1 + cl_pna_famp_dihydroart * exp(-exp(lcl_pna_kdes_dihydroart) * age_mo)

    fdepot <- expit(logitfdepot + etalogitfdepot)
    mtt <- exp(lmtt + etalmtt)
    cl <- exp(lcl + etalcl) * size_cl
    vc <- exp(lvc + etalvc) * size_v
    q <- exp(lq + etalq) * size_cl
    vp <- exp(lvp + etalvp) * size_v
    cl_dihydroart <- exp(lcl_dihydroart + etalcl_dihydroart) * size_cl * mat_cl_dihydroart
    vc_dihydroart <- exp(lvc_dihydroart + etalvc_dihydroart) * size_v
    q_dihydroart <- exp(lq_dihydroart + etalq_dihydroart) * size_cl
    vp_dihydroart <- exp(lvp_dihydroart + etalvp_dihydroart) * size_v

    # One transit compartment: NONMEM K16 = K62 = (N + 1)/MTT with N = 1.
    ktr <- 2 / mtt
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_dihydroart <- cl_dihydroart / vc_dihydroart
    k12_dihydroart <- q_dihydroart / vc_dihydroart
    k21_dihydroart <- q_dihydroart / vp_dihydroart

    kgrowth <- exp(lkgrow)
    ke0 <- exp(lke0)
    ec50 <- exp(lec50)
    emax_mix1 <- exp(lemax_mix1)
    emax_mix2 <- exp(lemax_mix2)

    # Rectal doses go to depot, intravenous doses to central. All artesunate
    # clearance forms DHA (molar amounts, so no mass conversion).
    d/dt(depot) <- -ktr * depot
    d/dt(transit1) <- ktr * depot - ktr * transit1
    d/dt(central) <- ktr * transit1 - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_dihydroart) <- kel * central - kel_dihydroart * central_dihydroart -
      k12_dihydroart * central_dihydroart + k21_dihydroart * peripheral1_dihydroart
    d/dt(peripheral1_dihydroart) <- k12_dihydroart * central_dihydroart - k21_dihydroart * peripheral1_dihydroart

    f(depot) <- fdepot

    Cc <- central / vc
    Cc_dihydroart <- central_dihydroart / vc_dihydroart

    # Lohy Das 2018: DHA effect compartment, KILL = Emax * Ce / (EC50 + Ce)
    # (Eq. 5), first-order growth. Both parasite populations start at 1, the
    # admission biomass, so each state is the surviving fraction.
    d/dt(effect) <- ke0 * (Cc_dihydroart - effect)
    kill_mix1 <- emax_mix1 * effect / (ec50 + effect)
    kill_mix2 <- emax_mix2 * effect / (ec50 + effect)
    d/dt(parasite_sensitive) <- (kgrowth - kill_mix1) * parasite_sensitive
    d/dt(parasite_resistant) <- (kgrowth - kill_mix2) * parasite_resistant
    parasite_sensitive(0) <- 1
    parasite_resistant(0) <- 1

    Cc ~ lnorm(expSd)
    Cc_dihydroart ~ lnorm(expSd_dihydroart)
  })
}
