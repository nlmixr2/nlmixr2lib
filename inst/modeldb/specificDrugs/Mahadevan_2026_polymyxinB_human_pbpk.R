Mahadevan_2026_polymyxinB_human_pbpk <- function() {
  description <- "PBPK (whole-body, NONMEM-structured, human translation). Polymyxin B (PMB) disposition in adults after intravenous and nebulized (inhaled) administration -- the human model of Mahadevan 2026, scaled from the rabbit PBPK (see Mahadevan_2026_polymyxinB_rabbit_pbpk). The eighteen-state structure (venous and arterial blood, eight perfusion-limited organs plus a lumped remainder, a permeability-limited epithelial-lining-fluid (ELF) compartment, and a four-state kidney) is identical to the rabbit model; only the inputs differ. Organ volumes and blood/plasma flows are computed per subject from sex, age, body weight and height via published morphometric equations (Supplementary Table S4); cardiac output is corrected to plasma flow with hematocrit. Drug-specific partition coefficients and permeabilities are fixed to the rabbit estimates; plasma clearance is allometrically scaled from the rabbit (CLp = 0.184 * (WT/3.2)^0.75 L/h, i.e. 1.97 L/h at 75.7 kg), and the lung unbound-Kp scalar and the ELF mucociliary clearance were re-optimized to human IV + nebulized ELF data (SKpu,lun,IT = 0.25, ClELF = 0.001 L/h). Renal filtration is driven by the subject's creatinine clearance (CRCL). The model reproduced IV plasma PK within two-fold (GMFE 1.39 for AUC, 1.25 for Cmax, n=17). Deterministic typical-value simulator: no between-subject random effects are encoded; the paper's 30% parameter variability in the population simulations is applied externally (see the vignette)."
  reference <- paste(
    "Mahadevan R, Yeshwante S, Sharma R, Valle Q, Cheng C, Sellers RS,",
    "Ramirez MS, Li J, Zhou QT, D'Argenio DZ, Rao GG. (2026).",
    "Physiologically Based Pharmacokinetic Modeling of Inhaled Polymyxin B:",
    "From Rabbit Optimization to Human Predictions.",
    "Pharm Res. doi:10.1007/s11095-026-04194-1. PMID 42754780. PMCID PMC13736267.",
    "Structure and ODEs shared with the rabbit model (Supplementary 'RABBIT PBPK NONMEM MODEL CODE').",
    "Human physiology equations: Supplementary Table S4. Interspecies scaling and re-optimized",
    "lung parameters: Results 'PBPK Model Translation to Humans' and Supplementary Table S3.",
    sep = " "
  )
  vignette <- "Mahadevan_2026_polymyxinB"

  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L",
    amount = "mg",
    weight = "kg"
  )

  # IV doses enter venous blood; nebulized (inhaled) doses enter `a_elf`. There
  # is no SC arm in humans, so the rabbit model's first-order depot is omitted.
  dosing <- c("a_venous", "a_elf")

  paper_specific_compartment_pattern <- "^a_"

  paper_specific_parameters <- c(
    "k_binding_kidney",
    "kunbind",
    "sa_kid",
    "sa_lung",
    "skp_lung",
    "skpu_lung"
  )

  compartmentData <- list(
    a_venous = list(analyte = "polymyxin B", units = "mg", specimen = "plasma", verified = TRUE),
    a_arterial = list(analyte = "polymyxin B", units = "mg", specimen = "plasma", verified = TRUE),
    a_brain = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_heart = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_muscle = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_skin = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_adipose = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_gut = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_lung = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_liver = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_spleen = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_kidney_vascular = list(
      analyte = "polymyxin B (renal vascular sub-compartment)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney_tubule = list(
      analyte = "polymyxin B (renal tubular lumen / filtrate)",
      units = "mg",
      specimen = "urine",
      verified = TRUE
    ),
    a_kidney_ev = list(
      analyte = "polymyxin B (renal extravascular / interstitial-cellular space)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_kidney_bound = list(
      analyte = "polymyxin B (non-specifically bound renal deep pool)",
      units = "mg",
      specimen = "tissue",
      verified = TRUE
    ),
    a_rest = list(analyte = "polymyxin B", units = "mg", specimen = "tissue", verified = TRUE),
    a_elf = list(analyte = "polymyxin B", units = "mg", specimen = "epithelial lining fluid", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight; drives every organ-volume and blood-flow morphometric equation and the allometric scaling of plasma clearance.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 3.2 kg (rabbit) for the allometric CLp scaling CLp = 0.184 * (WT/3.2)^0.75. Simulated range 34-164 kg.",
      source_name = "Bodyweight"
    ),
    HT = list(
      description = "Body height; enters the Supplementary Table S4 organ-volume and blood-volume morphometric equations.",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Where height was not reported, Table S4 derives it from age and sex (male 175.32 + 0.1113*age - 0.0025*age^2; female 161.66 + 0.1319*age - 0.0027*age^2).",
      source_name = "Height"
    ),
    AGE = list(
      description = "Age; enters cardiac output (declines 0.01 per year above 20) and the muscle-volume equation.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Simulated range 16-94 years.",
      source_name = "Age"
    ),
    SEXF = list(
      description = "Sex indicator selecting the sex-specific Supplementary Table S4 physiology equations (hematocrit, organ volumes, blood volumes, blood-flow fractions).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "1 = female, 0 = male. Selects the female vs male morphometric and flow-fraction equations of Table S4.",
      source_name = "Sex"
    ),
    HCT = list(
      description = "Hematocrit; corrects cardiac output to plasma flow (plasma CO = cardiac output * (1 - HCT)) and defines the blood-to-plasma ratio of PMB (1 - HCT).",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table S4 defaults: male 0.43 (CV 6.5%), female 0.38 (CV 7.1%). Supply as a fraction (0-1).",
      source_name = "Hematocrit"
    ),
    CRCL = list(
      description = "Creatinine clearance, used as the glomerular filtration rate driving renal filtration of unbound PMB into the tubular lumen (model uses GFR = CRCL in L/h).",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Supplied in mL/min and converted internally to L/h (x 0.06). Simulated range 60-120 mL/min; Table S4 reference GFR 125 mL/min. Not BSA-normalized in this PBPK use.",
      source_name = "CrCl"
    ),
    FU = list(
      description = "Fraction of PMB unbound in plasma; scales the hepatic intrinsic-clearance and renal-filtration terms and defines the unbound ELF fraction.",
      units = "(fraction)",
      type = "continuous",
      reference_category = NULL,
      notes = "Table S2 default 0.42 (rabbit, assumed equal in humans). Reported human range 0.26-0.54 (individual) and 0.14-0.61 (population simulations). Supply as a fraction.",
      source_name = "fup"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 17L,
    n_studies = 5L,
    age_range = "16-94 years",
    weight_range = "34-164 kg (40-130 kg in the validation cohorts)",
    sex_female_pct = NA_real_,
    disease_state = "Healthy volunteers and critically ill patients with Gram-negative infection / pneumonia",
    dose_range = "IV 0.67-2.3 mg/kg or 40-150 mg q12h (1-6 h infusion); nebulized 25-50 mg q12h",
    regions = "Validated against five published clinical studies (Liu 2021, Hanafin 2023, Matcha 2026, Liu 2025, Li 2025)",
    notes = paste(
      "Human IV plasma validation n=17 (10 healthy + 7 critically ill); AUC GMFE 1.39, Cmax GMFE 1.25.",
      "Plasma clearance allometrically scaled from the rabbit (1.22-2.96 L/h across the cohort vs reported 0.49-4.24 L/h).",
      "Physiology computed per subject from sex, age, weight and height (Supplementary Table S4).",
      "Monte Carlo population simulations (n=1000) spanned CrCl 60-120 mL/min, age 16-94 years, body weight 34-164 kg",
      "with 30% variability applied to CLp, PSdiff, CLreab, Kbind, Kunbind, Kprem, the lung Kp scalars, PSlung and CLELF."
    )
  )

  ini({
    # ================================================================
    # Allometric scaling of plasma clearance from the rabbit base model.
    # CLp = clp_rabbit * (WT / wt_ref)^cov_wt_clp. 0.184 L/h at 3.2 kg gives
    # 1.97 L/h at 75.7 kg (Results 'PBPK Model Translation to Humans').
    # ================================================================
    cl_plasma_rabbit <- fixed(0.184); label("Rabbit reference plasma clearance for allometric scaling (L/h)")   # rabbit PBPK CLp = 0.184 L/h
    wt_ref <- fixed(3.2); label("Rabbit reference body weight for allometric scaling (kg)")                # rabbit reference weight 3.2 kg
    cov_wt_clp <- fixed(0.75); label("Allometric exponent on plasma clearance (unitless)")                  # standard 3/4-power allometry; Results: CLp allometrically scaled
    fe <- fixed(0.04); label("Fraction of dose excreted unchanged in urine (unitless)")                   # Table S2 fe = 0.04

    # ================================================================
    # Drug-specific parameters fixed to the rabbit PBPK estimates (Methods:
    # 'Kp and other drug-specific parameters were fixed to values derived from
    # the rabbit PBPK model'). Partition coefficients carried on the log scale.
    # ================================================================
    lkp_lung <- fixed(log(0.14112)); label("Lung:plasma partition coefficient, base (unitless)")          # rabbit PBPK Kp lung base 0.14112
    lkp_spleen <- fixed(log(0.08694)); label("Spleen:plasma partition coefficient (unitless)")            # rabbit PBPK Kp spleen 0.08694
    lkp_liver <- fixed(log(0.06762)); label("Liver:plasma partition coefficient (unitless)")              # rabbit PBPK Kp liver 0.06762
    lkp_brain <- fixed(log(0.06804)); label("Brain:plasma partition coefficient (unitless)")              # rabbit PBPK Kp brain 0.06804
    lkp_heart <- fixed(log(0.1344)); label("Heart:plasma partition coefficient (unitless)")               # rabbit PBPK Kp heart 0.1344
    lkp_skin <- fixed(log(0.16044)); label("Skin:plasma partition coefficient (unitless)")                # rabbit PBPK Kp skin 0.16044
    lkp_muscle <- fixed(log(0.04956)); label("Muscle:plasma partition coefficient (unitless)")            # rabbit PBPK Kp muscle 0.04956
    lkp_adipose <- fixed(log(0.0567)); label("Adipose:plasma partition coefficient (unitless)")           # rabbit PBPK Kp adipose 0.0567
    lkp_gut <- fixed(log(0.11844)); label("Gut:plasma partition coefficient (unitless)")                  # rabbit PBPK Kp GI 0.11844
    lkp_rest <- fixed(log(0.4)); label("Remainder-tissue:plasma partition coefficient (unitless)")        # rabbit PBPK Kprem 0.4 (fixed from rabbit in human run)

    k_binding_kidney <- fixed(0.091); label("Renal non-specific binding rate constant (1/h)")                        # rabbit Kbind 0.091
    kunbind <- fixed(0.0145); label("Renal non-specific unbinding rate constant (1/h)")                   # rabbit Kunbind 0.0145
    papp_lung <- fixed(9.33e-6); label("Apparent permeability in lung (cm/s)")                            # Table 1 Papplung 9.33e-6 (reference 43)
    papp_kid <- fixed(6.02e-7); label("Apparent permeability in kidney (cm/s)")                           # rabbit PBPK Pappkidney 6.02e-7 (Table 1)

    # Human physiology constants (Supplementary Table S4).
    sa_lung <- fixed(543400); label("Surface area of lung (cm^2)")                                        # Table S4 SAlung = 543400 cm^2
    sa_kid <- fixed(610700); label("Surface area of kidney proximal tubular cells (cm^2)")                # Table S4 SAkidney,PTC = 610700 cm^2
    q_urine <- fixed(1400); label("Urine flow (mL/day)")                                               # Table S4 Urine flow = 1400 mL/day
    v_elf <- fixed(0.025); label("Epithelial lining fluid volume (L)")                                    # Table S4 V ELF = 0.025 L (CV 20%)

    # ================================================================
    # Lung distribution scalars and mucociliary clearance. SKp,lun kept at the
    # rabbit IT estimate; SKpu,lun,IT and ClELF re-optimized to human IV +
    # nebulized ELF data (Results; Supplementary Table S3).
    # ClELF: Supplementary Table S3 gives 0.001 L/h (stated twice); the main
    # text Results prints 0.01 L/h. The supplement value is used here; see the
    # vignette Errata.
    # ================================================================
    skp_lung <- fixed(10.1); label("Scalar on the lung:plasma partition coefficient (unitless)")          # rabbit IT SKp,lun,IT = 10.1 (fixed from rabbit)
    skpu_lung <- fixed(0.25); label("Scalar on the unbound lung:plasma partition coefficient (unitless)")  # Results / Table S3: SKpu,lun,IT optimized to 0.25 in humans
    cl_elf <- fixed(0.001); label("Mucociliary clearance from ELF (L/h)")                                   # Table S3: ClELF optimized to 0.001 L/h (main text prints 0.01; see Errata)

    # ================================================================
    # Residual error. The rabbit IT combined-error variances (Table 1) are
    # carried as the human simulation residual; add()/prop() take SDs.
    # ================================================================
    addSd <- sqrt(2.04); label("Additive residual error (mg/L)")                                          # rabbit IT additive variance 2.04; SD = sqrt(2.04)
    propSd <- sqrt(0.33); label("Proportional residual error (fraction)")                                 # rabbit IT proportional variance 0.33; SD = sqrt(0.33)
  })

  model({
    # ================================================================
    # 1. Sex-specific body size (Supplementary Table S4). Height defaults from
    #    age/sex if not supplied, but the supplied HT covariate is used as-is.
    #    All volumes in L, BSA in m^2.
    # ================================================================
    bsa <- 0.007184 * HT^0.725 * WT^0.425

    if (SEXF == 1) {
      v_lung <- ((31.46 * (HT / 100) * WT^0.5 + 1.43 + 35.3 * (HT / 100) * WT^0.5 + 1.53) / 1000) / 1.05
      v_adipose <- (1.61 * WT) / (HT / 100) - 38.3
      v_heart <- ((124.13 * bsa^1.242) / 1000) / 1.05
      v_muscle <- (0.244 * WT + 7.8 * (HT / 100) - 0.098 * AGE - 3.3) / 1.04
      v_arterial <- (((35.5 * HT + 2.27 * WT - 3382) / 0.6178) / 1000) / 2
      v_venous <- (((35.5 * HT + 2.27 * WT - 3382) / 0.6178) / 1000) / 2
    } else {
      v_lung <- ((29.08 * (HT / 100) * WT^0.5 + 11.06 + 35.47 * (HT / 100) * WT^0.5 + 5.53) / 1000) / 1.05
      v_adipose <- (1.36 * WT) / (HT / 100) - 42
      v_heart <- ((155.18 * bsa^1.29) / 1000) / 1.05
      v_muscle <- (0.244 * WT + 7.8 * (HT / 100) - 0.098 * AGE + 3.3) / 1.04
      v_arterial <- (((13.1 * HT + 18.05 * WT - 480) / 0.5723) / 1000) / 2
      v_venous <- (((13.1 * HT + 18.05 * WT - 480) / 0.5723) / 1000) / 2
    }

    v_kidney <- ((15.4 + 2.04 * WT + 51.8 * (HT / 100)^2) / 1000) / 1.05
    v_kidney_vascular <- 0.054176 * v_kidney
    v_tubule <- 0.2 * v_kidney
    v_kidney_ev <- v_kidney - (v_kidney_vascular + v_tubule)
    v_skin <- (bsa / 1000) * 45.655 + (bsa / 1000) * 1240
    v_spleen <- (6.516 * WT^0.797) / 1000
    v_gut <- (0.021 * (WT - v_adipose * 0.92)) / 1.05
    v_brain <- (1.449 - 3.62 / WT) / 1.04
    v_liver <- ((1072.8 * bsa) - 345.7) / 1000
    v_rest <- WT - (v_venous + v_arterial + v_liver + v_gut + v_spleen + v_skin +
      v_muscle + v_kidney + v_heart + v_adipose + v_lung + v_brain)

    # ================================================================
    # 2. Cardiac output and sex-specific plasma flows (Table S4). Cardiac
    #    output (blood) is corrected to plasma flow with hematocrit.
    # ================================================================
    qco_blood <- bsa * 60 * (3 - 0.01 * (AGE - 20))
    co <- qco_blood * (1 - HCT)
    q_skin <- co * 0.05
    q_brain <- co * 0.12
    if (SEXF == 1) {
      q_adipose <- co * 0.085
      q_heart <- co * 0.05
      q_kidney <- co * 0.17
      q_muscle <- co * 0.12
      q_spleen <- co * 0.03
      q_gut <- co * 0.17
      q_liver_total <- co * 0.265
    } else {
      q_adipose <- co * 0.05
      q_heart <- co * 0.04
      q_kidney <- co * 0.19
      q_muscle <- co * 0.17
      q_spleen <- co * 0.02
      q_gut <- co * 0.15
      q_liver_total <- co * 0.235
    }
    # Total liver plasma flow is the hepatic-arterial plus the spleen and gut
    # venous inflows; the hepatic-artery component closes it.
    q_hepart <- q_liver_total - q_gut - q_spleen
    q_liver <- q_liver_total
    q_rest <- co - (q_muscle + q_kidney + q_heart + q_liver + q_brain + q_skin + q_adipose)
    q_lung <- co

    # ================================================================
    # 3. Partition coefficients, binding and clearances.
    # ================================================================
    kp_lung <- exp(lkp_lung) * skp_lung
    kpu_lung <- exp(lkp_lung) / FU * skpu_lung
    kp_spleen <- exp(lkp_spleen)
    kp_liver <- exp(lkp_liver)
    kp_brain <- exp(lkp_brain)
    kp_heart <- exp(lkp_heart)
    kp_skin <- exp(lkp_skin)
    kp_muscle <- exp(lkp_muscle)
    kp_adipose <- exp(lkp_adipose)
    kp_gut <- exp(lkp_gut)
    kp_rest <- exp(lkp_rest)

    fu_elf <- FU / (0.6 + 0.4 * FU)

    # Permeability-rate products with the human surface areas (L/h).
    pself <- papp_lung * sa_lung * 3.6
    psdiff <- papp_kid * sa_kid * 3.6

    # Allometrically scaled plasma clearance and derived hepatic / renal arms.
    clp <- cl_plasma_rabbit * (WT / wt_ref)^cov_wt_clp
    clh <- clp * (1 - fe)
    if (clh >= q_liver) {
      clint <- (0.99 * q_liver) * q_liver / ((q_liver - 0.99 * q_liver) * FU)
      clr <- clp - (clint * FU * q_liver / (clint * FU + q_liver))
    } else {
      clint <- clh * q_liver / ((q_liver - clh) * FU)
      clr <- clp * fe
    }
    # Glomerular filtration from the subject's creatinine clearance (mL/min -> L/h).
    gfr <- CRCL * 0.06
    clrpmb <- FU * gfr
    # Tubular reabsorption clearance = 9 * urine flow (Supplementary Eq. 1).
    clreab <- 9 * q_urine / 1000 / 24

    # ================================================================
    # 4. Tissue concentrations (mg/L).
    # ================================================================
    cven <- a_venous / v_venous
    cart <- a_arterial / v_arterial
    cbra <- a_brain / v_brain
    chrt <- a_heart / v_heart
    cmus <- a_muscle / v_muscle
    cskn <- a_skin / v_skin
    cadi <- a_adipose / v_adipose
    cgi <- a_gut / v_gut
    clun <- a_lung / v_lung
    cliv <- a_liver / v_liver
    cspl <- a_spleen / v_spleen
    ckidvas <- a_kidney_vascular / v_kidney_vascular
    ctub <- a_kidney_tubule / v_tubule
    ckidcel <- a_kidney_ev / v_kidney_ev
    crest <- a_rest / v_rest
    celf <- a_elf / v_elf

    # ================================================================
    # 5. ODE system -- identical structure to the rabbit model.
    # ================================================================
    d/dt(a_venous) <- q_liver * (cliv / kp_liver) + q_kidney * ckidvas +
      q_rest * (crest / kp_rest) + q_brain * (cbra / kp_brain) +
      q_heart * (chrt / kp_heart) + q_muscle * (cmus / kp_muscle) +
      q_skin * (cskn / kp_skin) + q_adipose * (cadi / kp_adipose) -
      q_lung * cven
    d/dt(a_arterial) <- q_lung * (clun / kp_lung) - q_lung * cart
    d/dt(a_brain) <- q_brain * cart - q_brain * (cbra / kp_brain)
    d/dt(a_heart) <- q_heart * cart - q_heart * (chrt / kp_heart)
    d/dt(a_muscle) <- q_muscle * cart - q_muscle * (cmus / kp_muscle)
    d/dt(a_skin) <- q_skin * cart - q_skin * (cskn / kp_skin)
    d/dt(a_adipose) <- q_adipose * cart - q_adipose * (cadi / kp_adipose)
    d/dt(a_gut) <- q_gut * cart - q_gut * (cgi / kp_gut)
    d/dt(a_lung) <- q_lung * cven - q_lung * (clun / kp_lung) -
      pself * (clun / kpu_lung) + pself * celf * fu_elf
    d/dt(a_liver) <- q_hepart * cart + q_spleen * (cspl / kp_spleen) +
      q_gut * (cgi / kp_gut) - q_liver * (cliv / kp_liver) -
      clint * FU * (cliv / kp_liver)
    d/dt(a_spleen) <- q_spleen * cart - q_spleen * (cspl / kp_spleen)
    d/dt(a_kidney_vascular) <- q_kidney * cart - clrpmb * ckidvas -
      q_kidney * ckidvas - psdiff * ckidvas + psdiff * ckidcel
    d/dt(a_kidney_tubule) <- clrpmb * ckidvas - clreab * ctub - clr * ctub
    d/dt(a_kidney_ev) <- clreab * ctub - k_binding_kidney * a_kidney_ev +
      kunbind * a_kidney_bound + psdiff * ckidvas - psdiff * ckidcel
    d/dt(a_kidney_bound) <- k_binding_kidney * a_kidney_ev - kunbind * a_kidney_bound
    d/dt(a_rest) <- q_rest * cart - q_rest * (crest / kp_rest)
    d/dt(a_elf) <- pself * (clun / kpu_lung) - pself * celf * fu_elf - cl_elf * celf

    # ================================================================
    # 6. Observations. Plasma (venous) is the error-bearing endpoint; ELF and
    #    tissue concentrations are derived outputs. Total kidney sums the four
    #    renal sub-states / V_kidney.
    # ================================================================
    Clung <- clun
    Cliver <- cliv
    Cspleen <- cspl
    Celf <- celf
    Ckidney <- (a_kidney_vascular + a_kidney_tubule + a_kidney_ev + a_kidney_bound) / v_kidney
    Cc <- cven
    Cc ~ add(addSd) + prop(propSd)
  })
}
