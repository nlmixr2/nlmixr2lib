Back_2020_budesonide_formoterol <- function() {
  description <- paste(
    "Joint population PK / PD / clinical-outcome model of inhaled",
    "budesonide/formoterol (Symbicort 160/4.5 ug) in Korean adults with",
    "moderate persistent asthma (Back 2020). Each drug's inhaled dose splits",
    "into a fixed lung fraction absorbed first-order from a lung depot and a",
    "swallowed fraction absorbed first-order from the gut; budesonide has",
    "two-compartment and formoterol one-compartment disposition. The lung-depot",
    "amount divided by a 1.1 L lung volume drives two indirect-response models:",
    "budesonide inhibits the production of sputum eosinophil cationic protein",
    "(Imax) and formoterol stimulates the production of FEV1 percent predicted",
    "(Emax). The Asthma Control Test score is a linear disease-progression",
    "model, baseline minus a natural-progression slope in time plus symptomatic",
    "offsets proportional to the ECP decrease and the FEV1 increase. Imax and",
    "Emax are not reported by the paper: Imax is fixed at 1 and Emax was",
    "back-solved by the maintainers from the Figure 3D/3E VPC medians."
  )
  reference <- paste(
    "Back H-m, Lee JB, Kim A, Park S-J, Kim J, Chae J-w, Sheen SS, Kagan L,",
    "Park H-S, Ye Y-M, Yun H-y. Exposure-Response and Clinical Outcome",
    "Modeling of Inhaled Budesonide/Formoterol Combination in Asthma Patients.",
    "Pharmaceutics. 2020;12(4):336. doi:10.3390/pharmaceutics12040336."
  )
  vignette <- "Back_2020_budesonide_formoterol"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = paste(
      "ng/mL (Cc_budesonide, budesonide lung concentration, sputum eosinophil",
      "cationic protein); pg/mL (Cc_formoterol, formoterol lung concentration);",
      "% predicted (fev1pp); score points (asthma_control_test)"
    )
  )
  dosing <- c(
    "depot_lung_budesonide",
    "depot_oral_budesonide",
    "depot_lung_formoterol",
    "depot_oral_formoterol"
  )

  paper_specific_parameters <- c("cov_eosinophil_cationic_protein_sputum_asthma_control_test")

  compartmentData <- list(
    depot_lung_budesonide = list(
      analyte = "budesonide",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_oral_budesonide = list(
      analyte = "budesonide",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central_budesonide = list(analyte = "budesonide", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_budesonide = list(analyte = "budesonide", units = "ug", specimen = "tissue", verified = TRUE),
    depot_lung_formoterol = list(
      analyte = "formoterol",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    depot_oral_formoterol = list(
      analyte = "formoterol",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central_formoterol = list(analyte = "formoterol", units = "ug", specimen = "plasma", verified = TRUE),
    eosinophil_cationic_protein_sputum = list(
      analyte = "eosinophil cationic protein",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    ),
    fev1pp = list(
      analyte = "FEV1 percent predicted",
      units = "% predicted",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex, 1 = female",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened by stepwise covariate modelling (forward p < 0.05, backward p < 0.01) on every parameter; not retained (Back 2020 Methods 2.3.2, Results 3.2).",
      source_name = "sex"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not retained (Back 2020 Methods 2.3.2, Results 3.2).",
      source_name = "age"
    ),
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not retained (Back 2020 Methods 2.3.2, Results 3.2).",
      source_name = "weight"
    ),
    HT = list(
      description = "Height",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not retained (Back 2020 Methods 2.3.2, Results 3.2).",
      source_name = "height"
    ),
    T_DIAG_ASTHMA = list(
      description = "Time since asthma diagnosis (asthma duration)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened by stepwise covariate modelling; not retained (Back 2020 Methods 2.3.2, Results 3.2). Cohort mean 7.0 +/- 6.9 years (Table 1).",
      source_name = "asthma duration"
    ),
    SNP_ADRB2_RS1042713 = list(
      description = "ADRB2 Arg16Gly (rs1042713) genotype",
      units = "(categorical)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Arg/Arg, Arg/Gly or Gly/Gly (16 / 25 / 12 subjects, Table 1). Screened",
        "on every parameter by stepwise covariate modelling and not retained",
        "(Back 2020 Methods 2.3.2, Results 3.2), although the raw FEV1 and ACT",
        "changes differed between genotype groups (Results 3.1)."
      ),
      source_name = "ADRB2 Arg16Gly genotype"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 53L,
    n_studies = 1L,
    age_range = "20-68 years (mean 41 +/- 13)",
    weight_range = "mean 70 +/- 14 kg",
    height_range = "mean 168 +/- 9 cm",
    sex_female_pct = 38,
    race_ethnicity = "Korean (single-centre trial, Ajou University Hospital)",
    disease_state = paste(
      "Moderate persistent asthma on maintenance therapy; baseline FEV1",
      "85.1 +/- 13.8 % predicted (range 45.2-111.7), sputum ECP",
      "51.3 +/- 83.2 ug/L, ACT score 19.7 +/- 4.1 (Table 1)."
    ),
    dose_range = paste(
      "Budesonide/formoterol 160/4.5 ug per inhalation, 2 inhalations twice",
      "daily for 12 weeks after a 2-week run-in on budesonide 800 ug/day."
    ),
    regions = "Republic of Korea",
    notes = paste(
      "Open-label single-arm trial (AJIRB-CRO-08-163); ADRB2 Arg16Gly genotype",
      "Arg/Arg 16, Arg/Gly 25, Gly/Gly 12. Dense PK on days 1 and 7, troughs",
      "on days 3-5; spirometry and sputum biomarkers at weeks -2, 0, 1, 4, 8",
      "and 12; ACT at weeks 0, 1, 4, 8 and 12 (Methods 2.1-2.2)."
    )
  )

  paper_specific_compartments <- c("eosinophil_cationic_protein_sputum")

  ini({
    # Budesonide PK (Table 2). '#' footnote: estimated in the PK/PD model and
    # held fixed while the PK/PD/CO model was estimated. '*' = fixed by design.
    lka_lung_budesonide <- fixed(log(19.7)); label("Budesonide lung absorption rate constant, ka,Lung (1/h)") # Table 2: 19.7 1/h '*' fixed
    lka_oral_budesonide <- log(0.00076); label("Budesonide gut absorption rate constant, ka,Gut (1/h)") # Table 2: 0.00076 1/h (RSE 67.5%)
    lfdepot_lung_budesonide <- fixed(log(0.38)); label("Fraction of the inhaled budesonide dose deposited in the lung, FR (fraction)") # Table 2: FR 0.38 '*' fixed (product monograph)
    lcl_budesonide <- log(18.4); label("Budesonide clearance, CL (L/h)") # Table 2: 18.4 L/h (RSE 29.5%)
    lvc_budesonide <- log(216); label("Budesonide central volume, Vc (L)") # Table 2: 216 L (RSE 20.5%)
    lq_budesonide <- log(88.3); label("Budesonide intercompartmental clearance, Q (L/h)") # Table 2: 88.3 L/h (RSE 48%)
    lvp_budesonide <- log(106); label("Budesonide peripheral volume, Vp,BUD (L)") # Table 2: 106 L (RSE 37.2%)

    # Formoterol PK (Table 2)
    lka_lung_formoterol <- log(14.8); label("Formoterol lung absorption rate constant, ka,Lung (1/h)") # Table 2: 14.8 1/h (RSE 26.5%)
    lka_oral_formoterol <- log(0.0524); label("Formoterol gut absorption rate constant, ka,Gut (1/h)") # Table 2: 0.0524 1/h (RSE 52.0%)
    lfdepot_lung_formoterol <- fixed(log(0.385)); label("Fraction of the inhaled formoterol dose deposited in the lung, FR (fraction)") # Table 2: FR 0.385 '*' fixed (product monograph)
    lcl_formoterol <- log(292); label("Formoterol clearance, CL (L/h)") # Table 2: 292 L/h (RSE 16.0%)
    lvc_formoterol <- log(1250); label("Formoterol central volume, Vc (L)") # Table 2: 1250 L (RSE 12.0%)

    # Lung volume converting the lung-depot amount to a concentration
    lv_lung <- fixed(log(1.1)); label("Typical lung volume (L)") # Results 3.2: 'typical volume of the lung (1.1 L)'

    # Sputum ECP indirect response, budesonide inhibits kin (Methods 2.3.1, Table 2)
    lrbase_eosinophil_cationic_protein_sputum <- log(19.7); label("Baseline sputum eosinophil cationic protein, BASE (ng/mL)") # Table 2: 19.7 ng/mL (RSE 38.9%)
    lkout_eosinophil_cationic_protein_sputum <- log(0.00598); label("Sputum ECP loss rate constant, kout,sputumECP (1/h)") # Table 2: 0.00598 1/h (RSE 77.9%)
    lic50_eosinophil_cationic_protein_sputum <- fixed(log(0.025)); label("Budesonide lung concentration giving half-maximal inhibition, IC50 (ng/mL)") # Table 2: 0.025 ng/mL '*' fixed (literature)
    imax_eosinophil_cationic_protein_sputum <- fixed(1); label("Maximal fractional inhibition of sputum ECP production, Imax (fraction)") # NOT REPORTED in Table 2; fixed at 1 by the maintainers (natural bound of the inhibitory form; see vignette)

    # FEV1 % predicted indirect response, formoterol stimulates kin (Methods 2.3.1, Table 2)
    lrbase_fev1pp <- log(85.8); label("Baseline FEV1, BASE; percent of predicted (%)") # Table 2: 85.8% (RSE 2.0%)
    lkout_fev1pp <- log(0.000951); label("FEV1 loss rate constant, kout,FEV1 (1/h)") # Table 2: 0.000951 1/h (RSE 183%)
    lec50_fev1pp <- fixed(log(0.081)); label("Formoterol lung concentration giving half-maximal stimulation, EC50 (pg/mL)") # Table 2: 0.081 pg/mL '*' fixed (literature)
    emax_fev1pp <- fixed(0.86); label("Maximal fractional stimulation of FEV1 production, Emax (fraction)") # NOT REPORTED in Table 2; back-solved by the maintainers: weighted least squares of the typical-value ACT (Fig 3E, weeks 4/8/12) and FEV1 (Fig 3D, weeks 0.75/5) against the digitised VPC medians gave 0.864 (see vignette)

    # Asthma Control Test disease-progression model (Eq. 1, Table 2)
    lrbase_asthma_control_test <- fixed(log(19.70)); label("Baseline Asthma Control Test score, BASE_ACT; score points (unitless)") # Table 2: 19.70 '*' fixed
    slope_placebo_asthma_control_test <- fixed(-0.00083); label("Natural disease-progression slope of the ACT score, -alpha; score points per hour (1/h)") # Table 2: alpha 0.00083 '*' fixed (from literature placebo data); entered with a negative sign, ACT = BASE - alpha * time
    cov_eosinophil_cationic_protein_sputum_asthma_control_test <- 0.00008; label("ACT offset per unit decrease of sputum ECP from baseline, beta1; score points per ng/mL (mL/ng)") # Table 2: beta1 0.00008 (RSE 46.9%)
    cov_fev1pp_asthma_control_test <- 0.644; label("ACT offset per unit increase of FEV1 from baseline, beta2; score points per percent of predicted (1/%)") # Table 2: beta2 0.644 (RSE 80.9%)

    # IIV: Table 2 CV% converted with omega^2 = log(CV^2 + 1); NONMEM estimates, not the bootstrap ones
    etalvc_budesonide ~ 0.6262 # Table 2: budesonide Vc IIV 93.3% CV
    etalfdepot_lung_budesonide ~ fixed(0.003594) # Table 2: budesonide FR IIV 6% CV, marked '*' (product monograph)
    etalcl_formoterol ~ 0.6043 # Table 2: formoterol CL IIV 91.1% CV
    etalvc_formoterol ~ 0.5517 # Table 2: formoterol Vc IIV 85.8% CV
    etalrbase_eosinophil_cationic_protein_sputum ~ 0.8317 # Table 2: sputum ECP BASE IIV 113.9% CV
    etalkout_eosinophil_cationic_protein_sputum ~ 0.0998 # Table 2: sputum ECP kout IIV 32.4% CV
    etalrbase_fev1pp ~ 0.01650 # Table 2: FEV1 BASE IIV 12.9% CV
    etalkout_fev1pp ~ 0.8020 # Table 2: FEV1 kout IIV 110.9% CV
    etalrbase_asthma_control_test ~ 0.02196 # Table 2: BASE_ACT IIV 14.9% CV

    # Residual error (Table 2 'RV')
    propSd_budesonide <- 0.642; label("Proportional residual error, budesonide plasma concentration (fraction)") # Table 2: RV 64.2% (RSE 9.0%)
    propSd_formoterol <- 0.808; label("Proportional residual error, formoterol plasma concentration (fraction)") # Table 2: RV 80.8% (RSE 10.0%)
    propSd_eosinophil_cationic_protein_sputum <- 0.721; label("Proportional residual error, sputum ECP (fraction)") # Table 2: RV 72.1% (RSE 5.0%)
    propSd_fev1pp <- 0.0635; label("Proportional residual error, FEV1 (fraction)") # Table 2: RV 6.35% (RSE 8.0%)
    addSd_asthma_control_test <- 2.32; label("Additive residual error, ACT score; score points (unitless)") # Table 2: RV 2.32 (RSE 10.7%)
  })

  model({
    # Budesonide PK
    ka_lung_budesonide <- exp(lka_lung_budesonide)
    ka_oral_budesonide <- exp(lka_oral_budesonide)
    fdepot_lung_budesonide <- exp(lfdepot_lung_budesonide + etalfdepot_lung_budesonide)
    cl_budesonide <- exp(lcl_budesonide)
    vc_budesonide <- exp(lvc_budesonide + etalvc_budesonide)
    q_budesonide <- exp(lq_budesonide)
    vp_budesonide <- exp(lvp_budesonide)
    kel_budesonide <- cl_budesonide / vc_budesonide
    k12_budesonide <- q_budesonide / vc_budesonide
    k21_budesonide <- q_budesonide / vp_budesonide

    # Formoterol PK
    ka_lung_formoterol <- exp(lka_lung_formoterol)
    ka_oral_formoterol <- exp(lka_oral_formoterol)
    fdepot_lung_formoterol <- exp(lfdepot_lung_formoterol)
    cl_formoterol <- exp(lcl_formoterol + etalcl_formoterol)
    vc_formoterol <- exp(lvc_formoterol + etalvc_formoterol)
    kel_formoterol <- cl_formoterol / vc_formoterol

    v_lung <- exp(lv_lung)

    # PD and clinical-outcome parameters
    rbase_eosinophil_cationic_protein_sputum <- exp(lrbase_eosinophil_cationic_protein_sputum + etalrbase_eosinophil_cationic_protein_sputum)
    kout_eosinophil_cationic_protein_sputum <- exp(lkout_eosinophil_cationic_protein_sputum + etalkout_eosinophil_cationic_protein_sputum)
    kin_eosinophil_cationic_protein_sputum <- kout_eosinophil_cationic_protein_sputum * rbase_eosinophil_cationic_protein_sputum
    ic50_eosinophil_cationic_protein_sputum <- exp(lic50_eosinophil_cationic_protein_sputum)

    rbase_fev1pp <- exp(lrbase_fev1pp + etalrbase_fev1pp)
    kout_fev1pp <- exp(lkout_fev1pp + etalkout_fev1pp)
    kin_fev1pp <- kout_fev1pp * rbase_fev1pp
    ec50_fev1pp <- exp(lec50_fev1pp)

    rbase_asthma_control_test <- exp(lrbase_asthma_control_test + etalrbase_asthma_control_test)

    # Lung concentrations: lung-depot amount (ug) / 1.1 L. Budesonide ug/L =
    # ng/mL (units of IC50); formoterol x 1000 to pg/mL (units of EC50).
    c_lung_budesonide <- depot_lung_budesonide / v_lung
    c_lung_formoterol <- 1000 * depot_lung_formoterol / v_lung

    inh_eosinophil_cationic_protein_sputum <- imax_eosinophil_cationic_protein_sputum * c_lung_budesonide /
      (ic50_eosinophil_cationic_protein_sputum + c_lung_budesonide)
    stim_fev1pp <- emax_fev1pp * c_lung_formoterol / (ec50_fev1pp + c_lung_formoterol)

    d/dt(depot_lung_budesonide) <- -ka_lung_budesonide * depot_lung_budesonide
    d/dt(depot_oral_budesonide) <- -ka_oral_budesonide * depot_oral_budesonide
    d/dt(central_budesonide) <- ka_lung_budesonide * depot_lung_budesonide + ka_oral_budesonide * depot_oral_budesonide -
      kel_budesonide * central_budesonide - k12_budesonide * central_budesonide + k21_budesonide * peripheral1_budesonide
    d/dt(peripheral1_budesonide) <- k12_budesonide * central_budesonide - k21_budesonide * peripheral1_budesonide

    d/dt(depot_lung_formoterol) <- -ka_lung_formoterol * depot_lung_formoterol
    d/dt(depot_oral_formoterol) <- -ka_oral_formoterol * depot_oral_formoterol
    d/dt(central_formoterol) <- ka_lung_formoterol * depot_lung_formoterol + ka_oral_formoterol * depot_oral_formoterol -
      kel_formoterol * central_formoterol

    d/dt(eosinophil_cationic_protein_sputum) <- kin_eosinophil_cationic_protein_sputum * (1 - inh_eosinophil_cationic_protein_sputum) -
      kout_eosinophil_cationic_protein_sputum * eosinophil_cationic_protein_sputum
    eosinophil_cationic_protein_sputum(0) <- rbase_eosinophil_cationic_protein_sputum

    d/dt(fev1pp) <- kin_fev1pp * (1 + stim_fev1pp) - kout_fev1pp * fev1pp
    fev1pp(0) <- rbase_fev1pp

    # Each inhalation is given as two records with the same amt: one into the
    # lung depot (fraction FR) and one into the gut depot (fraction 1 - FR).
    f(depot_lung_budesonide) <- fdepot_lung_budesonide
    f(depot_oral_budesonide) <- 1 - fdepot_lung_budesonide
    f(depot_lung_formoterol) <- fdepot_lung_formoterol
    f(depot_oral_formoterol) <- 1 - fdepot_lung_formoterol

    # Budesonide ug/L = ng/mL; formoterol ug/L x 1000 = pg/mL
    Cc_budesonide <- central_budesonide / vc_budesonide
    Cc_formoterol <- 1000 * central_formoterol / vc_formoterol

    # Eq. 1; time is hours since the first dose of the active treatment period
    asthma_control_test <- rbase_asthma_control_test + slope_placebo_asthma_control_test * t +
      cov_eosinophil_cationic_protein_sputum_asthma_control_test * (rbase_eosinophil_cationic_protein_sputum - eosinophil_cationic_protein_sputum) +
      cov_fev1pp_asthma_control_test * (fev1pp - rbase_fev1pp)

    Cc_budesonide ~ prop(propSd_budesonide)
    Cc_formoterol ~ prop(propSd_formoterol)
    eosinophil_cationic_protein_sputum ~ prop(propSd_eosinophil_cationic_protein_sputum)
    fev1pp ~ prop(propSd_fev1pp)
    asthma_control_test ~ add(addSd_asthma_control_test)
  })
}
