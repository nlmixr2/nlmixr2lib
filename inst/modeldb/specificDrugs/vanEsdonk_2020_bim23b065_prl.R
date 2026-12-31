vanEsdonk_2020_bim23b065_prl <- function() {
  description <- "Population PK/PD model of the inhibition of endogenous prolactin (PRL) release by the subcutaneous somatostatin-dopamine chimera BIM23B065 in healthy men (van Esdonk 2020). PK: two-compartment BIM23B065 with first-order absorption (rate linear in BMI) and parallel linear and Michaelis-Menten elimination, each forming the metabolite BIM23B133 through its own transit compartment; two-compartment BIM23B133 whose clearance differs between the single- and multiple-ascending-dose parts (van Esdonk 2019). PD: pool model in which PRL is synthesized at a zero-order rate into a lactotroph pool and released into serum at a first-order rate modulated by a two-harmonic (24-h and 12-h) cosine circadian rhythm; plasma BIM23B065 inhibits the release through an Emax function, and in the multiple-ascending-dose part the cumulative BIM23B065 exposure progressively inhibits the pool synthesis."
  reference <- paste(
    "van Esdonk MJ, Burggraaf J, Dehez M, van der Graaf PH, Stevens J.",
    "Quantification of the endogenous growth hormone and prolactin lowering",
    "effects of a somatostatin-dopamine chimera using population PK/PD modeling.",
    "J Pharmacokinet Pharmacodyn. 2020;47(3):229-239.",
    "doi:10.1007/s10928-020-09683-3.",
    "PK model from van Esdonk MJ, Stevens J, Stuurman FE, de Boon WMI, Dehez M,",
    "van der Graaf PH, Burggraaf J. The pharmacodynamic effects of a",
    "dopamine-somatostatin chimera agonist on the cardiovascular system.",
    "J Cardiovasc Pharmacol. 2019;74(2):128-136. doi:10.1097/FJC.0000000000000695.",
    sep = " "
  )
  vignette <- "vanEsdonk_2020_bim23b065_gh_prl"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on the absorption rate constant, ka = (2.41 - 1.35 * BMI / 23.31) * exp(etalka) (van Esdonk 2019 Table 2 footnote); 23.31 kg/m^2 is the mean BMI of the BIM23B065-treated subjects (van Esdonk 2019 Table 1, 23.3 +/- 2.5 kg/m^2). Time-fixed.",
      source_name = "BMI"
    ),
    STUDY_BIM23B065_MAD = list(
      description = "Multiple-ascending-dose part indicator of the BIM23B065 phase 1 trial: 1 = multiple-ascending-dose part (13 days of dosing; PRL sampled on day 7 and day 12), 0 = single-ascending-dose part (one dose, PRL sampled once)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single-ascending-dose part)",
      notes = "Selects the BIM23B133 clearance (10.5 L/h in the single-ascending-dose part, 18.5 L/h in the multiple-ascending-dose part; van Esdonk 2019 Table 2) and switches on the cumulative-exposure inhibition of PRL synthesis, which the PRL control stream (Online Resource 6) applies only to the multiple-ascending-dose cohorts ('IF(COH.GT.20) SF = THETA(10)'). Time-fixed.",
      source_name = "COH > 20 (PRL control stream); CLS.A.D./CLM.A.D. stratification of the PK model"
    )
  )

  paper_specific_parameters <- c(
    "k_release_circ_famp1",
    "k_release_circ_famp2",
    "lk_release"
  )

  compartmentData <- list(
    depot = list(analyte = "BIM23B065", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "BIM23B065", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "BIM23B065", units = "ug", specimen = "not applicable", verified = TRUE),
    transit_lin_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "not applicable", verified = TRUE),
    transit_mm_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "not applicable", verified = TRUE),
    central_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "not applicable", verified = TRUE),
    prolactin = list(analyte = "prolactin", units = "ng/mL", specimen = "serum", verified = TRUE),
    lactotroph = list(analyte = "prolactin", units = "ng/mL", specimen = "not applicable", verified = TRUE),
    auc_central = list(analyte = "BIM23B065", units = "ug*h/L", specimen = "not applicable", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 63L,
    n_studies = 1L,
    age_range = "mean 23.8 +/- 5.8 years (BIM23B065-treated) and 23.1 +/- 4.0 years (placebo)",
    weight_range = "mean 78.2 +/- 10.7 kg (BIM23B065-treated) and 78.0 +/- 10.3 kg (placebo)",
    sex_female_pct = 0,
    disease_state = "healthy male volunteers",
    dose_range = "BIM23B065 subcutaneous single doses of 0.1, 0.4, 0.8, 1.2 and 1.5 mg; multiple doses (13 days including a 6-day up-titration) of 1.2 mg q.d., 0.8 mg b.i.d. and 1.0 mg b.i.d. (b.i.d. at 8 h / 16 h intervals); placebo",
    regions = "Netherlands (Centre for Human Drug Research, Leiden)",
    notes = "Phase 1 randomized, double-blind, placebo-controlled SAD/MAD trial: 64 healthy men enrolled, 63 dosed (6 active + 2 placebo per cohort). PRL analysis: 3116 PRL observations (796 placebo, 2320 BIM23B065-treated), none below the LLOQ, sampled every 20 min for ~14 h on day 1 (SAD) or days 7 and 12 (MAD) (van Esdonk 2020 Methods and Results). Times are hours after 06:00 on the day before the first sampled dose (24-h initialization period). Demographics from van Esdonk 2019 Table 1 (same trial). The PK parameters come from van Esdonk 2019."
  )

  ini({
    # ---- BIM23B065 (parent) PK: van Esdonk 2019 Table 2 ----
    lka <- log(2.41)
    label("Absorption rate constant intercept of the linear BMI relationship, ka at BMI = 0 (1/h)") # 2019 Table 2 'ka-intercept' 2.41 /h
    cov_bmi_ka <- -1.35
    label("Slope of ka per unit of BMI / 23.31 kg/m^2; ka = 2.41 - 1.35 * BMI / 23.31 (1/h)") # 2019 Table 2 'ka-slope' -1.35 /h/23.31 kg/m2
    lvc <- log(8.76)
    label("Central volume of distribution of BIM23B065 (L)") # 2019 Table 2 'Vcentral-parent' 8.76 L
    lvp <- log(334)
    label("Peripheral volume of distribution of BIM23B065 (L)") # 2019 Table 2 'Vperipheral-parent' 334 L
    lq <- log(41.5)
    label("Intercompartmental clearance of BIM23B065 (L/h)") # 2019 Table 2 'Qparent' 41.5 L/h
    lcl <- log(21.8)
    label("Linear clearance of BIM23B065, forming BIM23B133 through the linear transit compartment (L/h)") # 2019 Table 2 'CLparent' 21.8 L/h
    lvmax <- log(78.8)
    label("Maximum rate of the Michaelis-Menten elimination of BIM23B065, forming BIM23B133 (ug/h)") # 2019 Table 2 'Vmax' 0.0788 mg/h = 78.8 ug/h
    lkm <- log(0.673)
    label("Michaelis-Menten constant of BIM23B065 elimination (ug/L)") # 2019 Table 2 'KM' 0.673 ug/L

    # ---- BIM23B133 (metabolite) PK: van Esdonk 2019 Table 2 ----
    lktr_lin_bim23b133 <- log(0.22)
    label("Transit rate constant of BIM23B133 formed by linear BIM23B065 clearance (1/h)") # 2019 Table 2 'KT linear' 0.22 /h
    lktr_mm_bim23b133 <- log(0.332)
    label("Transit rate constant of BIM23B133 formed by Michaelis-Menten BIM23B065 elimination (1/h)") # 2019 Table 2 'KT non-linear' 0.332 /h
    lvc_bim23b133 <- log(5.51)
    label("Central volume of distribution of BIM23B133 (L)") # 2019 Table 2 'Vcentral-metabolite' 5.51 L
    lvp_bim23b133 <- log(4230)
    label("Peripheral volume of distribution of BIM23B133 (L)") # 2019 Table 2 'Vperipheral-metabolite' 4230 L
    lq_bim23b133 <- log(11.1)
    label("Intercompartmental clearance of BIM23B133 (L/h)") # 2019 Table 2 'Qmetabolite' 11.1 L/h
    lcl_bim23b133 <- log(10.5)
    label("Clearance of BIM23B133 in the single-ascending-dose part (L/h)") # 2019 Table 2 'CLS.A.D.-metabolite' 10.5 L/h
    lcl_bim23b133_bim23b065_mad <- log(18.5)
    label("Clearance of BIM23B133 in the multiple-ascending-dose part (L/h)") # 2019 Table 2 'CLM.A.D.-metabolite' 18.5 L/h

    # ---- PRL pool model: van Esdonk 2020 Table 2 and Online Resource 6 ----
    lk_release <- log(0.011)
    label("First-order release rate constant of PRL from the lactotroph pool into serum (1/h)") # Table 2 'kr' 0.011 /h; OR6 THETA(1)
    lkel_prl <- log(1.25)
    label("First-order elimination rate constant of serum PRL (1/h)") # Table 2 'kel-PRL' 1.25 /h; OR6 THETA(2)
    lksyn_prl <- log(13.3)
    label("Zero-order PRL synthesis rate into the lactotroph pool (ng/mL/h)") # Table 2 'ks-PRL' 13.3 ng/mL/h; OR6 THETA(7)
    k_release_circ_famp1 <- 0.168
    label("Fractional amplitude of the 24-h cosine on the PRL release rate (unitless)") # Table 2 'Amplitude cos 24 h' 0.168; OR6 THETA(3)
    tacro1 <- 17.3
    label("Acrophase of the 24-h cosine, hours after 06:00 (h)") # Table 2 'Phase shift cos 24 h' 17.3 h; OR6 THETA(4)
    k_release_circ_famp2 <- 0.095
    label("Fractional amplitude of the 12-h cosine on the PRL release rate (unitless)") # Table 2 'Amplitude cos 12 h' 0.095; OR6 THETA(5)
    tacro2 <- 10.2
    label("Acrophase of the 12-h cosine, hours after 06:00 (h)") # Table 2 'Phase shift cos 12 h' 10.2 h; OR6 THETA(6)
    emax_prl <- 0.91
    label("Maximum fractional inhibition of PRL release by BIM23B065 (fraction)") # Table 2 'EMAX' -91 %; OR6 THETA(8) 0.91
    lec50_prl <- log(1.27)
    label("BIM23B065 plasma concentration giving half-maximal inhibition of PRL release (ug/L)") # Table 2 'EC50' 1.27 ug/L; OR6 THETA(9)
    slope_tol_prl <- 2.73
    label("Slope of the cumulative-exposure inhibition of PRL synthesis, I = slope * AUC / (1 + slope * AUC) with the cumulative BIM23B065 AUC in mg*h/L (L/(mg*h))") # Table 2 'Slope' 2.73; Eq. 2 with exposure in mg*h/L per Results text; OR6 THETA(10)

    # ---- IIV: van Esdonk 2019 Table 2 (PK) ----
    etalka ~ 0.0579 # 2019 Table 2 omega2 ka 0.0579 (CV 24.4%)
    etalkm ~ 0.351 # 2019 Table 2 omega2 KM 0.351 (CV 64.8%)
    etalcl ~ 0.304 # 2019 Table 2 omega2 CLparent 0.304 (CV 59.6%)
    etalktr_mm_bim23b133 ~ 0.585 # 2019 Table 2 omega2 KT non-linear 0.585 (CV 89.1%)
    etalcl_bim23b133 ~ 0.142 # 2019 Table 2 omega2 CL S.A.D.-metabolite 0.142 (CV 39%)
    etalcl_bim23b133_bim23b065_mad ~ 0.0662 # 2019 Table 2 omega2 CL M.A.D.-metabolite 0.0662 (CV 26.2%)
    etalvc_bim23b133 ~ 0.346 # 2019 Table 2 omega2 Vcentral-metabolite 0.346 (CV 64.3%)

    # ---- IIV: van Esdonk 2020 Table 2 (rounded) and OR6 $OMEGA (full precision) ----
    etalksyn_prl ~ 0.0675 # OR6 OMEGA(7) 0.0675; Table 2 omega2 ks-PRL 0.068 (CV 26.4%)
    etak_release_circ_famp1 ~ 0.566 # OR6 OMEGA(3) 0.566; Table 2 omega2 amplitude 24 h 0.57 (CV 87.3%)
    etak_release_circ_famp2 ~ 0.868 # OR6 OMEGA(5) 0.868; Table 2 omega2 amplitude 12 h 0.87 (CV 118%)

    # ---- Residual error ----
    propSd <- sqrt(0.0216)
    label("Proportional residual error on BIM23B065 plasma concentration (fraction)") # 2019 Table 2 sigma2 proportional parent 0.0216
    addSd <- sqrt(1.69e-3)
    label("Additive residual error on BIM23B065 plasma concentration (ng/mL)") # 2019 Table 2 sigma2 additive parent 1.69e-03
    propSd_bim23b133 <- sqrt(0.062)
    label("Proportional residual error on BIM23B133 plasma concentration (fraction)") # 2019 Table 2 sigma2 proportional metabolite 0.062
    propSd_prolactin <- sqrt(0.0493)
    label("Proportional residual error on serum PRL (fraction)") # OR6 SIGMA(1) 0.0493; Table 2 sigma2 proportional error 0.049
  })
  model({
    # ---- Individual PK parameters (van Esdonk 2019; OR6 $PK) ----
    ka <- (exp(lka) + cov_bmi_ka * BMI / 23.31) * exp(etalka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl <- exp(lcl + etalcl)
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm)
    ktr_lin_bim23b133 <- exp(lktr_lin_bim23b133)
    ktr_mm_bim23b133 <- exp(lktr_mm_bim23b133 + etalktr_mm_bim23b133)
    vc_bim23b133 <- exp(lvc_bim23b133 + etalvc_bim23b133)
    vp_bim23b133 <- exp(lvp_bim23b133)
    q_bim23b133 <- exp(lq_bim23b133)
    cl_bim23b133_sad <- exp(lcl_bim23b133 + etalcl_bim23b133)
    cl_bim23b133_bim23b065_mad <- exp(lcl_bim23b133_bim23b065_mad + etalcl_bim23b133_bim23b065_mad)
    cl_bim23b133 <- cl_bim23b133_sad * (1 - STUDY_BIM23B065_MAD) + cl_bim23b133_bim23b065_mad * STUDY_BIM23B065_MAD

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_bim23b133 <- cl_bim23b133 / vc_bim23b133
    k12_bim23b133 <- q_bim23b133 / vc_bim23b133
    k21_bim23b133 <- q_bim23b133 / vp_bim23b133

    # ---- Individual PRL parameters (OR6 $PK) ----
    k_release <- exp(lk_release)
    kel_prl <- exp(lkel_prl)
    ksyn_prl <- exp(lksyn_prl + etalksyn_prl)
    famp1 <- k_release_circ_famp1 * exp(etak_release_circ_famp1)
    famp2 <- k_release_circ_famp2 * exp(etak_release_circ_famp2)
    ec50_prl <- exp(lec50_prl)

    # ---- PK ODEs (OR6 $DES DADT(1)-DADT(7)) ----
    Cc <- central / vc
    mm_elim <- vmax * Cc / (km + Cc)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - mm_elim - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(transit_lin_bim23b133) <- kel * central - ktr_lin_bim23b133 * transit_lin_bim23b133
    d/dt(transit_mm_bim23b133) <- mm_elim - ktr_mm_bim23b133 * transit_mm_bim23b133
    d/dt(central_bim23b133) <- ktr_lin_bim23b133 * transit_lin_bim23b133 + ktr_mm_bim23b133 * transit_mm_bim23b133 -
      kel_bim23b133 * central_bim23b133 - k12_bim23b133 * central_bim23b133 + k21_bim23b133 * peripheral1_bim23b133
    d/dt(peripheral1_bim23b133) <- k12_bim23b133 * central_bim23b133 - k21_bim23b133 * peripheral1_bim23b133

    # ---- Circadian rhythm on the release rate (Eq. 1; t = hours after 06:00) ----
    diu <- famp1 * cos(2 * pi * (t - tacro1) / 24) + famp2 * cos(2 * pi * (t - tacro2) / 12)

    # ---- Drug effects (OR6 $DES) ----
    eff <- emax_prl * Cc / (ec50_prl + Cc)
    # Cumulative exposure integrates Cc in ug*h/L (OR6 DADT(10) = C); Eq. 2 takes
    # it in mg*h/L, the unit the Results give for it, hence the division by 1000.
    d/dt(auc_central) <- Cc
    exposure_mg <- auc_central / 1000
    inh_syn <- STUDY_BIM23B065_MAD * slope_tol_prl * exposure_mg / (1 + slope_tol_prl * exposure_mg)

    # ---- Pool model (OR6 DADT(8), DADT(9); A_0(8) = ks/kel, A_0(9) = ks/kr) ----
    release <- k_release * (1 - eff) * (1 + diu) * lactotroph
    prolactin(0) <- ksyn_prl / kel_prl
    lactotroph(0) <- ksyn_prl / k_release
    d/dt(prolactin) <- release - kel_prl * prolactin
    d/dt(lactotroph) <- ksyn_prl * (1 - inh_syn) - release

    # ---- Observations ----
    Cc_bim23b133 <- central_bim23b133 / vc_bim23b133
    Cc ~ add(addSd) + prop(propSd)
    Cc_bim23b133 ~ prop(propSd_bim23b133)
    prolactin ~ prop(propSd_prolactin)
  })
}
