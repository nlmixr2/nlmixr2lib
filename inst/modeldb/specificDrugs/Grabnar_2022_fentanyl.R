Grabnar_2022_fentanyl <- function() {
  description <- "Two-compartment IV population PK model for fentanyl with a sequential direct-link sigmoid Emax PK-PD model (two sedation endpoints, COMFORT-B and BIS) and Porchet partial-agonist tolerance, in critically ill children younger than 2 years with severe acute bronchiolitis on continuous fentanyl infusion (Grabnar 2022)."
  reference <- "Grabnar I, Grosek S, Ostanek B, Kerec Kos M. Pharmacokinetic-pharmacodynamic model of fentanyl sedation in children with severe acute bronchiolitis. PAGE 30 (2022) Abstr 10126 [www.page-meeting.org/?abstract=10126]."
  vignette <- "Grabnar_2022_fentanyl"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Time-varying; drives theoretical allometric scaling of all PK parameters with reference weight 70 kg.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational + postnatal), in weeks",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "WEEKS, not the register-default months: Grabnar 2022 writes the sigmoidal Hill maturation of CL (PMA50 = 43.5 weeks) and the PD covariate equations (EC50 reference PMA 49 weeks) directly in weeks. Time-varying.",
      source_name = "PMA"
    ),
    SNP_COMT_RS4680_HOM = list(
      description = "COMT Val158Met (rs4680) homozygous variant indicator: 1 = A/A (Met/Met), 0 otherwise",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (G/G and G/A pooled)",
      notes = "COMTd in Grabnar 2022: 1 if homozygous for the variant allele. The poster COMFORT-B EC50 equation uses the homozygous-variant definition (the Results text 'carriers of variant allele' is superseded by the printed equation's COMTd definition).",
      source_name = "COMT"
    ),
    SNP_ABCB1_RS1045642 = list(
      description = "ABCB1 C3435T (rs1045642) variant-allele carrier indicator: 1 = at least one T allele (C/T or T/T), 0 = C/C",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (C/C homozygous wild-type)",
      notes = "ABCB1r in Grabnar 2022: 1 if carrier of the variant allele. The poster BIS Emax equation prints the carrier definition (the Results text 'homozygous for variant ABCB1 allele' is superseded by the printed equation's carrier definition).",
      source_name = "ABCB1"
    )
  )

  compartmentData <- list(
    central = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fentanyl", units = "ug", specimen = "plasma", verified = TRUE),
    moderator1 = list(
      analyte = "hypothetical tolerance inhibitor (Porchet partial-agonist)",
      units = "ng/mL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 49,
    age_range = "1 day - 130 weeks (postnatal)",
    age_median = "9.7 weeks (postnatal)",
    weight_range = "2.8-13.5 kg",
    weight_median = "5.3 kg",
    pma_range = "34-170 weeks",
    pma_median = "49 weeks",
    disease_state = "severe acute bronchiolitis requiring mechanical ventilation and sedation",
    dose_range = "0.27-13 ug/kg/h continuous IV fentanyl infusion for 3-12 days, with occasional bolus doses",
    notes = "Critically ill children younger than 2 years (Grabnar 2022 Methods). Five PK samples per patient (5, 15, 60 min and 12 h after infusion start and before stopping). Sedation monitored by COMFORT-B and BIS. COMT Val158Met, ABCB1 C3435T and OPRM1 A118G genotyped (OPRM1 not retained in the final model)."
  )

  ini({
    # --- Structural PK (reference weight 70 kg, full maturation). Poster 'Model' table. ---
    lcl <- log(36.6); label("Clearance at 70 kg, full maturation (L/h)")           # CL 36.6 L/h/70 kg [RSE 33%]
    lvc <- log(109); label("Central volume of distribution at 70 kg (L)")          # V1 109 L/70 kg [RSE 26%]
    lvp <- log(39.9); label("Peripheral volume of distribution at 70 kg (L)")      # V2 39.9 L/70 kg [RSE 16%]
    lq <- log(87.1); label("Intercompartmental clearance at 70 kg (L/h)")          # Q 87.1 L/h/70 kg [RSE 31%]

    # Theoretical allometric exponents (fixed; Grabnar 2022 Methods / poster structural equations).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL (unitless)")
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on Vc (unitless)")
    cov_wt_vp <- fixed(1); label("Allometric exponent of (WT/70) on Vp (unitless)")
    cov_wt_q <- fixed(0.75); label("Allometric exponent of (WT/70) on Q (unitless)")

    # Sigmoidal (Hill) maturation of CL with postmenstrual age, in weeks.
    tmat50 <- 43.5; label("Postmenstrual age at 50% of mature CL (week)")          # PMA50 43.5 weeks [RSE 24%]
    pma_hill <- 2.68; label("Hill coefficient of the PMA maturation on CL (unitless)")  # s 2.68 [RSE 99%]

    # --- Shared PD interaction-sigmoid shape and tolerance kinetics ---
    hill <- fixed(1); label("Hill coefficient of the partial-agonist interaction sigmoid (unitless)")  # gamma 1 FIX (both endpoints)
    ktol <- fixed(1e-8); label("Tolerance-compartment equilibration rate constant (1/h)")  # kt0 1E-8 1/h (both endpoints)

    # --- COMFORT-B direct-link PD. Poster 'COMFORT-B' table. ---
    le0_comfortb <- log(15.1); label("COMFORT-B baseline score; COMFORT-B 6-30/31 scale (unitless)")           # E0 15.1
    lemax_comfortb <- log(6.97); label("COMFORT-B maximum fentanyl effect, COMFORT-B points (unitless)")  # Emax 6.97 [IIV 39.8%]
    lec50_comfortb <- log(1.26); label("COMFORT-B EC50 at PMA 49 wk, COMT non-A/A (ng/mL)")  # EC50 1.26 ng/mL
    limax_comfortb <- log(7.20); label("COMFORT-B maximum tolerance inhibitor effect, COMFORT-B points (unitless)")  # Imax 7.20 [IIV 63.3%]
    lic50_comfortb <- log(5.61e-7); label("COMFORT-B tolerance IC50 (ng/mL)")      # IC50 5.61E-7 ng/mL
    cov_page_ec50_comfortb <- 0.0382; label("Linear PMA effect on COMFORT-B EC50, fractional change per week centered at 49 wk (unitless)")  # PMA on EC50 0.0382
    cov_snp_comt_rs4680_hom_ec50_comfortb <- -0.789; label("COMT A/A fractional effect on COMFORT-B EC50 (fraction)")  # COMT on EC50 -0.789
    propSd_comfortb <- 0.233; label("COMFORT-B proportional residual error (fraction)")  # prop 23.3%

    # --- BIS direct-link PD. Poster 'BIS' table. ---
    le0_BIS <- log(73.2); label("BIS baseline (unitless)")                            # E0 73.2
    lemax_BIS <- log(44.0); label("BIS maximum fentanyl effect at PMA 49 wk, ABCB1 non-carrier (unitless)")  # Emax 44.0 [IIV 16.5%]
    lec50_BIS <- log(0.0785); label("BIS EC50 at PMA 49 wk (ng/mL)")               # EC50 0.0785 ng/mL [IIV 200%]
    limax_BIS <- log(46.9); label("BIS maximum tolerance inhibitor effect (unitless)")  # Imax 46.9 [IIV 14.2%]
    lic50_BIS <- log(4.84e-7); label("BIS tolerance IC50 (ng/mL)")                 # IC50 4.84E-7 ng/mL
    cov_page_emax_BIS <- 0.434; label("Power PMA exponent on BIS Emax, reference 49 wk (unitless)")  # PMA on Emax 0.434
    cov_snp_abcb1_rs1045642_emax_BIS <- 0.148; label("ABCB1 carrier fractional effect on BIS Emax (fraction)")  # ABCB1 on Emax +0.148
    cov_page_ec50_BIS <- 2.71; label("Power PMA exponent on BIS EC50, reference 49 wk (unitless)")  # PMA on EC50 2.71
    addSd_BIS <- 5.17; label("BIS additive residual SD (unitless)")               # additive 5.17 (poster labels '%'; see vignette Errata)
    propSd_BIS <- 0.172; label("BIS proportional residual error (fraction)")       # prop 17.2%

    # --- Fentanyl plasma residual error. Poster 'Model' table. ---
    addSd <- 0.579; label("Fentanyl additive residual error (ng/mL)")             # additive 0.579 ng/mL [RSE 47%]
    propSd <- 0.464; label("Fentanyl proportional residual error (fraction)")     # proportional 46.4% [RSE 14%]

    # --- IIV (reported as %CV; encoded as omega SD on the log scale, variance = (CV/100)^2). ---
    etalcl ~ 0.495^2              # IIV CL 49.5% [RSE 42%]
    etalvc ~ 0.939^2             # IIV V1 93.9% [RSE 73%]
    etalemax_comfortb ~ 0.398^2  # IIV COMFORT-B Emax 39.8%
    etalimax_comfortb ~ 0.633^2  # IIV COMFORT-B Imax 63.3%
    etalemax_BIS ~ 0.165^2       # IIV BIS Emax 16.5%
    etalec50_BIS ~ 2.0^2         # IIV BIS EC50 200%
    etalimax_BIS ~ 0.142^2       # IIV BIS Imax 14.2%
  })

  model({
    # PAGE (postmenstrual age) carried in weeks.

    # --- Individual PK parameters (theoretical allometry on WT, Hill maturation of CL) ---
    maturation_cl <- PAGE^pma_hill / (tmat50^pma_hill + PAGE^pma_hill)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * maturation_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    q <- exp(lq) * (WT / 70)^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # --- Two-compartment IV disposition ---
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    Cc <- central / vc

    # --- Porchet tolerance: hypothetical inhibitor concentration equilibrates with
    #     plasma with first-order rate ktol (dCi/dt = ktol * (Cc - Ci)) ---
    d/dt(moderator1) <- ktol * (Cc - moderator1)
    Ci <- moderator1
    Ce <- Cc

    # --- COMFORT-B: direct-link partial-agonist interaction, effect subtracted from baseline ---
    e0_comfortb <- exp(le0_comfortb)
    emax_comfortb <- exp(lemax_comfortb + etalemax_comfortb)
    imax_comfortb <- exp(limax_comfortb + etalimax_comfortb)
    ic50_comfortb <- exp(lic50_comfortb)
    ec50_comfortb <- exp(lec50_comfortb) *
      (1 + cov_page_ec50_comfortb * (PAGE - 49)) *
      (1 + cov_snp_comt_rs4680_hom_ec50_comfortb * SNP_COMT_RS4680_HOM)
    effect_comfortb <-
      (emax_comfortb * Ce^hill * ic50_comfortb^hill +
        imax_comfortb * Ci^hill * ec50_comfortb^hill) /
      (ec50_comfortb^hill * ic50_comfortb^hill +
        ec50_comfortb^hill * Ci^hill +
        ic50_comfortb^hill * Ce^hill)
    comfortb <- e0_comfortb - effect_comfortb

    # --- BIS: direct-link partial-agonist interaction, effect subtracted from baseline ---
    e0_BIS <- exp(le0_BIS)
    imax_BIS <- exp(limax_BIS + etalimax_BIS)
    ic50_BIS <- exp(lic50_BIS)
    emax_BIS <- exp(lemax_BIS + etalemax_BIS) *
      (PAGE / 49)^cov_page_emax_BIS *
      (1 + cov_snp_abcb1_rs1045642_emax_BIS * SNP_ABCB1_RS1045642)
    ec50_BIS <- exp(lec50_BIS + etalec50_BIS) * (PAGE / 49)^cov_page_ec50_BIS
    effect_BIS <-
      (emax_BIS * Ce^hill * ic50_BIS^hill +
        imax_BIS * Ci^hill * ec50_BIS^hill) /
      (ec50_BIS^hill * ic50_BIS^hill +
        ec50_BIS^hill * Ci^hill +
        ic50_BIS^hill * Ce^hill)
    BIS <- e0_BIS - effect_BIS

    # --- Observations ---
    Cc ~ add(addSd) + prop(propSd)
    comfortb ~ prop(propSd_comfortb)
    BIS ~ add(addSd_BIS) + prop(propSd_BIS)
  })
}
