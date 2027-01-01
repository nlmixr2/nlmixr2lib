Chiesa_2020_treosulfan <- function() {
  description <- "Two-compartment IV-infusion population PK model for treosulfan in infants and children receiving treosulfan-fludarabine reduced-toxicity conditioning before allogeneic haematopoietic stem cell transplantation (Chiesa 2020). Allometric body-weight scaling normalised to a 70 kg adult (exponents fixed at 0.75 on CL and Q and at 1 on V1 and V2), a sigmoid maturation function of postmenstrual age on CL only (TM50 = 38.0 weeks, Hill = 2.12), and a power effect of serum creatinine relative to the age- and sex-expected value (Ceriotti 2008 with a linear adolescent extrapolation) on CL (exponent -0.30). Correlated IIV on CL and V1, IIV on V2, interoccasion variability on CL between the first and third doses, and combined proportional plus additive residual error."
  reference <- "Chiesa R, Standing JF, Winter R, Nademi Z, Chu J, Pinner D, Kloprogge F, McLellen S, Amrolia PJ, Rao K, Lucchini G, Silva J, Ciocarlie O, Lazareva A, Gennery AR, Doncheva B, Cant AJ, Hambleton S, Flood T, Rogerson E, Devine K, Prunty H, Heales S, Veys P, Slatter M. Proposed Therapeutic Range of Treosulfan in Reduced Toxicity Pediatric Allogeneic Hematopoietic Stem Cell Transplant Conditioning: Results From a Prospective Trial. Clin Pharmacol Ther. 2020;108(2):264-273. doi:10.1002/cpt.1715. Final estimates from the Supplementary Material section 5 NONMEM control stream ($THETA / $OMEGA / $SIGMA), which reproduce Table 2."
  vignette <- "Chiesa_2020_treosulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  # Chiesa 2020 Supplementary Methods 1.2: blood was acidified to pH 5.5 with
  # citric acid immediately after collection and centrifuged, and PLASMA
  # treosulfan was assayed by reverse-phase HPLC with refractometric detection.
  compartmentData <- list(
    central = list(analyte = "treosulfan", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "treosulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling normalised to a 70 kg adult (Methods 'PK model building'; control stream WTCL = (WT/70)**0.75 on CL and Q, WTV = (WT/70) on V1 and V2). Unlike van der Stoep 2019, the maturation term is NOT applied to Q, which carries the weight term only. Cohort median 10 kg (range 4.3-55.5; Table 1).",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "WEEKS, not the register-default months: the maturation function AGEF = 1/(1 + (PM50/PMAW)**HILL) of the control stream and Table 2 (theta_a = 38.01 weeks) are on the week scale. Methods: postmenstrual age assumed a gestational age of 40 weeks when the true value was unavailable, so supply PAGE = gestational age at birth (40 for term) + postnatal age in weeks. Applied to CL only. Cohort postnatal age median 19 months (range 2-200; Table 1).",
      source_name = "PMAW"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Used ONLY to compute the age- and sex-expected median serum creatinine that normalises CREAT (control stream AGEY = AGEMO / 12). Must be > 0 because the Ceriotti polynomial contains log(AGE). Above 15 years the expected creatinine follows a sex-specific straight line (see SEXF); the control stream does not cap it, so ages beyond about 18 years extrapolate past adult reference values -- the oldest study patient was 200 months (16.7 years).",
      source_name = "AGEMO"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, (CREAT / creat_ref)^-0.30042, where creat_ref is the median serum creatinine expected for age (Ceriotti 2008, Clin Chem 54:559-566, paper reference 26), computed inside model() from AGE and SEXF exactly as the control stream computes MSCR. A patient whose creatinine equals the age-expected value has factor 1. The paper does not tabulate the cohort's creatinine.",
      source_name = "SECR"
    ),
    SEXF = list(
      description = "Sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Used ONLY in the expected-creatinine function above 15 years of age: control stream 'IF (AGEY > 15) THEN IF (SEX == 0) THEN MSCR = 9.5471 * AGEY - 87.847 ELSE MSCR = 4.7137 * AGEY - 15.347'. The paper does not print the SEX coding. SEX == 0 is read as MALE because that branch rises to 84.0 umol/L at 18 years against 69.5 umol/L for the other branch, matching adult male and female reference creatinine (Methods: 'a sex-specific linear extrapolation was used to link the end of the Ceriotti et al. function and the adult expected values', after Johansson 2011), so SEXF = SEX. Both lines meet the Ceriotti polynomial at 15 years (55.4 umol/L), so SEXF has no effect at or below 15 years.",
      source_name = "SEX"
    ),
    OCC = list(
      description = "Dosing occasion (interoccasion-variability index)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "1 = first treosulfan dose (day -7), 2 = third dose (day -5); PK was sampled only after these two doses (Results: '633 PK samples were obtained following the first and third doses'). Control stream: 'BOV = 0; IF (OCC == 1) BOV = DEXP(ETA(5)); IF (OCC == 2) BOV = DEXP(ETA(6))', with ETA(6) a SAME block. Decomposed inside model() into binary indicators oc1, oc2. Any other OCC value applies no interoccasion deviation; the control stream would instead multiply CL by its BOV = 0 default, which cannot have been reached by any fitted record, so this is the sensible reading for unsampled doses (for example dose 2).",
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 87L,
    n_studies = 1L,
    age_range = "2-200 months (median 19)",
    weight_range = "4.3-55.5 kg (median 10)",
    disease_state = "Children receiving treosulfan-fludarabine reduced-toxicity conditioning before allogeneic haematopoietic stem cell transplantation, almost all for nonmalignant disease: primary immune deficiency 79 (91%), inflammatory bowel disorder 5 (6%), juvenile myelomonocytic leukaemia 2 (2%), inborn error of metabolism 1 (1%). In vivo T-cell depletion with alemtuzumab (87%) or antithymocyte globulin (1%).",
    dose_range = "Treosulfan 2 h IV infusion on days -7, -6 and -5 before transplant: 14 g/m^2 per dose (42 g/m^2 total) above 12 months of age (60 patients), 12 g/m^2 per dose (36 g/m^2) at 3-12 months (23), 10 g/m^2 per dose (30 g/m^2) at 3 months or younger (4). Fludarabine 150 mg/m^2 total over days -7 to -3.",
    regions = "United Kingdom (multicentre; Great Ormond Street Hospital London and Great North Children's Hospital Newcastle)",
    n_observations = "633 plasma treosulfan concentrations after the first and third doses; none below the 10 mg/L limit of quantification. 10 patients had full 8-sample profiles; the rest contributed 4 samples per occasion (end of infusion, 1, 2 and 4 h after).",
    notes = "Prospective investigator-initiated phase II trial (pilot phase n = 30, main study n = 57), January 2013 to December 2016, follow-up at least 1 year. Sex distribution is not reported. NONMEM 7.4, FOCE. Hepatic markers (bilirubin, ALT), blood pH, T-cell depletion, study phase and site were screened and not retained; only postmenstrual-age maturation (dOFV -29) and serum creatinine entered the final model. Michaelis-Menten elimination failed to minimise, indicating linear clearance over the dose range studied."
  )

  ini({
    # Structural parameters at a 70 kg, fully mature adult with age-expected
    # serum creatinine (Table 2 title: 'All parameters being centered on a
    # 70 kg individual'). Values carry the control stream's unrounded
    # '; ---Final estimates' $THETA block, which rounds to Table 2.
    lcl <- log(17.3139); label("Clearance at 70 kg, fully mature, age-expected creatinine (L/h)") # Suppl. section 5 $THETA (0,17.3139) ; 1. CL; Table 2 CL 17.31 L/hour (RSE 5.6%)
    lvc <- log(35.5482); label("Central volume at 70 kg (L)") # Suppl. section 5 $THETA (0,35.5482) ; 2. V1; Table 2 V1 35.55 L (RSE 4.7%)
    lq <- log(9.36276); label("Intercompartmental clearance at 70 kg (L/h)") # Suppl. section 5 $THETA (0,9.36276) ; 3. Q2; Table 2 Q 9.36 L/hour (RSE 12.7%)
    lvp <- log(9.89182); label("Peripheral volume at 70 kg (L)") # Suppl. section 5 $THETA (0,9.89182) ; 4. V2; Table 2 V2 9.89 L (RSE 8.4%)

    # Allometric exponents, fixed a priori (Methods: 'theta_c was 0.75 for
    # clearance and intercompartmental clearance, and 1 for central and
    # peripheral volume'); hardcoded in the control stream.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on (WT/70) for CL and Q (unitless)") # Methods 'PK model building'; control stream WTCL = (WT / 70) ** 0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent on (WT/70) for V1 and V2 (unitless)") # Methods 'PK model building'; control stream WTV = (WT / 70)

    # Sigmoid maturation of CL on postmenstrual age (Methods equation
    # p_i = theta_p / (1 + (theta_a / a_i)^theta_gamma)). The control stream
    # bounds these at (20, 80) and (0.5, 10) weeks / unitless; the estimates
    # are interior, so the bounds are not carried.
    tmat50 <- 38.0144; label("Postmenstrual age at 50% of mature CL (week)") # Suppl. section 5 $THETA (20,38.0144,80) ; 5. PM50; Table 2 theta_a 38.01 weeks (RSE 4.6%)
    pma_hill <- 2.11914; label("Hill coefficient of the postmenstrual-age CL maturation function (unitless)") # Suppl. section 5 $THETA (0.5,2.11914,10) ; 6. HILL; Table 2 theta_gamma 2.12 (RSE 3.2%)

    # Power effect of serum creatinine relative to the age-expected value.
    cov_creat_cl <- -0.30042; label("Exponent of (CREAT / age-expected creatinine) on CL (unitless)") # Suppl. section 5 $THETA -0.30042 ; 7. SCOV; Table 2 theta_c -0.3 (RSE 30.7%)

    # IIV. $OMEGA BLOCK(2) on CL and V1 (variances on the log scale); the
    # Table 2 IIV %CV are sqrt(variance): sqrt(0.09057) = 30%,
    # sqrt(0.144922) = 38%, sqrt(0.18708) = 43%; correlation
    # 0.108607 / sqrt(0.09057 * 0.144922) = 0.948 (Table 2 prints 0.95).
    etalcl + etalvc ~ c(
      0.09057,
      0.108607, 0.144922
    ) # Suppl. section 5 $OMEGA BLOCK(2) 0.09057 0.108607 0.144922; Table 2 IIV CL 30%, V1 38%, covariance (correlation) 0.95
    etalq ~ fixed(0) # Suppl. section 5 $OMEGA 0 held at zero by the authors (ETA(3) on Q2); Table 2 prints no IIV for Q
    etalvp ~ 0.18708 # Suppl. section 5 $OMEGA 0.18708 (ETA(4) on V2); Table 2 IIV V2 43%

    # Interoccasion variability on CL, first vs third dose. $OMEGA BLOCK(1)
    # SAME makes the occasion-2 variance equal to occasion 1.
    etaiov_cl_1 ~ 0.0206426 # Suppl. section 5 $OMEGA BLOCK(1) 0.0206426 (ETA(5)); Table 2 IOV CL 14% = sqrt(0.0206426)
    etaiov_cl_2 ~ fixed(0.0206426) # Suppl. section 5 $OMEGA BLOCK(1) SAME (ETA(6)): occasion 2 shares the occasion-1 variance

    # Combined residual error, control stream $ERROR Y = IPRED * (1 + EPS(1))
    # + EPS(2), PROP = SQRT(SIGMA(1,1)) * IPRED, ADD = SQRT(SIGMA(2,2)).
    # $SIGMA holds variances. Table 2 prints the proportional term as its SD
    # (13.51%) but the additive term as its VARIANCE (0.92) with SD units;
    # the control stream's ADD = SQRT(SIGMA(2,2)) shows the SD is
    # sqrt(0.920867) = 0.9596 mg/L.
    propSd <- 0.135129; label("Proportional residual error (fraction)") # Suppl. section 5 $SIGMA 0.0182599 -> sqrt = 0.1351; Table 2 proportional error 13.51% (RSE 0.2%)
    addSd <- 0.959618; label("Additive residual error (mg/L)") # Suppl. section 5 $SIGMA 0.920867 -> sqrt = 0.9596; Table 2 prints the variance 0.92 as 'Additive error (mg/L)'
  })

  model({
    # Reference body weight for the allometric terms.
    ref_wt <- 70

    # Size scaling (control stream WTCL, WTV).
    size_cl <- (WT / ref_wt)^cov_wt_cl
    size_vc <- (WT / ref_wt)^cov_wt_vc

    # Sigmoid maturation on postmenstrual age in weeks (control stream
    # AGEF = 1 / (1 + (PM50 / PMAW) ** HILL)). Applied to CL only.
    fmat <- 1 / (1 + (tmat50 / PAGE)^pma_hill)

    # Median serum creatinine expected for age, umol/L (control stream MSCR):
    # Ceriotti 2008 polynomial in years up to 15 years, then a sex-specific
    # straight line to adult values. SEXF = 0 is the control stream's SEX == 0
    # branch (male; see covariateData$SEXF$notes).
    creat_ref <- -2.37330 - 12.91367 * log(AGE) + 23.93581 * AGE^0.5
    if (AGE > 15) {
      if (SEXF == 0) {
        creat_ref <- 9.5471 * AGE - 87.847
      } else {
        creat_ref <- 4.7137 * AGE - 15.347
      }
    }
    f_creat <- (CREAT / creat_ref)^cov_creat_cl

    # Interoccasion deviation on CL: occasion 1 = first dose, 2 = third dose.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    # Individual parameters (control stream $PK).
    cl <- exp(lcl + etalcl + iov_cl) * size_cl * fmat * f_creat
    vc <- exp(lvc + etalvc) * size_vc
    q <- exp(lq + etalq) * size_cl
    vp <- exp(lvp + etalvp) * size_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Linear two-compartment model with IV infusion into central
    # (ADVAN3 TRANS1); every dose was a 2 h infusion.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg / V in L -> Cc in mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
