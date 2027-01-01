Chan_2021_ceftaroline <- function() {
  description <- "Joint two-compartment ceftaroline fosamil (prodrug) plus two-compartment ceftaroline (active moiety) population PK model for children (birth to under 18 years) and adults, fitted to 2762 ceftaroline fosamil and 8860 ceftaroline plasma concentrations from 304 children and 944 adults (healthy subjects, renal impairment and end-stage renal disease, and patients with cSSTI, CAP or another suspected or confirmed infection), and used to select high-dose pediatric regimens for cSSTI caused by Staphylococcus aureus with a ceftaroline MIC of 2 or 4 mg/L (Chan 2021). It updates the Riccobene 2017 pediatric model with five more adult studies, including the high-dose COVERS trial. Ceftaroline fosamil is converted mole for mole to ceftaroline. Body weight enters allometrically on all clearances (0.75) and volumes (1), referenced to 70 kg. Ceftaroline clearance carries a BSA-normalised creatinine clearance term active below 80 mL/min/1.73 m2 in non-dialysed subjects older than 2 years, an age term above 50 years, an end-stage renal disease multiplier, a patient-versus-healthy multiplier, a postmenstrual-age renal maturation function in children aged 2 years or younger, and a replacement dialysis clearance during a hemodialysis session. Ceftaroline central volume carries the patient multiplier and an exponentially decaying postmenstrual-age maturation excess in children aged 2 years or younger. An intramuscular depot (fixed ka, bioavailability 1) is carried from earlier models."
  reference <- paste(
    "Chan PLS, McFadyen L, Quaye A, Leister-Tebbe H, Hendrick VM, Hammond J, Raber S.",
    "The use of extrapolation based on modeling and simulation to support high-dose regimens",
    "of ceftaroline fosamil in pediatric patients with complicated skin and soft-tissue",
    "infections. CPT Pharmacometrics Syst Pharmacol. 2021;10(6):551-563.",
    "doi:10.1002/psp4.12608.",
    "Final parameter estimates are Supplementary Table S3 (final model column); the model",
    "equations are the NONMEM control stream of the final model (run 9) in the Supplementary",
    "Results; simulation covariates are the Supplementary Methods; the steady-state exposure",
    "and probability-of-target-attainment results used for validation are main-text Table 4.",
    sep = " "
  )
  vignette <- "Chan_2021_ceftaroline"

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of every clearance (exponent 0.75) and every volume (exponent 1) of both ceftaroline fosamil and ceftaroline, referenced to 70 kg (NONMEM code: CLWT = LOG(WTKG/70)*0.75, VWT = LOG(WTKG/70)*1; Methods, Base population PK model: 'exponents fixed to 0.75 and 1'). Range 1.5-134 kg (Tables 2 and 3).",
      source_name = "WTKG"
    ),
    AGE = list(
      description = "Age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Enters ceftaroline clearance three ways (NONMEM code): (1) power term (AGE/50)^-0.733 only when AGE > 50 (COV5), encoded with max(AGE, 50); (2) gate on the creatinine clearance term, which applies only when AGE > 2 (COV3); (3) gate on the two maturation terms, which apply only when AGE <= 2 (COV8 on CLc, COV9 on Vcc). The gates are steps at exactly 2 years, as in the published code.",
      source_name = "AGE"
    ),
    PAGE = list(
      description = "Postmenstrual age (postnatal age plus gestational age at birth).",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "NONMEM code: PMA = AGEW + GAGE (postnatal age in weeks plus gestational age in weeks), or AGE*52 + 40 when postnatal age in weeks is not recorded. Units are WEEKS, as in the sibling model Riccobene_2017_ceftaroline; the constants 47.7, 33 and the 5.53-week half-life are in weeks. Must be supplied for every subject (for an adult, age in weeks plus 40); it is inert outside the AGE <= 2 gate. Gestational age was assumed to be 40 weeks when missing (Table 2 footnote).",
      source_name = "PMA"
    ),
    CRCL = list(
      description = "Creatinine clearance normalised by body surface area.",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Bedside Schwartz equation in children (Table 2 footnote); BSA-normalised in adults. Power term (CRCL/80)^0.468 on ceftaroline clearance, active only below 80 mL/min/1.73 m^2, only for AGE > 2 years and only in subjects not on hemodialysis (NONMEM code: IF(DIAL.EQ.0.AND.NCRL.LT.80.AND.AGE.GT.2) COV3 = LOG(NCRL/80)*THETA(11)). The code also caps NCRL at 150, which has no effect because the term is active only below 80. Encoded with min(CRCL, 80) so it is exactly 1 at and above the reference. The fitted model has no creatinine clearance term at AGE <= 2 years; the paper's simulations scaled the maturation function for renal impairment at those ages (Supplementary Methods), which is a simulation device and not part of this model (see vignette).",
      source_name = "CCLN"
    ),
    DIS_HEALTHY = list(
      description = "Healthy-participant indicator (1 = healthy or renally impaired volunteer without infection, 0 = patient with an infection).",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (healthy subjects and subjects with renal impairment, the reference group of the Methods)",
      notes = "Source column PAT (0 healthy, 1 patient; Table S3 footnote), so PAT = 1 - DIS_HEALTHY. The NONMEM code adds THETA^PAT inside the exponent of the typical value (COV6 = THETA(15)**PAT on Vcc, COV7 = THETA(16)**PAT on CLc), so the term is 1 for a healthy subject and theta for a patient, and the patient-versus-healthy ratio is exp(theta - 1). With the final estimates this gives 3.17/e = 1.166 on CLc and 4.69/e = 1.725 on Vcc, the 'overall combined patient/indication effect' of 1.16 and 1.73 stated in Results, Final population PK models. The model is reparameterised to that healthy-reference form (see the ini() comments and the vignette).",
      source_name = "PAT"
    ),
    RRT_HEMODIAL_STATUS = list(
      description = "End-stage renal disease on intermittent hemodialysis (1 = yes, 0 = no).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on hemodialysis)",
      notes = "Source column DIAL (0 non-dialysis, 1 ESRD off dialysis, 2 ESRD on dialysis); RRT_HEMODIAL_STATUS = (DIAL >= 1). Multiplier 0.305 on ceftaroline clearance between sessions (NONMEM code: IF(DIAL.EQ.1) COV4 = THETA(12), log scale; Table S3 'ESRD' = 0.305), and it switches off the creatinine clearance term.",
      source_name = "DIAL"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Hemodialysis-active indicator (1 while a dialysis session is running, 0 otherwise).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dialysis session running)",
      notes = "Time-varying; RRT_HEMODIAL_ACTIVE = (DIAL == 2). The NONMEM code REPLACES ceftaroline clearance during a session with CLdial = 11.1 L/h, with no covariate or eta terms (IF(DIAL.LE.1) ... ELSE LNCLL = THETA(14)). No child was dialysed.",
      source_name = "DIAL"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "ceftaroline fosamil",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "ceftaroline fosamil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "ceftaroline fosamil",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    central_ceftaroline = list(
      analyte = "ceftaroline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1_ceftaroline = list(
      analyte = "ceftaroline",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1248L,
    n_studies = 25L,
    age_range = "Birth (0.003 years) to 93 years: 304 children aged birth to under 18 years and 944 adults aged 18-93 years",
    weight_range = "1.5-134 kg (children 1.5-100 kg, adults 40-134 kg)",
    sex_female_pct = 100 * 579 / 1248,
    race_ethnicity = "Not reported",
    disease_state = "Children with cSSTI (99), CAP (145) or another suspected or confirmed infection (60); adults who were healthy (267, including subjects with renal impairment or end-stage renal disease), or patients with cSSTI (463) or CAP (214). Adult renal function: 632 normal, 216 mild, 68 moderate, 14 severe impairment and 14 end-stage renal disease. All children but one had normal renal function or mild impairment.",
    dose_range = "Ceftaroline fosamil by intravenous infusion over 1 or 2 h (including 600 mg q12h by 1 h and the high-dose 600 mg q8h by 2 h in adults, and weight-based 8-15 mg/kg doses in children), with renally adjusted doses in impaired adults; one earlier adult study gave intramuscular doses.",
    regions = "Multinational (15 adult and 5 pediatric studies in the base dataset plus 5 adult studies added in this analysis; Table S1)",
    n_observations = "2762 ceftaroline fosamil and 8860 ceftaroline measurable plasma concentrations",
    notes = "Demographics are Tables 2 (children by age group) and 3 (adults by renal function). Concentrations below the limits of quantification (0.01 mg/L ceftaroline, 0.05 mg/L ceftaroline fosamil) were excluded. Fitted with FOCE-I in NONMEM 7.4.1, in micromol and micromol/L; this implementation doses in mg and reports mg/L (see vignette)."
  )

  ini({
    # ---------------------------------------------------------------------
    # Ceftaroline fosamil (prodrug) -- Supplementary Table S3, final model.
    # The table prints exp(THETA) for every log-scale THETA of the NONMEM
    # code (e.g. CL = EXP(THETA(1) + CLWT + ETA(1))), i.e. the typical value
    # at the 70 kg allometric reference.
    # ---------------------------------------------------------------------
    lcl <- log(281);  label("Ceftaroline fosamil clearance CLcf at 70 kg (L/h)")                     # Table S3 final: CLcf (theta1) = 281 L/h (RSE 0.954%)
    lvc <- log(12.6); label("Ceftaroline fosamil central volume Vccf at 70 kg (L)")                  # Table S3 final: Vccf (theta2) = 12.6 L (RSE 3.15%)
    lq  <- log(11.5); label("Ceftaroline fosamil intercompartmental clearance Q1cf at 70 kg (L/h)")  # Table S3 final: Q1cf (theta3) = 11.5 L/h (RSE 0.898%)
    lvp <- log(9.81); label("Ceftaroline fosamil peripheral volume Vp1cf at 70 kg (L)")              # Table S3 final: Vp1cf (theta4) = 9.81 L (RSE 1.02%)

    # Intramuscular route, fixed and carried from earlier models. Table S3
    # prints FIMcf (theta6) = 2.72 FIX, but the control stream sets
    # THETA(6) = 1 FIX and uses it untransformed (BIO = THETA(6); F2 = BIO),
    # so the bioavailability is 1; 2.72 is exp(1) printed in error.
    lka     <- fixed(log(0.544)); label("Ceftaroline fosamil intramuscular absorption rate ka1cf (1/h)")      # Table S3: ka1cf (theta5) = 0.544 1/h FIX; NONMEM code THETA(5) = -0.609 FIX = log(0.544)
    lfdepot <- fixed(log(1)); label("Ceftaroline fosamil intramuscular bioavailability FIMcf (fraction)")  # NONMEM code: THETA(6) = 1 FIX, BIO = THETA(6)

    # ---------------------------------------------------------------------
    # Ceftaroline (active moiety) -- Supplementary Table S3, final model.
    #
    # The NONMEM code adds THETA(16)**PAT (CLc) and THETA(15)**PAT (Vcc)
    # inside the exponent, so a healthy subject (PAT = 0) carries +1 and a
    # patient carries +THETA. With Table S3 printing exp(THETA):
    #   healthy CLc = 3.23 * exp(1) = 8.78 L/h; patient/healthy = 3.17/exp(1) = 1.166
    #   healthy Vcc = 3.90 * exp(1) = 10.6 L;   patient/healthy = 4.69/exp(1) = 1.725
    # The ratios are the 'overall combined patient/indication effect' of
    # 1.16 (CLc) and 1.73 (Vcc) in Results, Final population PK models.
    # ---------------------------------------------------------------------
    lcl_ceftaroline <- log(3.23) + 1; label("Ceftaroline clearance CLc at 70 kg in healthy subjects (L/h)")  # Table S3 final: CLc (theta7) = 3.23 L/h, times exp(1) from COV7 = THETA(16)**0
    lvc_ceftaroline <- log(3.90) + 1; label("Ceftaroline central volume Vcc at 70 kg in healthy subjects (L)")  # Table S3 final: Vcc (theta8) = 3.90 L, times exp(1) from COV6 = THETA(15)**0
    lq_ceftaroline  <- log(5.59);     label("Ceftaroline intercompartmental clearance Qc at 70 kg (L/h)")     # Table S3 final: Qc (theta9) = 5.59 L/h (RSE 1.20%)
    lvp_ceftaroline <- log(9.23);     label("Ceftaroline peripheral volume Vpc at 70 kg (L)")                 # Table S3 final: Vpc (theta10) = 9.23 L (RSE 0.707%)

    # Dialysis-session ceftaroline clearance; replaces CLc while a session runs.
    lcl_hemodialysis_ceftaroline <- log(11.1); label("Ceftaroline clearance during a hemodialysis session, CLdial (L/h)")  # Table S3 final: CLdial (theta14) = 11.1 L/h (RSE 0.688%)

    # ---------------------------------------------------------------------
    # Covariate effects -- Supplementary Table S3 and the NONMEM code.
    # ---------------------------------------------------------------------
    cov_wt_cl_q  <- fixed(0.75); label("Allometric exponent shared by all clearances (unitless)")  # NONMEM code: CLWT = LOG(WTKG/70)*0.75
    cov_wt_vc_vp <- fixed(1);    label("Allometric exponent shared by all volumes (unitless)")     # NONMEM code: VWT = LOG(WTKG/70)*1

    cov_crcl_cl_ceftaroline <- 0.468;  label("Exponent of (CRCL/80) on ceftaroline CL below 80 mL/min/1.73 m^2, age over 2 y, no dialysis (unitless)")  # Table S3 final: (nCrCL/80)^theta11 = 0.468 (RSE 10.9%)
    cov_age_cl_ceftaroline  <- -0.733; label("Exponent of (AGE/50) on ceftaroline CL above 50 years (unitless)")                                       # Table S3 final: (AGE/50)^theta13 = -0.733 (RSE 9.53%)
    cov_rrt_hemodial_status_cl_ceftaroline <- 0.305; label("ESRD multiplier on interdialytic ceftaroline CL (unitless)")                               # Table S3 final: theta12 ESRD = 0.305 (RSE 9.43%); code COV4 = THETA(12) on the log scale
    cov_dis_healthy_cl_ceftaroline <- 3.17 / exp(1); label("Patient multiplier on ceftaroline CL, applied as base^(1 - DIS_HEALTHY) (unitless)")      # Table S3 final: theta16 PAT = 3.17 (RSE 3.32%); ratio 3.17/exp(1), Results 'overall' 1.16
    cov_dis_healthy_vc_ceftaroline <- 4.69 / exp(1); label("Patient multiplier on ceftaroline Vc, applied as base^(1 - DIS_HEALTHY) (unitless)")      # Table S3 final: theta15 PAT = 4.69 (RSE 3.11%); ratio 4.69/exp(1), Results 'overall' 1.73

    # Renal maturation on ceftaroline CL for AGE <= 2 y, fixed to the earlier
    # model's values (Results: 'parameters for the maturation effects ... were
    # fixed'). NONMEM code: HILL = EXP(THETA(17)); TM50 = 47.7;
    # FPMA = PMA^HILL / (TM50^HILL + PMA^HILL).
    tmat50    <- fixed(47.7);  label("Postmenstrual age at 50 percent renal maturation (week)")  # NONMEM code: TM50 = 47.7
    lhill_mat <- fixed(0.467); label("Hill coefficient of renal maturation; log scale (unitless)")           # NONMEM code: THETA(17) = 0.467 FIX; Table S3: HillMAT = 1.60 FIX

    # Volume maturation on ceftaroline Vc for AGE <= 2 y, also fixed. NONMEM
    # code: BVOL = EXP(THETA(18)); TVOL = EXP(THETA(19));
    # VMAT = 1 + BVOL*EXP(-((PMA - 33)*(LOG(2)/TVOL))).
    cov_page_vc_ceftaroline <- fixed(exp(0.534)); label("Fractional increase in ceftaroline Vc at 33 weeks PMA due to maturation, Bvol (unitless)")  # NONMEM code: THETA(18) = 0.534 FIX; Table S3: Bvol = 1.71 FIX
    thalf_vc_ceftaroline  <- fixed(exp(1.71));  label("Maturational half-life of the ceftaroline Vc excess, Tvol (week)")                        # NONMEM code: THETA(19) = 1.71 FIX; Table S3: Tvol = 5.53 FIX

    # ---------------------------------------------------------------------
    # Inter-individual variability -- Supplementary Table S3, final model.
    # Values are log-scale variances: sqrt(1.70) = 130% and sqrt(2.39) = 155%
    # (CLcf, Vccf), sqrt(0.0983) = 31.4% and sqrt(0.182) = 42.7% (CLc, Vcc),
    # the IIV percentages quoted in Results, Final population PK models.
    # ---------------------------------------------------------------------
    etalcl + etalvc ~ c(
      1.70,
      1.88, 2.39
    )                                     # Table S3 final: Omega1.1 CLcf = 1.70, Omega2.1 = 1.88, Omega2.2 Vccf = 2.39
    etalcl_ceftaroline + etalvc_ceftaroline ~ c(
      0.0983,
      0.0561, 0.182
    )                                     # Table S3 final: Omega3.3 CLc = 0.0983, Omega4.3 = 0.0561, Omega4.4 Vcc = 0.182
    etalka             ~ fixed(0.114)     # Table S3 final: Omega5.5 ka1cf = 0.114 FIX
    etalvp_ceftaroline ~ 0.0346           # Table S3 final: Omega6.6 Vpc = 0.0346

    # ---------------------------------------------------------------------
    # Residual variability -- Supplementary Table S3, final model. The table
    # prints the $SIGMA variances; the additive $SIGMA entries are 0 FIX in
    # the code, so the error is proportional only. SD = sqrt(variance).
    # ---------------------------------------------------------------------
    propSd             <- 0.3521; label("Ceftaroline fosamil proportional residual SD (fraction)")  # Table S3 final: sigma1.1 prop CF = 0.124 variance -> sqrt = 0.3521
    propSd_ceftaroline <- 0.2272; label("Ceftaroline proportional residual SD (fraction)")          # Table S3 final: sigma2.2 prop C = 0.0516 variance -> sqrt = 0.2272
  })

  model({
    # Molar masses (g/mol) for the mole-for-mole conversion of ceftaroline
    # fosamil to ceftaroline (NONMEM code: 'assume fraction metabolized is 1';
    # doses in micromol, concentrations in micromol/L). Values as in the
    # sibling model Das_2019_ceftaroline.
    mw_fosamil     <- 684.7
    mw_ceftaroline <- 604.7

    ref_wt   <- 70 # kg, allometric reference
    ref_age  <- 50 # years, pivot of the COV5 age term
    ref_crcl <- 80 # mL/min/1.73 m^2, pivot of the COV3 renal term
    ref_page <- 33 # weeks PMA, pivot of the VMAT volume-maturation term

    allom_cl <- (WT / ref_wt)^cov_wt_cl_q
    allom_v  <- (WT / ref_wt)^cov_wt_vc_vp

    # Maturation gate: COV8 and COV9 apply IF(AGE.LE.2); COV3 IF(AGE.GT.2).
    is_mat <- (AGE <= 2)

    # COV3: renal term, only below the reference, above 2 years of age and
    # without hemodialysis. Zeroing the exponent reproduces both gates.
    crcl_cl <- (min(CRCL, ref_crcl) / ref_crcl)^(cov_crcl_cl_ceftaroline * (1 - is_mat) * (1 - RRT_HEMODIAL_STATUS))

    # COV5: age term, only above 50 years.
    age_cl <- (max(AGE, ref_age) / ref_age)^cov_age_cl_ceftaroline

    # COV8: renal maturation on CLc for AGE <= 2 y; exactly 1 above.
    hill_mat <- exp(lhill_mat)
    fmat     <- PAGE^hill_mat / (tmat50^hill_mat + PAGE^hill_mat)
    mat_cl   <- 1 + is_mat * (fmat - 1)

    # COV9: volume maturation on Vcc for AGE <= 2 y; exactly 1 above.
    mat_vc <- 1 + is_mat * cov_page_vc_ceftaroline *
      exp(-(PAGE - ref_page) * log(2) / thalf_vc_ceftaroline)

    # ----- Ceftaroline fosamil
    cl <- exp(lcl + etalcl) * allom_cl
    vc <- exp(lvc + etalvc) * allom_v
    q  <- exp(lq) * allom_cl
    vp <- exp(lvp) * allom_v
    ka <- exp(lka + etalka)

    # ----- Ceftaroline. Clearance is replaced by CLdial while a hemodialysis
    # session runs (DIAL = 2).
    cl_ceftaroline <-
      exp(lcl_ceftaroline + etalcl_ceftaroline) * allom_cl * crcl_cl * age_cl * mat_cl *
        cov_rrt_hemodial_status_cl_ceftaroline^RRT_HEMODIAL_STATUS *
        cov_dis_healthy_cl_ceftaroline^(1 - DIS_HEALTHY) *
        (1 - RRT_HEMODIAL_ACTIVE) +
      exp(lcl_hemodialysis_ceftaroline) * RRT_HEMODIAL_ACTIVE
    vc_ceftaroline <- exp(lvc_ceftaroline + etalvc_ceftaroline) * allom_v * mat_vc *
      cov_dis_healthy_vc_ceftaroline^(1 - DIS_HEALTHY)
    q_ceftaroline  <- exp(lq_ceftaroline) * allom_cl
    vp_ceftaroline <- exp(lvp_ceftaroline + etalvp_ceftaroline) * allom_v

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    kel_ceftaroline <- cl_ceftaroline / vc_ceftaroline
    k12_ceftaroline <- q_ceftaroline / vc_ceftaroline
    k21_ceftaroline <- q_ceftaroline / vp_ceftaroline

    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # All ceftaroline fosamil cleared becomes ceftaroline, mol for mol
    # (NONMEM code K14 = CL/VC into ACENT).
    d/dt(central_ceftaroline) <-
      kel * central * mw_ceftaroline / mw_fosamil -
      kel_ceftaroline * central_ceftaroline -
      k12_ceftaroline * central_ceftaroline + k21_ceftaroline * peripheral1_ceftaroline
    d/dt(peripheral1_ceftaroline) <-
      k12_ceftaroline * central_ceftaroline - k21_ceftaroline * peripheral1_ceftaroline

    f(depot) <- exp(lfdepot)

    Cc             <- central / vc
    Cc_ceftaroline <- central_ceftaroline / vc_ceftaroline

    # NONMEM code: Y = F + F*ERR(1) + ERR(4) (fosamil), Y = F + F*ERR(2) + ERR(3)
    # (ceftaroline), with the additive ERR(3) and ERR(4) fixed to 0.
    Cc             ~ prop(propSd)
    Cc_ceftaroline ~ prop(propSd_ceftaroline)
  })
}
