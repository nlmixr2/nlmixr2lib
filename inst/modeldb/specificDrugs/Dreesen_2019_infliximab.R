Dreesen_2019_infliximab <- function() {
  description <- "One-compartment IV population PK model of infliximab during induction therapy in adults with ulcerative colitis, with interoccasion variability on the elimination rate constant, linked to an ordered-transition exposure-response model in which the cumulative AUC up to endoscopy drives the probability of post-induction endoscopic improvement (Mayo endoscopic subscore <= 1) (Dreesen 2019)"
  reference <- "Dreesen E, Faelens R, Van Assche G, Ferrante M, Vermeire S, Gils A, Bouillon T. Optimising infliximab induction dosing for patients with ulcerative colitis. Br J Clin Pharmacol. 2019;85(4):782-795. doi:10.1111/bcp.13859"
  vignette <- "Dreesen_2019_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE),
    auc_central = list(analyte = "infliximab", units = "mg*day/L", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    SCORE_MAYO_E = list(
      description = "Mayo endoscopic subscore at baseline (start of induction), levels 1, 2 or 3",
      units = "(score)",
      type = "categorical",
      reference_category = "2 (moderate disease)",
      notes = "Selects the typical elimination rate constant (Table 2: 0.0521, 0.0543 and 0.0667 /day for MES 1, 2 and 3; Equation 11 dummy variables MES1-MES3) and, for the exposure-response layer, the starting state of the ordered-transition model. The control stream (Appendix A, column MPRE) also carries a fourth typical value for missing baseline MES (MPRE = -99) whose estimate is not reported, so missing MES is not supported; the paper's simulations replaced missing MES by sampling from the population distribution (Figure 5 legend). No patient had a baseline MES of 0 (Table 1). prob_endoimp is defined only for baseline MES 2 or 3; the pharmacodynamic analysis excluded baseline MES 1.",
      source_name = "MPRE"
    ),
    ALB = list(
      description = "Serum albumin, time-varying",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the elimination rate constant, (ALB / 42)^-0.808 (Equation 11; control stream (ALB/42)**THETA(5)). 42 g/L is the cohort median (Table 1). Time-varying with backward step (next observation carried backward) interpolation in the source.",
      source_name = "ALB"
    ),
    CRP = list(
      description = "Serum C-reactive protein, time-varying",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the elimination rate constant, (CRP / 6.1)^0.0859 (Equation 11; control stream (CRP/6.1)**THETA(6)). 6.1 mg/L is the cohort median (Table 1). Must be > 0: a CRP of 0 gives a zero elimination rate under the power form. Time-varying with backward step interpolation in the source.",
      source_name = "CRP"
    ),
    FFM = list(
      description = "Fat-free mass (Janmahasatian 2005 formula from weight, height and sex), time-varying",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on the volume of distribution, (FFM / 52)^0.544 (Equation 12; control stream (FFM/52)**THETA(9)). 52 kg is the cohort median (Table 1). Time-varying with backward step interpolation in the source.",
      source_name = "FFM"
    ),
    CONMED_STEROID = list(
      description = "Concomitant corticosteroid use at the start of induction (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no corticosteroids)",
      notes = "Fold change of 1.33 on the volume of distribution when 1 (Equation 12; control stream THETA(7)**CS).",
      source_name = "CS"
    ),
    DISEXT_EP = list(
      description = "Pancolitis (Montreal E3, extensive colitis) at the start of induction (1 = yes)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no pancolitis)",
      notes = "Fold change of 1.23 on the volume of distribution when 1 (Equation 12; control stream THETA(10)**PANC).",
      source_name = "PANC"
    ),
    OCC = list(
      description = "Occasion index: the induction dosing interval (1 = after the day-0 infusion, 2 = after the second infusion, ...)",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Selects the interoccasion random effect on the elimination rate constant (Equation 11 FLAG(1)-FLAG(4); control stream IF (OCC.EQ.k) FLAGk = 1). The source fitted occasions 1-4 only (IGNORE (OCC.GT.4)); records with any other OCC value carry no interoccasion effect.",
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 204L,
    n_studies = 1L,
    age_range = "median 40 years (IQR 28-51)",
    weight_range = "median 72 kg (IQR 61-82); fat-free mass median 52 kg (IQR 42-60)",
    sex_female_pct = 43,
    race_ethnicity = "Not reported (single-centre Belgian cohort).",
    disease_state = "Adults with ulcerative colitis starting infliximab induction therapy; baseline Mayo endoscopic subscore 1/2/3 in 7/96/98 patients (3 missing); pancolitis 60%; acute severe UC 17%.",
    dose_range = "5 or 10 mg/kg IV (one dose of 15 mg/kg); 2-4 induction infusions, median timing days 0, 14, 42 and 98.",
    regions = "Belgium (University Hospitals Leuven).",
    n_pk_samples = 583L,
    notes = "Retrospective cohort, infliximab started January 2000 - September 2013 (Dreesen 2019 Section 2.1, Table 1). PK samples were troughs before the day 14, 42 and 98 infusions; 22 samples below the 0.3 mg/L LLOQ were excluded. Baseline CRP median 6.1 mg/L (IQR 2.4-19.9), albumin median 42.0 g/L (IQR 38.8-43.9), corticosteroids 44%, azathioprine 48%. The exposure-response layer was fitted to the 159 patients with baseline MES 2 or 3 and a post-induction endoscopy between days 31 and 127 (Section 3.1)."
  )

  ini({
    # Pharmacokinetics -- final model, Table 2 'FINAL MODEL' column; equations 11-12
    # and Appendix A control stream. Reference patient: baseline MES 2, ALB 42 g/L,
    # CRP 6.1 mg/L, FFM 52 kg, no corticosteroids, no pancolitis.
    lkel <- log(0.0543)
    label("Elimination rate constant for baseline Mayo endoscopic subscore 2 (1/day)") # Table 2 'Mayo endoscopic subscore 2' = 0.0543 /d; control stream THETA(2)
    cov_mayo1_kel <- log(0.0521 / 0.0543)
    label("Log fold change in the elimination rate constant for baseline MES 1 vs MES 2 (unitless)") # Table 2 'Mayo endoscopic subscore 1' = 0.0521 /d; control stream THETA(3)
    cov_mayo3_kel <- log(0.0667 / 0.0543)
    label("Log fold change in the elimination rate constant for baseline MES 3 vs MES 2 (unitless)") # Table 2 'Mayo endoscopic subscore 3' = 0.0667 /d; control stream THETA(1)
    cov_crp_kel <- 0.0859
    label("Power exponent of CRP / 6.1 mg/L on the elimination rate constant (unitless)") # Table 2 'Effect of C-reactive protein' = 0.0859; control stream THETA(6)
    cov_alb_kel <- -0.808
    label("Power exponent of albumin / 42 g/L on the elimination rate constant (unitless)") # Table 2 'Effect of albumin' = -0.808; control stream THETA(5)
    lvc <- log(6.34)
    label("Volume of distribution for the reference patient (L)") # Table 2 'Volume of distribution (L)' final = 6.34; control stream THETA(8)
    cov_ffm_vc <- 0.544
    label("Power exponent of FFM / 52 kg on the volume of distribution (unitless)") # Table 2 'Effect of fat-free mass' = 0.544; control stream THETA(9)
    cov_conmed_steroid_vc <- 1.33
    label("Fold change in the volume of distribution with concomitant corticosteroids (unitless)") # Table 2 'Effect of corticosteroids' = 1.33; control stream THETA(7)
    cov_disext_ep_vc <- 1.23
    label("Fold change in the volume of distribution with pancolitis (unitless)") # Table 2 'Effect of pancolitis' = 1.23; control stream THETA(10)

    # Interindividual variances (exponential; Section 3.2.1: covariance not estimated)
    etalkel ~ 0.0853 # Table 2 interindividual variance, elimination rate constant = 0.0853
    etalvc ~ 0.0681 # Table 2 interindividual variance, volume of distribution = 0.0681

    # Interoccasion variance on the elimination rate constant, one slot per induction
    # dosing interval (Equation 11 FLAG(1)-FLAG(4); control stream ETA(3)-ETA(6) with
    # $OMEGA BLOCK(1) SAME). Interoccasion variance on V was set to zero in the final
    # model (Table 2 footnote d) and is omitted.
    etaiov_lkel_1 ~ 0.0343 # Table 2 interoccasion variance, elimination rate constant = 0.0343
    etaiov_lkel_2 ~ fix(0.0343) # equal to occasion 1 per $OMEGA BLOCK(1) SAME
    etaiov_lkel_3 ~ fix(0.0343) # equal to occasion 1 per $OMEGA BLOCK(1) SAME
    etaiov_lkel_4 ~ fix(0.0343) # equal to occasion 1 per $OMEGA BLOCK(1) SAME

    # Residual error, Y = IPRED * (1 + ERR(1)) + ERR(2) (Appendix A $ERROR)
    propSd <- sqrt(0.0362)
    label("Proportional residual error (fraction)") # Table 2 proportional residual variance = 0.0362
    addSd <- fixed(0.3)
    label("Additive residual error (mg/L)") # Table 2 additive residual variance = 0.09 fixed, SD 0.3 mg/L = assay LLOQ (Section 3.2.1)

    # Exposure-response -- Table 3 final row (CAUC up to endoscopy drives response);
    # Appendix B control stream. Exposure at 50% transition probability, mg*day/L.
    lauc50_mes3to2 <- log(305)
    label("Cumulative AUC giving a 50% probability of moving from MES 3 to MES 2 (mg*day/L)") # Table 3 'CAUCendoscopy,50 3->2' = 305 (95% CI 174, 436); control stream THETA(1)
    lauc50_mes2to01 <- log(1400)
    label("Cumulative AUC giving a 50% probability of moving from MES 2 to MES 1 or 0 (mg*day/L)") # Table 3 'CAUCendoscopy,50 2->1,0' = 1400 (95% CI 934, 1866); control stream THETA(3)
    hill_mes3to2 <- fixed(1)
    label("Hill coefficient of the MES 3 to 2 transition (unitless)") # Discussion 'Hill coefficients were fixed to one'; control stream THETA(2) = 1 FIX
    hill_mes2to01 <- fixed(1)
    label("Hill coefficient of the MES 2 to 1 or 0 transition (unitless)") # Discussion 'Hill coefficients were fixed to one'; control stream THETA(4) = 1 FIX

    # The source maximises a categorical likelihood on the observed MES transition;
    # this placeholder residual only lets nlmixr2 accept the model for simulation.
    addSd_prob_endoimp <- fixed(0.001)
    label("Placeholder additive residual SD on prob_endoimp; not from the source (unitless)")
  })

  model({
    # Baseline MES dummies (Equation 11)
    mes1 <- (SCORE_MAYO_E == 1)
    mes3 <- (SCORE_MAYO_E == 3)

    # Occasion indicators (Equation 11 FLAG(1)-FLAG(4))
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_kel <- oc1 * etaiov_lkel_1 + oc2 * etaiov_lkel_2 + oc3 * etaiov_lkel_3 + oc4 * etaiov_lkel_4

    # Equation 11: elimination rate constant
    kel <- exp(lkel + cov_mayo1_kel * mes1 + cov_mayo3_kel * mes3 + etalkel + iov_kel) *
      (ALB / 42)^cov_alb_kel * (CRP / 6.1)^cov_crp_kel

    # Equation 12: volume of distribution
    vc <- exp(lvc + etalvc) * cov_conmed_steroid_vc^CONMED_STEROID * (FFM / 52)^cov_ffm_vc *
      cov_disext_ep_vc^DISEXT_EP
    cl <- kel * vc

    d/dt(central) <- -kel * central
    Cc <- central / vc
    # Cumulative AUC from the first dose (Appendix A $DES DADT(2) = A(1)/S1)
    d/dt(auc_central) <- Cc

    # Exposure-response (Appendix B $PRED): probability of each ordered transition
    # as a sigmoid of the cumulative AUC at the time of endoscopy.
    auc50_mes3to2 <- exp(lauc50_mes3to2)
    auc50_mes2to01 <- exp(lauc50_mes2to01)
    df32 <- (auc_central / auc50_mes3to2)^hill_mes3to2
    p_mes3to2 <- df32 / (1 + df32)
    df210 <- (auc_central / auc50_mes2to01)^hill_mes2to01
    p_mes2to01 <- df210 / (1 + df210)

    # Post-induction state probabilities given the baseline MES (Figure 1; Appendix B
    # FP33/FP32/FP310 from MES 3, FP23/FP22/FP210 from MES 2).
    p_post_mes3 <- 1 - p_mes3to2
    p_post_mes2 <- mes3 * p_mes3to2 * (1 - p_mes2to01) + (1 - mes3) * (p_mes3to2 - p_mes2to01)
    prob_endoimp <- mes3 * p_mes3to2 * p_mes2to01 + (1 - mes3) * p_mes2to01

    Cc ~ add(addSd) + prop(propSd)
    prob_endoimp ~ add(addSd_prob_endoimp)
  })
}
