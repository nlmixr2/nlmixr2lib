FDA_2017_fosphenytoin <- function() {
  description <- paste(
    "Combined parent-metabolite population PK model for intravenous or",
    "intramuscular fosphenytoin and its active moiety phenytoin in neonates,",
    "infants, children, adolescents and healthy adults (sponsor Model 700,",
    "Parke-Davis / Pfizer, reviewed in the FDA Pediatric Clinical Pharmacology",
    "Review of NDA 020450 SUPPL-3, Cerebyx, 2017). Fosphenytoin: two",
    "compartments with linear clearance that converts it mole-for-mole to",
    "phenytoin, and first-order IM absorption. Unbound phenytoin: two",
    "compartments with Michaelis-Menten elimination. Allometric body-weight",
    "scaling (70 kg) on all clearances and volumes, a pediatric multiplier on",
    "the unbound-phenytoin central volume, correlated IIV on fosphenytoin CL",
    "and V1, IIV on phenytoin V3 shared with Vmax through a scale factor, and",
    "study-specific combined residual error. Outputs: Cc = total fosphenytoin",
    "and Cc_phenytoin = UNBOUND phenytoin (the phenytoin volumes are referenced",
    "to the unbound concentration). Amounts and concentrations are in phenytoin",
    "equivalents (mg PE, ug PE/mL)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research (CDER),",
    "Office of Clinical Pharmacology. Pediatric Clinical Pharmacology Review (BPCA):",
    "NDA 020450 / SUPPL-3 (resubmission of prior approval pediatric labeling supplement),",
    "CEREBYX (fosphenytoin sodium injection) (applicant: Parke Davis, a division of Pfizer Inc).",
    "Reviewers: Michael Bewernitz, Kevin Krudys, Angela (Yuxin) Men; signed 2017-02-16;",
    "supplement approval 2017-03-01. Reference ID: 4057273.",
    "Section 4.3 'Population PK and/or PD Analyses', Table 5 'Parameters Estimates from",
    "Combined Fosphenytoin and Free Phenytoin Population Pharmacokinetics (Final Model;",
    "Model 700)' (review p. 28).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/020450s003%20fosphenytoin%20clinpharm%20bpca.pdf",
    sep = " "
  )
  vignette <- "FDA_2017_fosphenytoin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- c("depot", "central", "central_phenytoin")

  compartmentData <- list(
    depot = list(analyte = "fosphenytoin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "fosphenytoin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "fosphenytoin", units = "mg", specimen = "plasma", verified = TRUE),
    central_phenytoin = list(analyte = "phenytoin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_phenytoin = list(analyte = "phenytoin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling referenced to 70 kg on CLf, Qf, VM and Q (exponent 0.75) and on V1f, V2f, V3 and V4 (exponent 1), all fixed (Table 5, review p. 28). Study 982-028 children weighed 0.7 to 71 kg (mean 17.2 kg); the weights of the 12 healthy adult men of Study 982-024 are not printed.",
      source_name = "WT"
    ),
    CHILD = list(
      description = "Pediatric patient indicator (1 = pediatric, 0 = adult)",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = "Table 5 footnote: 'pediatric = 0 if adult, pediatric=1 if pediatric'. Multiplies the unbound-phenytoin central volume V3 by exp(theta10)^pediatric = 0.486. Pediatric covers neonates (birth to < 29 days) through adolescents (to 16.7 years) of Study 982-028 and the Ogutu 2003 children; adult is the healthy men of Study 982-024. Also selects the residual-error set: the Study 982-028 values for CHILD = 1 and the Study 982-024 values for CHILD = 0.",
      source_name = "pediatric"
    )
  )

  population <- list(
    species = "human",
    n_studies = 3L,
    age_range = "birth to 16.7 years (pediatric) plus healthy adults",
    weight_range = "0.7-71 kg (Study 982-028); adult weights not printed",
    sex_female_pct = NA_real_,
    disease_state = "Pediatric patients needing a fosphenytoin loading dose (status epilepticus, seizure treatment or prophylaxis; Study 982-028), children with severe malaria and status epilepticus given IV phenytoin (Ogutu 2003), and healthy adult men (Study 982-024).",
    dose_range = "Study 982-028: IV or IM fosphenytoin loading doses (mean 15.4-18.1 mg PE/kg by age group, mean infusion rate 2.18 mg PE/kg/min) and maintenance doses. Ogutu 2003: IV phenytoin 18 mg/kg over 20 min, then 2.5 mg/kg every 12 h. Study 982-024: 1200 mg PE IV fosphenytoin at 100 or 150 mg PE/min and 1200 mg IV phenytoin at 50 mg/min (three-way crossover).",
    regions = "Not stated (Ogutu 2003 was conducted in Kenya).",
    notes = "Review section 4.3 (pp. 25-27). Study 982-028 enrolled 115 pediatric patients (21 neonates, 33 infants, 45 children, 14 adolescents); Ogutu 2003 contributed 10 children of its IV phenytoin arm (median age 29 months, range 13-156 months); Study 982-024 enrolled 12 healthy adult men. The number of subjects in the analysis data set is not printed. 591 measurable (225 BLQ) total fosphenytoin and 772 measurable (109 BLQ) unbound phenytoin concentrations."
  )

  ini({
    # Fosphenytoin (parent; dosed in mg phenytoin equivalents) - Table 5, review p. 28
    lcl <- log(33.1); label("Fosphenytoin clearance CLf at 70 kg (L/h)") # Table 5 'CLf(exp(theta1))' = 33.1 L/h
    lvc <- log(6.5); label("Fosphenytoin central volume V1f at 70 kg (L)") # Table 5 'V1f(exp(theta2))' = 6.5 L
    lq <- log(3.8); label("Fosphenytoin intercompartmental clearance Qf at 70 kg (L/h)") # Table 5 'Qf(exp(theta3))' = 3.8 L/h
    lvp <- log(1.69); label("Fosphenytoin peripheral volume V2f at 70 kg (L)") # Table 5 'V2f(exp(theta4))' = 1.69 L
    lka <- fixed(log(1.52)); label("Fosphenytoin IM absorption rate constant K51 (1/h)") # Table 5 'K51(exp(theta11))' = 1.52 hr-1 FIX

    # Unbound phenytoin (active moiety) - Table 5, review p. 28
    lvmax_phenytoin <- log(483); label("Maximum elimination rate of unbound phenytoin VM at 70 kg (mg/day)") # Table 5 'VM(exp(theta5))' = 483 mg/day
    lkm_phenytoin <- fixed(log(0.729)); label("Unbound phenytoin concentration at half-maximal elimination rate Km (ug/mL)") # Table 5 'Km(exp(theta7))' = 0.729 mcg/mL FIX
    lvc_phenytoin <- log(197); label("Unbound phenytoin central volume V3 in an adult at 70 kg (L)") # Table 5 'V3(exp(theta6))' = 197 L
    lq_phenytoin <- log(474); label("Unbound phenytoin intercompartmental clearance Q at 70 kg (L/h)") # Table 5 'Q(exp(theta8))' = 474 L/h
    lvp_phenytoin <- log(293); label("Unbound phenytoin peripheral volume V4 at 70 kg (L)") # Table 5 'V4(exp(theta9))' = 293 L
    cov_child_vc_phenytoin <- 0.486; label("Multiplier on unbound phenytoin V3 in pediatric patients (unitless)") # Table 5 'exp(theta10)^pediatric' = 0.486
    vmax_eta_scale <- 0.231; label("Scale factor carrying the V3 random effect onto VM (unitless)") # Table 5 'SharedETAscale(theta12)' = 0.231

    # Allometric exponents, written into the Table 5 parameter formulas with no
    # uncertainty, hence fixed
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CLf, Qf, VM and Q (unitless)") # Table 5 '(WT/70)^0.75'
    cov_wt_vc <- fixed(1); label("Allometric exponent on V1f, V2f, V3 and V4 (unitless)") # Table 5 '(WT/70)^1'

    # Between-subject variability (log-normal variances)
    etalcl + etalvc ~ c(0.26, 0.143, 0.374) # Table 5 'Omega1.1 CLf' = 0.26, 'Omega2.1 COV CLf-V1f' = 0.143, 'Omega2.2 V1f' = 0.374
    etalvc_phenytoin ~ 0.75 # Table 5 'Omega3.3 V3' = 0.75 (CV 106%); shared with VM via vmax_eta_scale

    # Residual error: Table 5 prints sigma as variances; additive SDs are in
    # umol/L (footnote) and are converted to ug/mL with the phenytoin molecular
    # weight 252.26 g/mol (review p. 13): 1 umol/L = 0.25226 ug PE/mL.
    propSd_Cc_study24 <- sqrt(0.0688); label("Proportional residual SD, fosphenytoin, Study 982-024 adults (fraction)") # Table 5 'sigma2.2 propFos24' = 0.0688 (CV 26.2%)
    addSd_Cc_study24 <- sqrt(0.123) * 0.25226; label("Additive residual SD, fosphenytoin, Study 982-024 adults (ug/mL)") # Table 5 'sigma4.4 addFos24' = 0.123 (SD 0.351 umol/L)
    propSd_Cc_study28 <- sqrt(0.0959); label("Proportional residual SD, fosphenytoin, Study 982-028 pediatric (fraction)") # Table 5 'sigma6.6 propFos28' = 0.0959 (CV 31%)
    addSd_Cc_study28 <- sqrt(0.586) * 0.25226; label("Additive residual SD, fosphenytoin, Study 982-028 pediatric (ug/mL)") # Table 5 'sigma8.8 addFos28' = 0.586 (SD 0.766 umol/L)
    propSd_phenytoin_study24 <- sqrt(0.0306); label("Proportional residual SD, unbound phenytoin, Study 982-024 adults (fraction)") # Table 5 'sigma1.1 propUpht24' = 0.0306 (CV 17.5%)
    addSd_phenytoin_study24 <- sqrt(0.335) * 0.25226; label("Additive residual SD, unbound phenytoin, Study 982-024 adults (ug/mL)") # Table 5 'sigma3.3 addUpht24' = 0.335 (SD 0.579 umol/L)
    propSd_phenytoin_study28 <- sqrt(0.151); label("Proportional residual SD, unbound phenytoin, Study 982-028 pediatric (fraction)") # Table 5 'sigma5.5 propUpht28' = 0.151 (CV 38.8%)
    addSd_phenytoin_study28 <- fixed(0); label("Additive residual SD, unbound phenytoin, Study 982-028 pediatric (ug/mL)") # not printed: Table 5 skips sigma7.7; fixed to 0
  })
  model({
    # Individual parameters; allometric scaling to 70 kg (Table 5)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    ka <- exp(lka)

    # VM in mg/day converted to mg/h; ETA3 enters VM scaled by SharedETAscale
    # (Table 5 footnote: 'Omega VM = sharedETAscale*Omega3.3 V3 (ETA3 is shared
    # between V3 and VM)')
    vmax_phenytoin <- exp(lvmax_phenytoin + vmax_eta_scale * etalvc_phenytoin) * (WT / 70)^cov_wt_cl / 24
    km_phenytoin <- exp(lkm_phenytoin)
    vc_phenytoin <- exp(lvc_phenytoin + etalvc_phenytoin) * (WT / 70)^cov_wt_vc * cov_child_vc_phenytoin^CHILD
    q_phenytoin <- exp(lq_phenytoin) * (WT / 70)^cov_wt_cl
    vp_phenytoin <- exp(lvp_phenytoin) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k12_phenytoin <- q_phenytoin / vc_phenytoin
    k21_phenytoin <- q_phenytoin / vp_phenytoin

    # Cc_phenytoin is the UNBOUND phenytoin concentration (ug/mL): the sponsor
    # fitted unbound concentrations, so V3 is referenced to the unbound level
    # and central_phenytoin / V3 is unbound phenytoin, not total
    Cc_phenytoin <- central_phenytoin / vc_phenytoin

    # IM fosphenytoin doses enter depot, IV fosphenytoin doses enter central,
    # IV phenytoin doses enter central_phenytoin (all in mg phenytoin
    # equivalents). Fosphenytoin clearance is conversion to phenytoin, one mole
    # to one mole.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_phenytoin) <- kel * central -
      vmax_phenytoin * Cc_phenytoin / (km_phenytoin + Cc_phenytoin) -
      k12_phenytoin * central_phenytoin + k21_phenytoin * peripheral1_phenytoin
    d/dt(peripheral1_phenytoin) <- k12_phenytoin * central_phenytoin - k21_phenytoin * peripheral1_phenytoin

    # Total fosphenytoin concentration in ug PE/mL
    Cc <- central / vc

    # Study-specific residual error: Study 982-028 values for pediatric
    # subjects, Study 982-024 values for adults
    propSd <- CHILD * propSd_Cc_study28 + (1 - CHILD) * propSd_Cc_study24
    addSd <- CHILD * addSd_Cc_study28 + (1 - CHILD) * addSd_Cc_study24
    propSd_phenytoin <- CHILD * propSd_phenytoin_study28 + (1 - CHILD) * propSd_phenytoin_study24
    addSd_phenytoin <- CHILD * addSd_phenytoin_study28 + (1 - CHILD) * addSd_phenytoin_study24

    Cc ~ add(addSd) + prop(propSd)
    Cc_phenytoin ~ add(addSd_phenytoin) + prop(propSd_phenytoin)
  })
}
