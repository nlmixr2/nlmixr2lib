Bardol_2025_clonidine_midazolam_comfortb <- function() {
  description <- paste0(
    "Joint pharmacokinetic-pharmacodynamic model of the COMFORT-Behavior ",
    "(COMFORT-B) sedation score for intravenous clonidine and midazolam in ",
    "mechanically ventilated, critically ill children (0-6 years) in the ",
    "pediatric intensive care unit (CloSed trial). Each child receives ",
    "either clonidine or midazolam; the two arms are combined additively in ",
    "one model. Clonidine (bare canonical names) and midazolam (suffixed ",
    "_midazolam) are each driven by a one-compartment PK model fixed to the ",
    "trial's final PK estimates, with allometric weight scaling and PMA ",
    "maturation of clearance. Co-administered propofol enters the midazolam ",
    "arm as a kinetic-pharmacodynamic (K-PD) Emax effect fixed to published ",
    "values. The score is an inhibitory sigmoid Emax driver subtracted from a ",
    "baseline that, for children who underwent major surgery under ",
    "anesthesia, follows a washout (postanesthesia) Emax recovery in time ",
    "after surgery; non-surgical clonidine patients use an estimated baseline ",
    "and non-surgical midazolam patients their observed baseline score. IIV ",
    "on the PK parameters and on each drug's EC50; proportional residual ",
    "error per arm."
  )
  reference <- paste(
    "Bardol M, Sheng Y, Baarslag MA, Ceci A, Dorje F, Ilmoja ML, Larsson P,",
    "Lonnqvist PA, Metsvaht T, Pokorna P, Rascher W, van Rosmalen J,",
    "Schroth M, Simonetti A, Tibboel D, Toni I, Tuleu C, Volkl TMK,",
    "Anderson BJ, Wimmer S, Standing JF, Neubert A.",
    "Pharmacokinetic and Pharmacodynamic Modeling of Clonidine and Midazolam",
    "for Sedation in Pediatric Intensive Care.",
    "Paediatr Anaesth. 2025;35(12):1053-1062.",
    "doi:10.1111/pan.70050.",
    sep = " "
  )
  vignette <- "Bardol_2025_clonidine_midazolam_sedation"
  paper_specific_parameters <- c("pma_tm50", "pma_tm50_midazolam")
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  # Dosing compartments: clonidine into central, midazolam into
  # central_midazolam, and propofol into the K-PD depot. Declared so the
  # convention checker and the article-dose scanner recognize the two
  # non-canonical dose targets.
  dosing <- c("central", "central_midazolam", "depot_kpd_propofol")

  compartmentData <- list(
    central = list(analyte = "clonidine", units = "ug", specimen = "plasma", verified = FALSE),
    central_midazolam = list(analyte = "midazolam", units = "ug", specimen = "plasma", verified = FALSE),
    depot_kpd_propofol = list(analyte = "propofol", units = "ug", specimen = "not applicable", verified = FALSE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling with fixed exponents centred at 70 kg on both drugs' PK: clearances x (WT/70)^0.75 and volumes x (WT/70)^1 (Methods 'Pharmacometric Modeling'). Time-fixed per subject in the source analysis.",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age (gestational age at birth plus postnatal age)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "WEEKS, not the register-default months (see the PAGE entry in inst/references/covariate-columns.md). Drives the sigmoidal maturation fraction PAGE^Hill / (PMA50^Hill + PAGE^Hill) on each drug's clearance, with parameters fixed to published literature values: clonidine PMA50 = 61.6 weeks, Hill = 2.42 (Larsson et al.); midazolam PMA50 = 73.6 weeks, Hill = 3 (Anderson et al.) (Table 2). Time-varying.",
      source_name = "PMA"
    ),
    PRIOR_SURG = list(
      description = "Prior major surgery under anesthesia before the investigational product",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no prior major surgery)",
      notes = "1 = the child underwent major surgery under anesthesia before starting sedation, 0 = no surgery. Selects the baseline branch of the PD model: a surgery child's baseline follows the postanesthesia washout BASE + Emax_pa * TPS / (TPS50 + TPS); a non-surgery child uses an estimated baseline (clonidine, B0) or the observed baseline COMFORTB_BL (midazolam) (Methods 'Pharmacometric-Pharmacodynamic Modeling'; Supplement S7 $ERROR IF (SURG.EQ.1 ...) / IF (SURG.EQ.0 ...)). Table 1 surgery (yes/no): clonidine 7/8, midazolam 11/2. Source column SURG. Time-fixed per subject.",
      source_name = "SURG"
    ),
    T_POST_SURG = list(
      description = "Time after the end of major surgery",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "Hours elapsed since the end of surgery, driving the postanesthesia washout Emax recovery of the baseline score toward SMAX = BASE + PAEMAX (Methods, adapted from Peeters et al. reference [20]; Supplement S7 $ERROR: PNSP = BASE + PAEMAX * TPS / (TPS50 + TPS)). Only meaningful for PRIOR_SURG = 1 records; set 0 otherwise. Source column TPS. Time-varying.",
      source_name = "TPS"
    ),
    COMFORTB_BL = list(
      description = "Observed pre-treatment baseline COMFORT-B sedation score",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = "The child's observed baseline COMFORT-B score (6-30/31 scale) used as the fixed baseline for non-surgical midazolam patients (Supplement S7 $ERROR: IF (SURG.EQ.0.AND.FLAG.EQ.2) PNSP = B2, where B2 is read from the data, not estimated). Methods 'Pharmacometric-Pharmacodynamic Modeling': 'In the midazolam model, the baseline scores were set to the individual observed values whereas the baseline was a parameter estimated in the clonidine model.' Only used when PRIOR_SURG = 0 on a midazolam record; supply any in-range value otherwise (it does not enter the clonidine score). Source item B2. Time-fixed per subject.",
      source_name = "B2"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 28L,
    n_studies = 1L,
    age_range = "0-6 years (gestational age at birth 36.3-40 weeks; postmenstrual age 36.3-371.9 weeks)",
    age_median = "postmenstrual age 45.9 weeks (clonidine arm), 40.1 weeks (midazolam arm)",
    weight_range = "2.0-16.7 kg",
    weight_median = "4.0 kg (clonidine arm), 3.3 kg (midazolam arm)",
    sex_female_pct = 50.0,
    race_ethnicity = NULL,
    disease_state = "Mechanically ventilated, critically ill children in the pediatric intensive care unit requiring continuous sedation for at least 24 h; 15 received clonidine and 13 midazolam. 18 of 28 underwent major surgery under anesthesia before the investigational product; 16 of 28 received bridging propofol. All received continuous morphine for background analgesia (no significant morphine effect on the score was found).",
    dose_range = "IV clonidine 2-4 ug/kg loading dose then 1-3 ug/kg/h; IV midazolam 200 ug/kg loading dose then 100-200 ug/kg/h; both titrated per a sedation algorithm. Propofol allowed as bridging sedation only in the first 30 min after the investigational product.",
    regions = "Five European centers (CloSed trial; EudraCT 2014-003582-24, NCT02509273).",
    notes = "CloSed trial, prematurely terminated. All 28 patients contributed to the PKPD model: 317 COMFORT-B scores (midazolam) and 306 (clonidine). COMFORT-B score range 6-31 (Methods); baseline COMFORT-B median 13 (clonidine), 12 (midazolam). The joint model fixes the midazolam PD parameters to the separate midazolam PKPD model and estimates the clonidine PD parameters; TPS50 is shared across both arms. A baseline score of 15 was used in the authors' simulations (Methods 'Simulations')."
  )

  ini({
    # ===================================================================
    # PK sub-models (fixed to the trial's final PK estimates, Table 2),
    # standardized to a 70 kg reference adult. Clonidine carries the bare
    # canonical names; midazolam carries the _midazolam suffix. Dose in ug,
    # V in L, CL in L/h so amount / V is ug/L = ng/mL. The PK parameters are
    # not re-estimated in the joint PKPD fit, which uses individual predicted
    # concentrations as drivers; IIV is retained here so a simulation
    # reproduces the published between-subject spread.
    # -------------------------------------------------------------------
    # Clonidine PK
    lcl <- log(28.0); label("Clonidine clearance at full maturation (L/h)") # Table 2 'CLclon 28.0'
    lvc <- log(202.4); label("Clonidine central volume of distribution (L)") # Table 2 'Vclon 202.4'
    # Midazolam PK (formation = total clearance; metabolite omitted here as it
    # does not drive the COMFORT-B score -- see the vignette and the full
    # Bardol_2025_midazolam.R model).
    lcl_midazolam <- log(33.4); label("Midazolam formation (total) clearance at full maturation (L/h)") # Table 2 'CLmmid 33.4'
    lvc_midazolam <- log(85.8); label("Midazolam central volume of distribution (L)") # Table 2 'Vmid 85.8'

    # Fixed allometric exponents shared by both drugs, centred at 70 kg
    # (Methods: 0.75 for clearances, 1 for volumes).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL (unitless)") # Methods 'Pharmacometric Modeling'
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V (unitless)") # Methods 'Pharmacometric Modeling'

    # Sigmoidal PMA maturation of clearance, fixed per drug (Table 2).
    pma_tm50 <- fixed(61.6); label("Clonidine postmenstrual age at 50% of mature clearance (week)") # Table 2 'PMA_50clon 61.6 FIX'
    pma_hill <- fixed(2.42); label("Clonidine Hill coefficient of the PMA maturation (unitless)") # Table 2 'Hillclon 2.42 FIX'
    pma_tm50_midazolam <- fixed(73.6); label("Midazolam postmenstrual age at 50% of mature clearance (week)") # Table 2 'PMA_50mid 73.6 FIX'
    pma_hill_midazolam <- fixed(3); label("Midazolam Hill coefficient of the PMA maturation (unitless)") # Table 2 'Hillmid 3 FIX'

    # PK IIV -- Table 2, encoded as omega^2 = (IIV% / 100)^2 (see the vignette
    # Assumptions and deviations).
    etalcl ~ 0.496^2  # Table 2 'IIV CLclon (%) 49.6'
    etalvc ~ 0.877^2  # Table 2 'IIV Vclon (%) 87.7'
    etalcl_midazolam ~ 0.917^2  # Table 2 'IIV CLmmid (%) 91.7'
    etalvc_midazolam ~ 1.334^2  # Table 2 'IIV Vmid (%) 133.4'

    # ===================================================================
    # PD (joint COMFORT-B model, Table 3 / Supplement S7). The score is
    #   baseline - IMP effect (- propofol effect for midazolam).
    # -------------------------------------------------------------------
    # Shared PD structure
    lrbase <- fixed(log(6)); label("Baseline COMFORT-B score at the end of surgery; COMFORT-B 6-30/31 scale (unitless)") # Table 3 'BASE 6 FIX' (minimal COMFORT-B, complete anesthesia)
    emax <- fixed(6); label("Maximum drug effect on the COMFORT-B score; COMFORT-B points (unitless)") # Table 3 'Emax 6 FIX'
    hill <- fixed(1); label("Hill coefficient of the inhibitory sigmoid Emax (unitless)") # Supplement S7 $THETA(3) HILL 1 FIX
    lt50max <- log(0.11); label("Time after surgery at half-maximum postanesthesia effect (h)") # Table 3 'TPS50 (h) 0.11 (68)' (shared by both drugs)

    # Clonidine PD (estimated in the joint fit)
    lec50 <- log(2.73); label("Clonidine EC50 for the COMFORT-B effect (ng/mL)") # Table 3 'Clonidine EC50 (ng/mL) 2.73 (9)'
    le0 <- log(15.6); label("Clonidine baseline COMFORT-B score, non-surgery; COMFORT-B 6-30/31 scale (unitless)") # Table 3 'Clonidine B0 15.6 (4)'
    lemax_postanesthesia <- fixed(log(11.8)); label("Clonidine maximal postanesthesia washout effect, SMAX - BASE; COMFORT-B points (unitless)") # Table 3 'Clonidine PAEMAX 11.8 FIX'
    etalec50 ~ 5.25^2  # Table 3 'Clonidine IIV EC50 (%) 525' -> omega^2 = 5.25^2
    propSd_comfortb <- 0.282; label("Clonidine arm proportional residual error (fraction)") # Table 3 'Clonidine Err prop (%) 28.2 (14)'

    # Midazolam PD (fixed to the separate midazolam PKPD model)
    lec50_midazolam <- fixed(log(186.0)); label("Midazolam EC50 for the COMFORT-B effect (ng/mL)") # Table 3 'Midazolam EC50 (ng/mL) 186.0'
    lemax_postanesthesia_midazolam <- fixed(log(9.3)); label("Midazolam maximal postanesthesia washout effect, SMAX - BASE; COMFORT-B points (unitless)") # Table 3 'Midazolam PAEMAX 9.3'
    etalec50_midazolam ~ fixed(6.06)  # Supplement S7 $OMEGA 6.06 FIX on midazolam EC50 (Table 3 prints sqrt(6.06) x 100 = 246.6%)
    propSd_comfortb_midazolam <- 0.249; label("Midazolam arm proportional residual error (fraction)") # Table 3 'Midazolam Err prop (%) 24.9'

    # Propofol K-PD (midazolam arm only; fixed to published values, reference [22])
    lkel_propofol <- fixed(log(9.57)); label("Propofol K-PD elimination rate constant (1/h)") # Supplement S7 $THETA(7) KDE 9.57 FIX
    emax_propofol <- fixed(6); label("Propofol maximal effect on the COMFORT-B score; COMFORT-B points (unitless)") # Supplement S7 $ERROR EMAXP = 6
    lec50_propofol <- fixed(log(1.76)); label("Propofol K-PD amount at half-maximum effect (ug)") # Supplement S7 $ERROR EC50P = 1.76
  })

  model({
    # PAGE (postmenstrual age) carried in weeks.
    # --- Clonidine PK ---
    maturation_cl <- PAGE^pma_hill / (pma_tm50^pma_hill + PAGE^pma_hill)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * maturation_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc

    # --- Midazolam PK ---
    maturation_cl_midazolam <-
      PAGE^pma_hill_midazolam / (pma_tm50_midazolam^pma_hill_midazolam + PAGE^pma_hill_midazolam)
    cl_midazolam <- exp(lcl_midazolam + etalcl_midazolam) * (WT / 70)^cov_wt_cl * maturation_cl_midazolam
    vc_midazolam <- exp(lvc_midazolam + etalvc_midazolam) * (WT / 70)^cov_wt_vc
    k12_midazolam <- cl_midazolam / vc_midazolam

    # --- Propofol K-PD ---
    kel_propofol <- exp(lkel_propofol)

    # --- PD derived parameters ---
    rbase <- exp(lrbase)
    e0 <- exp(le0)
    t50max <- exp(lt50max)
    ec50 <- exp(lec50 + etalec50)
    ec50_midazolam <- exp(lec50_midazolam + etalec50_midazolam)
    ec50_propofol <- exp(lec50_propofol)
    emax_postanesthesia <- exp(lemax_postanesthesia)
    emax_postanesthesia_midazolam <- exp(lemax_postanesthesia_midazolam)

    # --- ODEs ---
    d / dt(central) <- -kel * central
    d / dt(central_midazolam) <- -k12_midazolam * central_midazolam
    d / dt(depot_kpd_propofol) <- -kel_propofol * depot_kpd_propofol

    Cc <- central / vc
    Cc_midazolam <- central_midazolam / vc_midazolam

    # --- Baseline / postanesthesia (washout) ---
    # Surgery child: baseline recovers from BASE toward BASE + PAEMAX with time
    # after surgery. Non-surgery child: estimated B0 (clonidine) or observed
    # COMFORTB_BL (midazolam). (Supplement S7 $ERROR.)
    pa_clon <- rbase + emax_postanesthesia * T_POST_SURG / (t50max + T_POST_SURG)
    pnsp_clon <- PRIOR_SURG * pa_clon + (1 - PRIOR_SURG) * e0
    pa_mid <- rbase + emax_postanesthesia_midazolam * T_POST_SURG / (t50max + T_POST_SURG)
    pnsp_mid <- PRIOR_SURG * pa_mid + (1 - PRIOR_SURG) * COMFORTB_BL

    # --- Inhibitory sigmoid Emax drug effects (score reductions) ---
    cef <- emax * Cc^hill / (ec50^hill + Cc^hill)
    mef <- emax * Cc_midazolam^hill / (ec50_midazolam^hill + Cc_midazolam^hill)
    pef <- emax_propofol * depot_kpd_propofol / (ec50_propofol + depot_kpd_propofol)

    # --- Predicted COMFORT-B scores ---
    # Clonidine arm (S7 FLAG = 2): score = baseline - clonidine effect.
    # Midazolam arm (S7 FLAG = 1): score = baseline - midazolam - propofol.
    comfortb <- pnsp_clon - cef
    comfortb_midazolam <- pnsp_mid - mef - pef

    comfortb ~ prop(propSd_comfortb)
    comfortb_midazolam ~ prop(propSd_comfortb_midazolam)
  })
}
