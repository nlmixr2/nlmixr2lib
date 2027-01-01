Li_2020_ubrogepant_placebodelinked <- function() {
  description <- paste(
    "Exposure-response model for the 2-hour migraine pain endpoints of oral",
    "ubrogepant in adults treating a single moderate or severe migraine attack",
    "(pooled phase IIb trials PN006 and PN007; Li 2020, placebo-delinked",
    "sensitivity model). Same structure as the final model, except that",
    "the PR threshold increment (beta1) is estimated separately for the",
    "placebo arm and for the active arms, so the no-drug PR rate in an",
    "active arm is extrapolated from the active-dose data rather than set",
    "by the placebo arm (PLACEBO = 1 selects the placebo increment). A",
    "proportional-odds (cumulative-logit) model jointly describes 2-hour pain",
    "freedom (PF, pain intensity 0) and 2-hour pain relief (PR, pain intensity",
    "0 or 1) as one three-category ordinal endpoint, so that every PF",
    "responder is also a PR responder. Both cumulative logits share a",
    "baseline-headache-severity shift and an Emax drug term driven by the",
    "typical-individual plasma ubrogepant concentration 2 hours after the",
    "dose (C2hour). The concentration comes from the authors' fixed",
    "typical-value population PK layer (Li 2018), reproduced from the",
    "published NONMEM control stream: two compartments, zero-order input",
    "of duration D1 into a depot (dose records need rate = -2) followed by",
    "lagged first-order absorption, clearance and bioavailability fixed at",
    "their values for a migraine patient dosed during an attack, and a",
    "switch between the phase II spray-dried oral compressed tablet (SD-OCT)",
    "and the phase III low-compression hot-melt extrusion (HME) tablet. No",
    "random effects: the probabilities are typical-individual predictions",
    "and are only meaningful at an observation 2 hours after the dose. The",
    "final model is modellib('Li_2020_ubrogepant')."
  )
  reference <- paste(
    "Li CC, Voss T, Kowalski K, Yang B, Kleijn HJ, Jones CJ, Bosch R,",
    "Michelson D, DeAngelis M, Xu Y, Xie I, Kothare PA. Making",
    "Better Dose Decisions: Using Exposure-Response Modeling to Integrate",
    "Efficacy Outcome of Two Phase IIb Clinical Trials of Ubrogepant for",
    "Migraine Treatment. Clin Transl Sci. 2020;13(3):482-490.",
    "doi:10.1111/cts.12730.",
    "PK layer: Li CC et al. Population PK analyses of ubrogepant (MK-1602),",
    "a CGRP receptor antagonist: enriching in-clinic plasma PK sampling with",
    "outpatient dried blood spot sampling. J Clin Pharmacol.",
    "2018;58(3):294-303 (values as fixed in the Li 2020 supplementary",
    "NONMEM code)."
  )
  vignette <- "Li_2020_ubrogepant"
  dosing <- "depot"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "nM"
  )

  covariateData <- list(
    SEXF = list(
      description = "Biological sex, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "PK covariate on the central volume, V2 = 427.286 *",
        "exp(-0.179533 * SEXF) L (supplementary code THETA(56) 'VC_SEX').",
        "The control stream's SEX column is 1 for female: with SEX = 0 the",
        "packaged PK layer reproduces the 'fasted male participants with",
        "migraine' profiles of Figure S7. 87.0% of the analysis population",
        "was female (Table 1)."
      ),
      source_name = "SEX"
    ),
    HEADACHE_SEV_BL = list(
      description = "Severe (grade 3) rather than moderate (grade 2) headache pain intensity at the time of dosing",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (moderate baseline headache)",
      notes = paste(
        "SEVERE = 1 if PS0 = 3 in the supplementary code. Additive shift",
        "of -0.575 on both cumulative logits (Table 2 'Headache severity',",
        "placebo-delinked column).",
        "Eligible attacks were moderate or severe, so 0 and 1 cover the",
        "population; 32.4% of participants had a severe baseline headache",
        "(Table 1)."
      ),
      source_name = "PS0"
    ),
    PLACEBO = list(
      description = "Randomized to the placebo arm, 1 = placebo, 0 = an active ubrogepant dose",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (active-treatment arm)",
      notes = paste(
        "Selects the PR threshold increment: BP1 = B0 + THETA(69) when",
        "DOSE = 0 and BT1 = B0 + THETA(83) otherwise (supplementary code",
        "for the placebo-delinked model). Set PLACEBO = 1 with no",
        "ubrogepant dose for placebo subjects. A no-drug prediction with",
        "PLACEBO = 0 is the model-extrapolated placebo rate of Scenario C",
        "(Table 2 'beta1,trt', 36.4% PR)."
      ),
      source_name = "DOSE"
    ),
    FORM_UBROGEPANT_HME = list(
      description = "Ubrogepant low-compression hot-melt extrusion (HME) tablet, 1 = HME, 0 = spray-dried oral compressed tablet (SD-OCT)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (SD-OCT, the phase II formulation)",
      notes = paste(
        "Per-dose formulation switch for ka, F1 and the absorption lag",
        "(supplementary code FORM = 1 for SD-OCT and FORM = 4 for the",
        "low-compression HME tablet, 'HME_Low' in Figures 2 and S7). All",
        "E-R data came from SD-OCT; the HME branch is used for the phase",
        "III dose predictions (Figures 2 to 4). The SD-OCT bioavailability",
        "carries the migraine-attack reduction of the control stream; the",
        "HME branch has none, as written in the code."
      ),
      source_name = "FORM"
    )
  )

  covariatesDataExcluded <- list(
    TRIPTAN = list(
      description = "Historical triptan responder status (naive, low responder, high responder)",
      units = "(categorical)",
      type = "categorical",
      notes = "Tested on the placebo logit and on Emax (supplementary code THETA(72), (73), (78), (79)); fixed to 0 in the final model."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Tested on the placebo logit and on Emax (THETA(77), (82)); fixed to 0 in the final model."
    ),
    CAFFEINE = list(
      description = "Caffeine consumption within 2 hours before dosing",
      units = "(binary)",
      type = "binary",
      notes = "Tested on the placebo logit and on Emax (THETA(75), (80)); fixed to 0 in the final model."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "ubrogepant", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ubrogepant", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ubrogepant", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 793,
    n_studies = 2,
    age_range = "18-65 years",
    age_median = "40 years",
    weight_range = "41.7-175.5 kg",
    weight_median = "75.8 kg",
    sex_female_pct = 87.0,
    race_ethnicity = c(White = 70.4, Black = 13.5, Asian = 1.1, Hispanic = 11.4, Other = 3.7),
    disease_state = "Adults with migraine with or without aura (>= 1 year history, 2-8 moderate or severe attacks per month) treating a single moderate or severe migraine attack",
    dose_range = "Single oral dose of ubrogepant 1, 10, 25, 50 or 100 mg (SD-OCT; PN006 also 2.5 and 5 mg) or placebo",
    regions = "Multicenter (United States)",
    baseline_headache = "67.6% moderate, 32.4% severe",
    notes = paste(
      "Li 2020 Table 1: 630 PN006 and 163 PN007 participants with 2-hour",
      "PR and PF responses (793 of 1,029 randomized). Triptan response",
      "status 36.3% naive, 35.2% low, 28.5% high; caffeine within 2 h of",
      "dosing 17.0%; food within 2 h 54.2%. PK samples (dried blood spot",
      "and plasma) were collected in PN007 only; C2hour for every",
      "participant was the typical-individual prediction of the population",
      "PK model."
    )
  )

  paper_specific_compartments <- c("headache_pain_2h")

  ini({
    # ---- Population PK layer (Li 2018), every value FIXED in the Li 2020
    #      supplementary NONMEM code for the E-R fit. Volumes in L, rate
    #      constants in 1/h, times in h. The dose amount is converted to nM
    #      in model() with the molecular weight of ubrogepant.
    lcl <- fixed(log(111.640)); label("Apparent clearance in a healthy participant (L/h)") # Supplement code THETA(1) 'Clearance' = 111.640 FIXED
    cov_patient_cl <- fixed(-0.449422); label("Log-scale shift of CL in a migraine patient (unitless)") # THETA(59) 'CL_Disease' = -0.449422 FIXED; HEAL = 1 for every E-R record
    lvc <- fixed(log(427.286)); label("Apparent central volume in a male (L)") # THETA(2) 'Central Volume' = 427.286 FIXED
    cov_sexf_vc <- fixed(-0.179533); label("Log-scale shift of Vc in a female (unitless)") # THETA(56) 'VC_SEX' = -0.179533 FIXED
    lq <- fixed(log(13.2628)); label("Apparent intercompartmental clearance (L/h)") # THETA(4) 'Clearance Q' = 13.2628 FIXED
    lvp <- fixed(log(238.293)); label("Apparent peripheral volume (L)") # THETA(5) 'Peripheral Volume' = 238.293 FIXED
    ld1 <- fixed(log(0.404137)); label("Duration of the zero-order input into the depot (h)") # THETA(13) 'Common D1' = 0.404137 FIXED
    lka <- fixed(log(0.966598)); label("First-order absorption rate constant, SD-OCT (1/h)") # THETA(7) 'KaOCT' = 0.966598 FIXED; Ka_Migraine THETA(60) = 0
    lka_hme <- fixed(log(7.70373)); label("First-order absorption rate constant, low-compression HME tablet (1/h)") # THETA(21) 'KaHME_LowCompre' = 7.70373 FIXED
    lfdepot <- fixed(log(1)); label("Relative bioavailability of SD-OCT outside a migraine attack (fraction)") # THETA(10) 'F1OCT' = 1 FIXED (reference)
    cov_attack_fdepot <- fixed(-0.313590); label("Log-scale shift of SD-OCT F1 when dosed during a migraine attack (unitless)") # THETA(61) 'F1_Migraine' = -0.313590 FIXED; MIGRAINE = 1 for every E-R record
    lfdepot_hme <- fixed(log(1.13816)); label("Relative bioavailability of the low-compression HME tablet (fraction)") # THETA(25) 'F1HME_LowCompre' = 1.13816 FIXED
    ltlag <- fixed(log(0.119507)); label("Absorption lag time, SD-OCT (h)") # THETA(29) 'ALAG1OCT' = 0.119507 FIXED
    ltlag_hme <- fixed(log(0.218030)); label("Absorption lag time, low-compression HME tablet (h)") # THETA(33) 'ALAG1HME' = 0.218030 x THETA(34) 'ALAG1HMEL' = 1 FIXED

    # ---- Exposure-response layer (Li 2020 Table 2, placebo-delinked model
    #      column; supplement code THETA(68) to THETA(71), THETA(76) and
    #      THETA(83)).
    logite0 <- -2.32; label("No-drug cumulative logit of 2-hour pain freedom, moderate baseline headache, beta0 (unitless)") # Table 2 placebo-delinked 'beta0 (%PF)' = -2.32 +/- 0.21 (8.9%)
    logitstep1 <- 1.76; label("Increment from the PF logit to the PR logit in the active arms, beta1,trt (unitless)") # Table 2 placebo-delinked 'beta1,trt (%PR)' = 1.76 +/- 0.10 (36.4%)
    logitstep1_placebo <- 2.30; label("Increment from the PF logit to the PR logit in the placebo arm, beta1,pbo (unitless)") # Table 2 placebo-delinked 'beta1,pbo (%PR)' = 2.30 +/- 0.24 (49.5%)
    cov_headache_sev_bl_logit <- -0.575; label("Shift of both cumulative logits for a severe baseline headache (unitless)") # Table 2 placebo-delinked 'Headache severity' = -0.575 +/- 0.151
    emax <- 1.31; label("Maximum drug effect on both cumulative logits (unitless)") # Table 2 placebo-delinked 'Emax' = 1.31 +/- 0.24
    lec50 <- log(20.2); label("Typical-individual C2hour at half-maximal effect (nM)") # Table 2 placebo-delinked 'EC50 (nM)' = 20.2 +/- 16.1; code label 'Conc (uM)', so the estimate is 0.0202 uM
  })

  model({
    # Molecular weight of ubrogepant (C29H26F3N5O3), g/mol, to convert the
    # mg/L central concentration to nM.
    mw_ubrogepant <- 549.55

    # ---- PK layer. HEAL = 1 (migraine patient) and MIGRAINE = 1 (dosed
    #      during an attack) are hard-coded in the authors' E-R control
    #      stream, so the patient and attack terms always apply; the attack
    #      reduction of F1 is on the SD-OCT branch only, as in the code.
    cl <- exp(lcl + cov_patient_cl)
    vc <- exp(lvc + cov_sexf_vc * SEXF)
    q <- exp(lq)
    vp <- exp(lvp)
    d1 <- exp(ld1)
    ka <- exp(lka) * (1 - FORM_UBROGEPANT_HME) + exp(lka_hme) * FORM_UBROGEPANT_HME
    fdepot <- exp(lfdepot + cov_attack_fdepot) * (1 - FORM_UBROGEPANT_HME) +
      exp(lfdepot_hme) * FORM_UBROGEPANT_HME
    tlag <- exp(ltlag) * (1 - FORM_UBROGEPANT_HME) + exp(ltlag_hme) * FORM_UBROGEPANT_HME

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- fdepot
    alag(depot) <- tlag
    dur(depot) <- d1

    Cc <- central / vc / mw_ubrogepant * 1e6

    # ---- Exposure-response layer, evaluated at the 2-hour observation:
    #      Cc there is the typical-individual C2hour (supplement code
    #      'CP = F' in $ERROR). Category 1 = pain freedom (pain intensity
    #      0), 2 = pain relief without freedom (intensity 1), 3 = no pain
    #      relief (intensity 2 or 3), the paper's DV = 0, 1, 2 plus one.
    ec50 <- exp(lec50)
    drug_effect <- emax * Cc / (ec50 + Cc)
    logit_pf2h <- logite0 + cov_headache_sev_bl_logit * HEADACHE_SEV_BL + drug_effect
    logit_pr2h <- logit_pf2h + logitstep1 * (1 - PLACEBO) + logitstep1_placebo * PLACEBO
    prob_headache_free_2h <- expit(logit_pf2h)
    prob_headache_relief_2h <- expit(logit_pr2h)
    prob_headache_relief_not_free_2h <- prob_headache_relief_2h - prob_headache_free_2h

    headache_pain_2h ~ c(prob_headache_free_2h, prob_headache_relief_not_free_2h)
  })
}
