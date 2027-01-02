FDA_2019_glucagon_pkpd <- function() {
  description <- paste(
    "Sequential population PK and glucose PD model for nasal glucagon (BAQSIMI)",
    "and injectable glucagon (intramuscular / subcutaneous), fitted by the",
    "sponsor (Eli Lilly) across six clinical studies and reviewed by FDA in the",
    "NDA 210134 pediatric clinical pharmacology review. One-compartment PK with",
    "first-order absorption, an absorption lag for the nasal route, bioavailability",
    "fixed to 1 for injectable glucagon (the reference route) and reduced for the",
    "nasal route, fixed allometric scaling on CL/F and V/F, and an additive",
    "endogenous baseline glucagon. Glucose is described by an indirect-response",
    "model in which glucagon stimulates the glucose production rate (Emax on Kin),",
    "with an exponentially waning carryover of insulin-induced hypoglycaemia on the",
    "glucose elimination rate.",
    sep = " "
  )
  reference <- paste(
    "US Food and Drug Administration, Center for Drug Evaluation and Research.",
    "Pediatric Clinical Pharmacology Review, NDA 210134 ORIG-1 (glucagon nasal",
    "powder, BAQSIMI; Eli Lilly and Company). Decision date 2019-07-24.",
    "Reference ID 4468267. Section 4.2, Tables 8-9.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/480_210134%20glucagon%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2019_glucagon"
  units <- list(time = "h", dosing = "mg", concentration = "pg/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight, the allometric size covariate on CL/F and V/F",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Standard allometry with reference weight 70 kg: exponent 0.75 (fixed) on",
        "CL/F and 1 (fixed) on V/F (Section 4.2 Covariate Model Development,",
        "'standard allometry scaling factors were applied to CL and V'). The",
        "reference weight and exponents are not tabulated in Table 8; 70 kg with",
        "the canonical 0.75 / 1 exponents reproduces the adult and paediatric VPCs",
        "(Figure 25) and the Study IGBI 2 mg / 3 mg profiles (Figure 27). Baseline",
        "value."
      ),
      source_name = "WT"
    ),
    ROUTE_INTRANASAL = list(
      description = "Intranasal (nasal glucagon, NG) administration indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (injectable glucagon: intramuscular or subcutaneous, the structural reference with F1 = 1)",
      notes = paste(
        "Nasal administration reduces relative bioavailability (F1 x (1 - 0.843))",
        "and speeds absorption (Ka x (1 + 0.698)); the absorption lag and the",
        "finer-particle study effect apply only to the nasal route (Table 8",
        "footnotes c-d). Per-dose-record covariate."
      ),
      source_name = "I1 (route = nasal)"
    ),
    STUDY_IGBG_IGBI = list(
      description = "Finer-particle nasal-glucagon studies IGBG and IGBI indicator.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (the other nasal / injectable studies)",
      notes = paste(
        "Studies IGBG and IGBI used a finer glucagon particle size with higher",
        "relative bioavailability (F1 x (1 + 0.809)) and faster absorption",
        "(Ka x (1 + 0.304)); the effect is a nasal-powder property, so it is",
        "gated by the nasal route (Table 8 footnotes c-d, STDY = 4 (IGBG) or",
        "STDY = 7 (IGBI); Reviewer's Comments p. 43, relative bioavailability of",
        "NG was 28% in Study IGBI = 0.157 x 1.809). Per-record covariate."
      ),
      source_name = "I2 (STDY = IGBG or IGBI)"
    ),
    STUDY_IGBB_IGBG = list(
      description = "Pooled studies IGBB and IGBG indicator (glucose PD stratum).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (studies IGBA, IGBC, IGBI, the PD reference stratum)",
      notes = paste(
        "Studies IGBB and IGBG have 83% higher Emax and 32% lower Kin",
        "(Table 9 footnotes c and e; Section 4.2 PD Results). Per-record covariate."
      ),
      source_name = "I1 / COV (study = IGBB or IGBG)"
    ),
    STUDY_IGBG = list(
      description = "Study IGBG indicator (glucose PD EC50 stratum).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (all other studies)",
      notes = paste(
        "Study IGBG has 80% higher EC50 (Table 9 row 'Increase in EC50 for IGBG'",
        "= 0.804 and Section 4.2 PD Results p. 39 prose). Table 9 footnote d reads",
        "'study IGBB' but the parameter-row label, the prose, and the Figure 26",
        "VPC assign the effect to IGBG; the maintainers follow IGBG. Per-record",
        "covariate."
      ),
      source_name = "I1 (study = IGBG)"
    ),
    GLU_BL = list(
      description = "Baseline (pre-dose) blood glucose, measured immediately before glucagon dosing (typically after insulin-induced hypoglycaemia).",
      units = "mg/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Centred at 54.00 mg/dL on Kin (exponential) and Emax (linear); lower",
        "baseline glucose is associated with higher Emax and lower Kin (Table 9",
        "footnotes c and e). Also sets the initial condition of the glucose state",
        "(the system is initialised to the observed baseline rather than to the",
        "Kin/Kout steady state, Section 4.2 PD). Study median baseline glucose",
        "was 40 mg/dL (Section 4.2 simulation). Baseline value."
      ),
      source_name = "baseline glucose"
    ),
    INSULIN_INDUCED_HYPOGLYCEMIA = list(
      description = "Pre-dose insulin-induced hypoglycaemia indicator (blood glucose lowered with exogenous insulin before glucagon).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no insulin induction: studies IGBD, IGBG)",
      notes = paste(
        "Gates the exponentially waning carryover of insulin on the glucose",
        "elimination rate Kout (Section 4.2 PD, 'Kout_t = Kout_ss * (1 + Ins_eff *",
        "exp(-k*t))'). Insulin induction was used in studies IGBA, IGBB, IGBC and",
        "IGBI (Table 7 note). Per-record covariate."
      ),
      source_name = "Insulin induction"
    ),
    OCC = list(
      description = "Dosing-occasion index for the inter-occasion variability on bioavailability (F1) and absorption rate (Ka).",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table 8 reports inter-occasion variability on F1 (57.3%) and Ka (48.6%)",
        "because many subjects received glucagon on more than one occasion (one",
        "injectable dose and one nasal dose, or several nasal doses). The review",
        "does not fix the number of occasions; two occasions are encoded here",
        "(the common injectable-then-nasal design), each carrying the same IOV",
        "variance. Set OCC to the occasion index of each dosing interval; a",
        "single-occasion simulation may use OCC = 1 throughout."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "glucagon",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "glucagon",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    ),
    glucose = list(
      analyte = "glucose",
      units = "mg/dL",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 6L,
    age_range = "paediatric and adult (Studies IGBA, IGBB, IGBC, IGBD, IGBG, IGBI)",
    disease_state = "type 1 and type 2 diabetes mellitus (and healthy adults in the dose-selection study IGBD)",
    dose_range = "0.5-6 mg nasal glucagon; 0.5-1 mg injectable (intramuscular / subcutaneous) glucagon",
    notes = paste(
      "Six clinical studies in the population PK analysis (IGBA, IGBB, IGBC, IGBD,",
      "IGBG, IGBI); five in the PD analysis (IGBD excluded). The exact subject",
      "count is not tabulated in the review. Baseline glucose was lowered with",
      "insulin before glucagon in Studies IGBA, IGBB, IGBC and IGBI. Glucagon",
      "measured by LC-MS/MS; glucose by central-laboratory assays (Section 4.2,",
      "Table 5)."
    )
  )

  ini({
    # --- PK structural parameters (Table 8, Base Population Model) ---
    lka <- log(1.39)
    label("Absorption rate constant of injectable glucagon (1/h)") # Table 8 'Ka (hr-1) of IMG/SCG' = 1.39 (4.35%, 1.28-1.49)
    ltlag <- log(0.0673)
    label("Absorption lag time for nasal glucagon (h)") # Table 8 'ALAG1' = 0.0673 (0.98%, 0.0662-0.0688)
    lcl <- log(363)
    label("Apparent clearance CL/F at 70 kg (L/h)") # Table 8 'CL/F (L/hr)' = 363 (4.27%, 341-391)
    lvc <- log(37.3)
    label("Apparent volume of distribution V/F at 70 kg (L)") # Table 8 'V/F (L)' = 37.3 (5.95%, 33.6-41)
    lrbase <- log(64.3)
    label("Endogenous baseline glucagon concentration (pg/mL)") # Table 8 'BLGCG (pg/mL)' = 64.3 (5.69%, 58.2-72.1)
    lfdepot <- fixed(log(1))
    label("Relative bioavailability F1 of injectable glucagon, reference route (fraction)") # Table 8 'F1 for IMG/SCG' = 1 (FIXED)

    # --- PK allometric exponents (fixed; standard allometry, Section 4.2) ---
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on CL/F (unitless)") # Section 4.2 'standard allometry scaling factors were applied to CL and V'; reference 70 kg assumed (see Errata)
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on V/F (unitless)") # Section 4.2 'standard allometry scaling factors were applied to CL and V'; reference 70 kg assumed (see Errata)

    # --- PK covariate effects (Table 8 footnotes c-d) ---
    cov_route_intranasal_fdepot <- -0.843
    label("Fractional change in F1 for nasal vs injectable glucagon (fraction)") # Table 8 'Effect of Nasal administration on F1' = -0.843 (1.46%, -0.864 to -0.819)
    cov_route_intranasal_ka <- 0.698
    label("Fractional change in Ka for nasal vs injectable glucagon (fraction)") # Table 8 'Effect of Nasal administration on Ka' = 0.698 (12.7%, 0.541-0.876)
    cov_study_igbg_igbi_fdepot <- 0.809
    label("Fractional change in F1 for the finer-particle nasal studies IGBG/IGBI (fraction)") # Table 8 'Effect of study IGBG and IGBI on F1' = 0.809 (19.3%, 0.538-1.11)
    cov_study_igbg_igbi_ka <- 0.304
    label("Fractional change in Ka for the finer-particle nasal studies IGBG/IGBI (fraction)") # Table 8 'Effect of IGBG and IGBI on Ka' = 0.304 (21.1%, 0.188-0.446)

    # --- PD structural parameters (Table 9, Final Model) ---
    lkin <- log(104)
    label("Typical glucose production rate Kin (mg/dL/h)") # Table 9 'KIN' = 104 (1.77%); units label swapped in Table 9, Eq. 5 confirms mg/dL/h
    lkout <- log(1.11)
    label("Typical glucose elimination rate Kout (1/h)") # Table 9 'KOUT' = 1.11 (4.32%, 0.964-1.36); units label swapped in Table 9, Eq. 5 confirms 1/h
    lemax <- log(1.98)
    label("Maximum glucagon stimulation of glucose production Emax (unitless)") # Table 9 'EMAX' = 1.98 (4.38%, 1.53-3.7)
    lec50 <- log(551)
    label("Glucagon concentration for half-maximal stimulation EC50 (pg/mL)") # Table 9 'EC50 (pg/mL)' = 551 (12.9%, 254-919)
    lkout_exp_famp <- log(4.48)
    label("Amplitude of the insulin carryover on glucose Kout (unitless)") # Table 9 'Insulin effect on Kout' = 4.48 (9.67%, 3.10-5.39)
    lkout_exp_thalf <- log(0.0548)
    label("Half-life of the insulin carryover on glucose Kout (h)") # Table 9 'Half-life of insulin effect (h)' = 0.0548 (7.81%, 0.0467-0.0691)

    # --- PD covariate effects (Table 9 footnotes c-e) ---
    cov_glu_bl_kin <- 0.00383
    label("Exponential coefficient of baseline glucose (centred 54) on Kin (dL/mg)") # Table 9 'Baseline glucose on KIN' = 0.00383 (11.8%); footnote c EXP(0.00383*(BL-54))
    cov_study_igbb_igbg_kin <- -0.315
    label("Fractional change in Kin for studies IGBB/IGBG (fraction)") # Table 9 'Decrease in KIN for IGBB and IGBG' = -0.315 (7.14%); footnote c (1 - 0.315*COV)
    cov_glu_bl_emax <- -0.00277
    label("Linear coefficient of baseline glucose (centred 54) on Emax (dL/mg)") # Table 9 'Baseline glucose on EMAX' = -0.00277 (22.1%); footnote e (1 - 0.00277*(BL-54))
    cov_study_igbb_igbg_emax <- 0.83
    label("Fractional change in Emax for studies IGBB/IGBG (fraction)") # Table 9 'Increase in EMAX for IGBB and IGBG' = 0.83 (16.5%); footnote e (1 + 0.83*I1)
    cov_study_igbg_ec50 <- 0.804
    label("Fractional change in EC50 for study IGBG (fraction)") # Table 9 'Increase in EC50 for IGBG' = 0.804 (62.3%); footnote d (1 + 0.804*I1), I1 = study IGBG (see Errata)

    # --- Inter-patient variability (log-normal; Table 8 and Table 9) ---
    etalcl ~ 0.08564 # Table 8 IIV on CL/F = 29.9% CV; log(1 + 0.299^2)
    etalvc ~ 0.21993 # Table 8 IIV on V/F = 49.6% CV; log(1 + 0.496^2)
    etalrbase ~ 0.76500 # Table 8 IIV on BLGCG = 107.2% CV; log(1 + 1.072^2)
    etalkout ~ 0.15874 # Table 9 IIV on KOUT = 41.5% CV; log(1 + 0.415^2)
    etalec50 ~ 1.80966 # Table 9 IIV on EC50 = 226% CV; log(1 + 2.26^2)
    etalkout_exp_famp ~ 0.20427 # Table 9 IIV on insulin effect on Kout = 47.6% CV; log(1 + 0.476^2)

    # --- Inter-occasion variability on F1 and Ka (Table 8), two occasions ---
    etaiov_fdepot_1 ~ 0.28404 # Table 8 IOV on F1 = 57.3% CV; log(1 + 0.573^2)
    etaiov_fdepot_2 ~ fix(0.28404) # same occasion variance, second occasion
    etaiov_ka_1 ~ 0.21206 # Table 8 IOV on Ka = 48.6% CV; log(1 + 0.486^2)
    etaiov_ka_2 ~ fix(0.21206) # same occasion variance, second occasion

    # --- Residual error (proportional) ---
    propSd <- 0.296
    label("Proportional residual error on glucagon (fraction)") # Table 8 'Residual Error (proportional)' = 29.6% (2.52%)
    propSd_glucose <- 0.126
    label("Proportional residual error on glucose (fraction)") # Table 9 'Residual Error (proportional)' = 12.6% (2.09%, 11.6-13.3)
  })
  model({
    # Occasion selectors for the IOV etas on F1 and Ka.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2
    iov_ka <- oc1 * etaiov_ka_1 + oc2 * etaiov_ka_2

    # Absorption: injectable is the reference; nasal reduces F1 and speeds Ka.
    # The finer-particle study effect (IGBG/IGBI) is a nasal-powder property and
    # applies only to the nasal route (Table 8 footnotes c-d).
    ka <- exp(lka + iov_ka) *
      (1 + cov_route_intranasal_ka * ROUTE_INTRANASAL) *
      (1 + cov_study_igbg_igbi_ka * ROUTE_INTRANASAL * STUDY_IGBG_IGBI)
    fdepot <- exp(lfdepot + iov_fdepot) *
      (1 + cov_route_intranasal_fdepot * ROUTE_INTRANASAL) *
      (1 + cov_study_igbg_igbi_fdepot * ROUTE_INTRANASAL * STUDY_IGBG_IGBI)

    # Disposition with fixed allometric scaling (reference 70 kg).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    kel <- cl / vc
    rbase <- exp(lrbase + etalrbase)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- fdepot
    alag(depot) <- exp(ltlag) * ROUTE_INTRANASAL

    # Measured glucagon = endogenous baseline + drug-derived concentration.
    # Dose is in mg and vc in L, so central / vc is mg/L; the 1e6 factor
    # converts mg/L to the reported pg/mL (1 mg/L = 1e6 pg/mL).
    Cc <- rbase + central / vc * 1e6

    # Glucose indirect response (Eq. 5): glucagon stimulates production (Emax on
    # Kin). Baseline glucose centres Kin (exponential) and Emax (linear); studies
    # IGBB/IGBG shift Kin and Emax; study IGBG raises EC50.
    kin <- exp(lkin) *
      (1 + cov_study_igbb_igbg_kin * STUDY_IGBB_IGBG) *
      exp(cov_glu_bl_kin * (GLU_BL - 54.00))
    emax <- exp(lemax) *
      (1 + cov_study_igbb_igbg_emax * STUDY_IGBB_IGBG) *
      (1 + cov_glu_bl_emax * (GLU_BL - 54.00))
    ec50 <- exp(lec50 + etalec50) * (1 + cov_study_igbg_ec50 * STUDY_IGBG)

    # Insulin-induced-hypoglycaemia carryover on glucose elimination: Kout starts
    # elevated and wanes exponentially after the glucagon dose (half-life 0.0548 h).
    # `t` is the time after the single glucagon dose at t = 0 (the review defines
    # the carryover as exp(-k*t), t = time after the glucagon dose); build
    # single-dose event tables with the dose at t = 0 (see vignette Errata).
    kout <- exp(lkout + etalkout) *
      (1 + INSULIN_INDUCED_HYPOGLYCEMIA * exp(lkout_exp_famp + etalkout_exp_famp) *
        exp(-log(2) / exp(lkout_exp_thalf) * t))

    # Initialise glucose to the observed pre-dose baseline (not the Kin/Kout
    # steady state), per Section 4.2 PD.
    glucose(0) <- GLU_BL
    d/dt(glucose) <- kin * (1 + emax * Cc / (ec50 + Cc)) - kout * glucose

    Cc ~ prop(propSd)
    glucose ~ prop(propSd_glucose)
  })
}
