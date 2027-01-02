FDA_2009_lamotrigine_pk <- function() {
  description <- paste(
    "One-compartment population PK model with first-order absorption and linear",
    "elimination for oral lamotrigine extended-release (Lamictal XR) and",
    "immediate-release (Lamictal IR) tablets in patients >= 13 years with",
    "partial seizures (GlaxoSmithKline sponsor's final pooled model from",
    "studies LAM100034 and LEP103944; FDA Clinical Pharmacology/Biopharmaceutics",
    "Review of NDA 022115, review pp. 158, 161-162). Body weight scales CL and",
    "V allometrically (fixed exponents 0.75 and 1; reference weight MWEI not",
    "printed in the review and assumed 70 kg); concomitant valproate shifts CL",
    "by -1.22 L/h and enzyme-inducing AEDs shift CL by +1.73 L/h; study",
    "LAM100034 has 2.28-fold higher relative bioavailability than LEP103944.",
    "Formulation-specific Ka for IR (0.604 1/h) and XR (0.105 1/h) with",
    "study/formulation-stratified IIV; combined proportional plus additive",
    "residual error. Note: the FDA reviewer cautioned that the V (396 L) and",
    "Ka (IIV variances 8.01-82.6) estimates are inaccurate."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. Lamictal XR (lamotrigine extended-release tablets), NDA 022115",
    "ORIG-1 (GlaxoSmithKline): Clinical Pharmacology/Biopharmaceutics Review",
    "(OCP reviewer V. Tandon; pharmacometrics reviewer J. Gobburu; team",
    "leaders R. Uppoor and Y. Wang), Appendix I Supportive Population PK and",
    "PK-PD Analyses (studies LAM100034 and LEP103944), review pp. 155-162",
    "(PDF pp. 93-100). Decision date 2009-05-29.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022115s000_Lamotrigine_Clinpharm_BPCA.pdf",
    sep = " "
  )
  vignette <- "FDA_2009_lamotrigine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")
  dosing <- "depot"
  paper_specific_etas <- c("etalka_er_lep", "etalka_er_lam")

  compartmentData <- list(
    depot = list(
      analyte = "lamotrigine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "lamotrigine",
      units = "mg",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric body-weight scaling on clearance (fixed exponent 0.75)",
        "and volume of distribution (fixed exponent 1): (WT / MWEI)^0.75 and",
        "(WT / MWEI) (review p. 158, PDF p. 96). The population median weight",
        "MWEI is not printed anywhere in the FDA review; 70 kg is assumed as",
        "the standard adult reference weight."
      ),
      source_name = "WEIG"
    ),
    CONMED_VPA = list(
      description = "Concomitant valproate (enzyme inhibitor) therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant valproate; neutral AED when CONMED_EIAED = 0)",
      notes = paste(
        "1 = receiving concomitant valproate (inhibitor), 0 = not receiving",
        "valproate. Enters additively on typical clearance before weight",
        "scaling and IIV: (3.5 - 1.22) = 2.28 L/h in LEP103944 (-35% vs",
        "neutral AEDs) and (3.5 - 1.22)/2.28 = 1.0 L/h in LAM100034 (review",
        "pp. 161-162, PDF pp. 99-100). Mutually exclusive with CONMED_EIAED",
        "in the AED group classification."
      ),
      source_name = "VAL"
    ),
    CONMED_EIAED = list(
      description = "Concomitant enzyme-inducing antiepileptic drug therapy",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant enzyme-inducing AED)",
      notes = paste(
        "1 = receiving concomitant enzyme-inducing AED (inducer), 0 = not",
        "receiving enzyme-inducing AED. Enters additively on typical clearance",
        "before weight scaling and IIV: (3.5 + 1.73) = 5.23 L/h in LEP103944",
        "(+49% vs neutral AEDs) and (3.5 + 1.73)/2.28 = 2.29 L/h in LAM100034",
        "(review pp. 161-162, PDF pp. 99-100). Mutually exclusive with",
        "CONMED_VPA in the AED group classification."
      ),
      source_name = "INU"
    ),
    STUDY_LEP103944 = list(
      description = "Study LEP103944 indicator (1 = LEP103944, 0 = LAM100034)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (pivotal Phase III study LAM100034, lamotrigine-naive patients)",
      notes = paste(
        "1 = open-label double-conversion study LEP103944 (lamotrigine",
        "auto-induced patients, reference F = 1), 0 = pivotal Phase III study",
        "LAM100034 (lamotrigine-naive patients, relative bioavailability",
        "Frel_LAM100034/LEP103944 = 2.28; review pp. 161-162). Also selects",
        "the study-specific XR Ka IIV variance (29.4 in LEP103944 vs 8.01 in",
        "LAM100034)."
      ),
      source_name = "LEP103944"
    ),
    FORM_LAMOTRIGINE_XR = list(
      description = "Lamotrigine extended-release (XR) vs immediate-release (IR) formulation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Lamictal IR immediate-release tablet)",
      notes = paste(
        "1 = Lamictal XR once-daily extended-release tablet (Ka = 0.105 1/h,",
        "used in LAM100034 and LEP103944), 0 = Lamictal IR twice-daily",
        "immediate-release tablet (Ka = 0.604 1/h, used in LEP103944 only).",
        "Relative bioavailability of XR vs IR did not differ (review p. 161)."
      ),
      source_name = "XR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL and V; not significant after weight allometry (review pp. 159, 161).",
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened on CL and V; not significant after weight allometry (review pp. 159, 161).",
      source_name = "SEX"
    ),
    CLCR = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened on CL; renal function had no effect on clearance (review pp. 159, 162).",
      source_name = "CLCR"
    ),
    SEIZURE_FREQUENCY_BL = list(
      description = "Baseline daily seizure frequency",
      units = "seizures/day",
      type = "continuous",
      reference_category = NULL,
      notes = "Average baseline daily seizure frequency over 28 days screened on CL and V as disease effect; not retained (review p. 159).",
      source_name = "baseline"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 144L,
    n_studies = 2L,
    age_range = ">= 13 years (includes 7 adolescents aged 13-18 years on active lamotrigine in LAM100034)",
    weight_range = "not reported in FDA review",
    weight_median = "not reported in FDA review (assumed 70 kg for MWEI)",
    disease_state = "Partial onset seizures (epilepsy), adjunctive therapy",
    dose_range = paste(
      "LEP103944: 50-1200 mg/day (neutral mean 363.3, induced 550.0,",
      "inhibited 282.1 mg/day; IR BID and XR QD); LAM100034: XR QD",
      "maintenance 150-200 mg (VPA), 200-400 mg (neutral), 400-600 mg (EIAED)"
    ),
    regions = "Multicenter international (US and non-US including Russian Federation, India, Korea)",
    notes = paste(
      "Pooled PK population of 144 lamotrigine-treated subjects (2786 serum",
      "concentrations) from pivotal Phase III trial LAM100034 (sparse",
      "sampling, 4-6 samples/subject during maintenance weeks 11, 15, 19) and",
      "Phase I open-label conversion study LEP103944 (44 enrolled, 25M/19F,",
      "intense sampling up to 70 samples/subject across IR BID and XR QD",
      "phases). Review pp. 141-142, 155-162."
    )
  )

  ini({
    # Structural parameters (review p. 161 / PDF p. 99, PopPK parameter table)
    lcl <- log(3.5)
    label("Typical clearance for neutral AED in LEP103944 at 70 kg (L/h)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta1 CL' = 3.5 (s.e. 0.384, 95% CI [2.75; 4.25])
    lvc <- log(396)
    label("Apparent central volume of distribution at 70 kg (L)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta4 V' = 396 (s.e. 122, 95% CI [156.7; 635.1])
    lka_ir <- log(0.604)
    label("First-order absorption rate constant for IR tablet (1/h)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta5 KA IR' = 0.604 (s.e. 0.0576, 95% CI [0.491; 0.717])
    lka_er <- log(0.105)
    label("First-order absorption rate constant for XR tablet (1/h)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta6 KA XR' = 0.105 (s.e. 0.0163, 95% CI [0.073; 0.137])
    lfdepot <- fixed(log(1))
    label("Reference oral bioavailability for study LEP103944 (fraction)") # Review pp. 161-162 (PDF pp. 99-100); LEP103944 is F = 1 reference

    # Allometric exponents (review p. 158 / PDF p. 96)
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of body weight on clearance (unitless)") # Review p. 158 (PDF p. 96), 'CL= THETA(x)*(WEIG/MWEI)**0.75'
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of body weight on volume (unitless)") # Review p. 158 (PDF p. 96), 'V=THETA(y)*(WEIG/MWEI)'

    # Covariate effects (review pp. 161-162 / PDF pp. 99-100)
    cov_conmed_vpa_cl <- -1.22
    label("Additive shift in clearance with concomitant valproate (L/h)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta2 VAL ON CL' = -1.22 (s.e. 0.222, 95% CI [-1.66; -0.785])
    cov_conmed_eiaed_cl <- 1.73
    label("Additive shift in clearance with concomitant enzyme-inducing AED (L/h)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta3 INU ON CL' = 1.73 (s.e. 0.486, 95% CI [0.777; 2.68])
    cov_study_lep103944_fdepot <- 2.28
    label("Relative bioavailability of study LAM100034 vs LEP103944 (unitless)") # Review p. 161 (PDF p. 99), PopPK table, row 'theta7 STUDY on F' = 2.28 (s.e. 0.247, 95% CI [1.80; 2.76])

    # Inter-individual variability (review p. 161 / PDF p. 99; IOV terms
    # omega^2_2 = 43.7 for KA XR LEP and omega^2_5 = 1.63 for CL are omitted)
    etalcl ~ 0.706 # Review p. 161 (PDF p. 99), PopPK table, row 'omega^2_4 IIV CL' = 0.706 (s.e. 0.186, IIV 84.0%)
    etalka_ir ~ 82.6 # Review p. 161 (PDF p. 99), PopPK table, row 'omega^2_7 IIV KA IR' = 82.6 (s.e. 60.1, IIV 909%)
    etalka_er_lep ~ 29.4 # Review p. 161 (PDF p. 99), PopPK table, row 'omega^2_1 IIV KA XR LEP' = 29.4 (s.e. 21.3, IIV 542.2%)
    etalka_er_lam ~ 8.01 # Review p. 161 (PDF p. 99), PopPK table, row 'omega^2_8 IIV KA XR LAM' = 8.01 (s.e. 7.70, IIV 283.0%)

    # Combined proportional plus additive residual error (review p. 161 / PDF p. 99)
    propSd <- sqrt(0.0243)
    label("Proportional residual error (fraction)") # Review p. 161 (PDF p. 99), PopPK table, row 'sigma^2 PROP' = 2.43E-02 (s.e. 5.69E-03, 15.6%)
    addSd <- sqrt(0.0471)
    label("Additive residual error (ug/mL)") # Review p. 161 (PDF p. 99), PopPK table, row 'sigma^2 ADD' = 4.71E-02 (s.e. 1.55E-02, SD 0.217 ug/mL)
  })

  model({
    # 1. Individual PK parameters
    # MWEI (population median body weight) is absent from the FDA review and
    # assumed 70 kg; allometric scaling applies to total CL and V (review p. 158).
    # Additive AED shifts on typical CL follow review p. 162 arithmetic:
    # LEP103944 neutral = 3.5, inducer = 3.5 + 1.73 = 5.23, VPA = 3.5 - 1.22 = 2.28 L/h.
    cl <- (exp(lcl) + cov_conmed_vpa_cl * CONMED_VPA + cov_conmed_eiaed_cl * CONMED_EIAED) *
      (WT / 70)^cov_wt_cl * exp(etalcl)
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc

    # Formulation- and study-specific first-order absorption rate constant Ka
    ka <- exp(
      (1 - FORM_LAMOTRIGINE_XR) * (lka_ir + etalka_ir) +
        FORM_LAMOTRIGINE_XR * (
          lka_er +
            STUDY_LEP103944 * etalka_er_lep +
            (1 - STUDY_LEP103944) * etalka_er_lam
        )
    )

    # 2. Relative bioavailability: F = 1 in LEP103944, F = 2.28 in LAM100034
    f(depot) <- exp(lfdepot) *
      (1 + (cov_study_lep103944_fdepot - 1) * (1 - STUDY_LEP103944))

    # 3. Closed-form one-compartment oral PK (dose in mg, vc in L -> ug/mL)
    Cc <- linCmt()
    Cc ~ prop(propSd) + add(addSd)
  })
}
