Buet_2026_desmopressin <- function() {
  description <- paste(
    "Mechanism-based population PK/PD model of 1-deamino-8-D-arginine",
    "vasopressin (desmopressin, DDAVP) after a single 30-minute intravenous",
    "infusion in males with mild hemophilia A and symptomatic female carriers",
    "(Buet 2026). DDAVP plasma pharmacokinetics follow a linear two-compartment",
    "model (CL 8.25 L/h, V1 17.09 L, V2 7.57 L, Q 8.54 L/h for a 70 kg adult).",
    "DDAVP concentration drives an Emax release signal Krel that empties a",
    "shared endothelial storage pool (Weibel-Palade bodies), releasing von",
    "Willebrand factor antigen (VWF:Ag) and factor VIII (FVIII:C) into plasma.",
    "VWF and FVIII are each described by a turnover model; FVIII elimination is",
    "a VWF-binding-weighted average of a fast free-FVIII rate and a slow",
    "VWF-bound rate (equilibrium fraction bound = VWF/(VWF+KD)), so rising VWF",
    "after DDAVP prolongs FVIII survival. Body weight scales DDAVP CL and V1;",
    "ABO blood group O and body weight shift baseline VWF; age shifts VWF",
    "elimination; sex and age shift baseline FVIII. Fitted to 931 measurements",
    "from 72 patients (48 males, 24 carriers) with Monolix."
  )
  reference <- paste(
    "Buet A, et al. Modeling 1-deamino-8-D-arginine vasopressin response from",
    "endothelial storage to individualized dosing in mild hemophilia A and",
    "symptomatic carriers. Res Pract Thromb Haemost. 2026.",
    "doi:10.1016/j.rpth.2026.107022."
  )
  vignette <- "Buet_2026_desmopressin"

  # `pool`, `vwf` and `fviii` are the mechanistic states of the PD model
  # (Figure 1): `pool` is the normalized endothelial storage pool within
  # Weibel-Palade bodies (dimensionless, baseline 1), `vwf` is circulating
  # VWF:Ag and `fviii` is circulating FVIII:C activity. They are paper-
  # mechanistic turnover states, not canonical PK compartments; declared here
  # the same way Bauer_2023_vwfFviii_humateP declares its `fviii` pool.
  paper_specific_compartments <- c("pool", "vwf", "fviii")
  paper_specific_parameters <- c(
    "ratio_potency_fviii_vwf",
    "fconst_fviii",
    "fconst_vwf"
  )

  # Internal concentration units: DDAVP in ng/mL (dose in ug / volume in L),
  # VWF:Ag and FVIII:C in IU/mL (the scale of the reported Table 2 estimates,
  # e.g. baseline VWF 0.99 IU/mL = 99 IU/dL). The published figures report
  # VWF:Ag and FVIII:C in IU/dL (multiply the IU/mL state by 100).
  units <- list(
    time = "h",
    dosing = "ug (DDAVP into central)",
    concentration = "ng/mL (DDAVP, Cc); IU/mL (VWF:Ag, Cvwf; FVIII:C, Cfviii)"
  )
  dosing <- c("central")

  compartmentData <- list(
    central = list(
      analyte = "desmopressin (DDAVP)",
      units = "ng/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "desmopressin (DDAVP)",
      units = NA_character_,
      specimen = "plasma",
      verified = TRUE
    ),
    pool = list(
      analyte = "endothelial VWF storage pool (Weibel-Palade bodies), normalized",
      units = "fraction of baseline",
      specimen = "tissue",
      verified = TRUE
    ),
    vwf = list(
      analyte = "von Willebrand factor antigen (VWF:Ag)",
      units = "IU/mL",
      specimen = "plasma",
      verified = TRUE
    ),
    fviii = list(
      analyte = "factor VIII activity (FVIII:C)",
      units = "IU/mL",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline body weight, the main determinant of DDAVP exposure.",
        "Power functions centered on the population median 70 kg: on DDAVP",
        "clearance (WT/70)^0.32 and central volume (WT/70)^0.73 (Buet 2026",
        "Table 2 covariate effects), and on baseline VWF:Ag (WT/70)^0.29.",
        "Median (range) 70 (26.2-106.1) kg (Table 1)."
      ),
      source_name = "body weight"
    ),
    AGE = list(
      description = "Subject age.",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Baseline age. Power functions centered on the population median",
        "32 years: on the VWF elimination rate constant (AGE/32)^-0.23",
        "(slower VWF clearance with age) and on baseline FVIII:C",
        "(AGE/32)^0.31 (Buet 2026 Table 2 covariate effects and Results).",
        "Median (range) 32 (6.8-69.2) years (Table 1)."
      ),
      source_name = "age"
    ),
    BLOOD_GROUP_O = list(
      description = "ABO blood group O indicator (1 = blood group O, 0 = non-O: A, B, AB).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-O blood group)",
      notes = paste(
        "Additive shift on the log scale of baseline VWF:Ag:",
        "exp(-0.20 * BLOOD_GROUP_O), i.e. blood group O lowers baseline",
        "VWF:Ag (an 18% lower VWF AUC; Buet 2026 Results), consistent with",
        "the accelerated VWF clearance of O-group glycosylation. Reference is",
        "non-O. 35/72 (48.6%) blood group O (Table 1)."
      ),
      source_name = "blood group O"
    ),
    SEXF = list(
      description = "Biological sex indicator (1 = female, 0 = male).",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Sex effect on baseline FVIII:C. Buet 2026 reports the coefficient",
        "against a MALE indicator (beta sex-male on baseline FVIII = -0.48;",
        "Table 2), with female as the Monolix reference, so the tabulated",
        "typical baseline FVIII:C (0.38 IU/mL) is the FEMALE value and males",
        "are exp(-0.48) = 0.62 of it (~0.235 IU/mL = 23.5 IU/dL; cf. Table 1",
        "male baseline FVIII 26 IU/dL, female 42 IU/dL). Encoded with the",
        "canonical SEXF column as exp(-0.48 * (1 - SEXF)) so the male",
        "indicator is (1 - SEXF); the female reference value 0.38 IU/mL is",
        "kept as the typical. Female carriers thus have higher baseline FVIII",
        "and 54% higher FVIII AUC (Results). 24/72 (33.3%) female (Table 1)."
      ),
      source_name = "sex"
    )
  )

  # Covariates screened as candidates but not retained in the final model.
  covariatesDataExcluded <- list(
    F8_GENOTYPE = list(
      description = "F8 genotype grouping (missense vs null-type; variants affecting the VWF-binding region of FVIII).",
      units = "(categorical)",
      type = "categorical",
      notes = paste(
        "Tested as a candidate covariate on FVIII parameters but not",
        "estimable: variants were highly heterogeneous (30 distinct",
        "variants) and confounded with sex (missense in males, mainly",
        "null-type in carriers), so no genotype grouping was identifiable",
        "(Buet 2026 Results and Discussion). Not referenced in model()."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 72L,
    n_studies = 1L,
    age_range = "5-71 years",
    age_median = "32 years",
    weight_range = "19-135 kg",
    weight_median = "70 kg",
    sex_female_pct = 33.3,
    disease_state = paste(
      "Mild hemophilia A (48 males, FVIII:C 5-40 IU/dL) and symptomatic",
      "female carriers (24); 10/24 carriers (41.7%) carried a null F8",
      "variant, 6/48 males (12.5%) an F8 variant altering the FVIII",
      "VWF-binding site"
    ),
    dose_range = "0.2-0.4 ug/kg IV over 30 min, capped at 30 ug (range 6-30 ug)",
    regions = "France (multicenter; GIDEMHA and GIDEHAC cohorts)",
    n_observations = 931L,
    biomarkers = c(
      "DDAVP -- desmopressin plasma concentration by LC-HRMS (ng/mL)",
      "VWF:Ag -- von Willebrand factor antigen by ELISA / turbidimetry (IU/dL)",
      "FVIII:C -- factor VIII activity by one-stage clotting assay (IU/dL)"
    ),
    notes = paste(
      "Multicenter retrospective ancillary analysis of the GIDEMHA and",
      "GIDEHAC cohorts, 2020-2025. Only the first DDAVP administration per",
      "patient was analyzed, to avoid confounding by tachyphylaxis. DDAVP",
      "plasma concentrations were measured for the first time in hemophilia",
      "A. Median 14 observations per patient (range 5-14), ~4-5 per analyte.",
      "Estimation used the SAEM algorithm in Monolix 2024R1. The PK/PD model",
      "was built sequentially (DDAVP PK, then VWF:Ag, then FVIII:C)."
    )
  )

  ini({
    # =================================================================
    # DDAVP two-compartment pharmacokinetics (Buet 2026 Table 2, Fixed
    # effects; typical values for a 70 kg adult). DDAVP plasma
    # concentration is carried in ng/mL (ug dose / L volume).
    # =================================================================
    lcl <- log(8.25)  ; label("DDAVP clearance (L/h)")                     # Table 2: Cl,DDAVP = 8.25 L/h, RSE 3.96%
    lvc <- log(17.09) ; label("DDAVP central volume of distribution (L)")  # Table 2: V1,DDAVP = 17.09 L, RSE 5.81%
    lvp <- log(7.57)  ; label("DDAVP peripheral volume of distribution (L)") # Table 2: V2,DDAVP = 7.57 L, RSE 13.06%
    lq  <- log(8.54)  ; label("DDAVP intercompartmental clearance (L/h)")  # Table 2: Q,DDAVP = 8.54 L/h, RSE 6.31%

    cov_wt_cl <- 0.32 ; label("Power exponent of (WT/70) on DDAVP CL (unitless)")  # Table 2 covariate effects: bBWonCl,DDAVP = 0.32, RSE 30.23%
    cov_wt_vc <- 0.73 ; label("Power exponent of (WT/70) on DDAVP V1 (unitless)")  # Table 2 covariate effects: bBWonV1,DDAVP = 0.73, RSE 21%

    # =================================================================
    # VWF:Ag mechanism-based release / turnover model (Buet 2026 Table 2
    # and Methods 'Mechanism-based von Willebrand factor response model').
    # Internal units IU/mL (baseline 0.99 IU/mL = 99 IU/dL).
    # =================================================================
    # DDAVP-stimulated release signal Krel = emax * Cc / (ec50 + Cc).
    # emax is the Table 2 value 115 (fixed), used literally as a large
    # release-rate scalar: while DDAVP is present Krel >> 1, so the pool is
    # driven to its quasi-steady level 1/(1+Krel) ~ 0 (near-complete
    # depletion, Supplementary Figure 3) and the transient excess release
    # delivers a VWF:Ag / FVIII:C burst that peaks at ~1 h, matching
    # Figure 2. (Reading 115 as 1.15 gives a slow rise peaking at ~7 h,
    # inconsistent with the figure.) The Methods phrase '~115% of the
    # baseline turnover rate' is the authors' loose description of this
    # fixed value.
    emax <- fixed(115) ; label("Maximal DDAVP-stimulated release-rate scalar, Emax (unitless)") # Table 2: Emax = 115 (fixed)
    # ec50 is the DDAVP concentration giving half-maximal release. Table 2
    # prints '0.13 (fixed)' with a UI/mL unit label, but the signal is
    # driven by the DDAVP plasma concentration Cc, so the value is in
    # DDAVP ng/mL (peak Cc ~0.75 ng/mL, Figure 2); the table's UI/mL unit
    # and the Results restatement '13 IU/dL' are mislabels of the same
    # 0.13 number. Table 2 marks it fixed yet also reports IIV on it
    # (omega EC50 159% CV), so the typical value is fixed with IIV retained.
    lec50 <- fixed(log(0.13)) ; label("DDAVP concentration for half-maximal release, EC50 (ng/mL)") # Table 2: EC50 = 0.13 (fixed); driven by DDAVP Cc, value in ng/mL

    fconst_vwf <- fixed(0.05) ; label("Constitutive fraction of VWF release, Fconst,VWF (fraction)") # Table 2: Fconst,VWF = 0.05 (fixed); Methods: regulated exocytosis dominates, constitutive ~5%

    lrbase_vwf <- log(0.99) ; label("Baseline VWF:Ag at reference covariates (IU/mL)") # Table 2: Baseline,VWF = 0.99 IU/mL, RSE 4.52% (= 99 IU/dL)
    lkout_vwf  <- log(0.092); label("VWF:Ag first-order elimination rate constant, Kout,VWF (1/h)") # Table 2: Kout,VWF = 0.092 1/h, RSE 9.11% (apparent t1/2 ~7.5 h)

    # Pool replenishment / turnover rate constant Ksynt,pool (1/h) governing
    # the dynamics of the normalized endothelial storage pool. It sets both
    # how fast the pool empties under DDAVP (and therefore the amplitude and
    # timing of the VWF:Ag / FVIII:C burst) and how fast it recovers. No
    # value is tabulated in Buet 2026 (Table 2 mislabels the VWF constitutive
    # synthesis rate Ksynt,VWF = 6.9 IU/dL/h = 0.069 IU/mL/h as
    # 'Ksynth,pool'), so this value is calibrated to reproduce the Figure 2B
    # typical-value VWF:Ag (~205 IU/dL) and FVIII:C (~110 IU/dL) peaks at
    # ~1 h. See the vignette's Assumptions and deviations section; the
    # Supplementary Figure 3 recovery (~50% at 24 h) implies a slower ~0.029
    # 1/h and is not simultaneously reproducible with a single constant.
    ksyn_pool <- fixed(0.087) ; label("Endothelial pool replenishment rate constant, Ksynt,pool (1/h)") # Not tabulated; calibrated to the Figure 2B typical-value VWF:Ag and FVIII:C peaks

    cov_wt_rbase_vwf           <- 0.29  ; label("Power exponent of (WT/70) on baseline VWF:Ag (unitless)")        # Table 2 covariate effects: bBWonBaseline,VWF = 0.29, RSE 27.25%
    cov_blood_group_o_rbase_vwf <- -0.20 ; label("Blood group O effect on log baseline VWF:Ag (unitless)")        # Table 2 covariate effects: bbloodgroupOonBaseline,VWF = -0.20, RSE 25.24%
    cov_age_kout_vwf           <- -0.23 ; label("Power exponent of (AGE/32) on Kout,VWF (unitless)")             # Table 2 covariate effects: bAgeonKout,VWF = -0.23, RSE 31.75%

    # =================================================================
    # FVIII:C mechanism-based release / turnover model with VWF-FVIII
    # binding-dependent clearance (Buet 2026 Table 2 and Methods
    # 'Mechanism-based factor VIII response model'). Internal units IU/mL
    # (baseline 0.38 IU/mL = 38 IU/dL).
    # =================================================================
    lrbase_fviii <- log(0.38) ; label("Baseline FVIII:C at reference covariates, female (IU/mL)") # Table 2: Baseline,FVIII = 0.38 IU/mL, RSE 9.28% (female reference; = 38 IU/dL)

    kout_unbound  <- fixed(0.35)   ; label("Free-FVIII elimination rate constant, Kout,free (1/h)")  # Table 2: Kout,free,FVIII = 0.35 1/h (fixed); t1/2 ~2 h, from VWD type 3 / 2N
    lkout_bound <- log(0.15)    ; label("VWF-bound-FVIII elimination rate constant, Kout,bound (1/h)") # Table 2: Kout,bound,FVIII = 0.15 1/h, RSE 9.9% (t1/2 ~4.6 h)
    kd_fviii_vwf         <- fixed(0.02)   ; label("VWF-FVIII dissociation constant, KD (IU/mL)")            # Table 2: KD = 0.02 IU/mL (fixed) = 0.2 nmol/L, from in vitro binding
    ratio_potency_fviii_vwf <- 1.28         ; label("FVIII release potency relative to VWF, alpha,FVIII (unitless)") # Table 2: a,FVIII = 1.28, RSE 1.49%
    fconst_fviii <- fixed(0.05) ; label("Constitutive fraction of FVIII release, Fconst,FVIII (fraction)") # Table 2: Fconst,FVIII = 0.05 (fixed)

    cov_sexf_rbase_fviii <- -0.48 ; label("Male (1 - SEXF) effect on log baseline FVIII:C (unitless)") # Table 2 covariate effects: bsexMonBaseline,FVIII = -0.48, RSE 22.4% (applied to the male indicator 1 - SEXF)
    cov_age_rbase_fviii  <- 0.31  ; label("Power exponent of (AGE/32) on baseline FVIII:C (unitless)") # Table 2 covariate effects: bAgeonBaseline,FVIII = 0.31, RSE 26.82%

    # =================================================================
    # Interindividual variability (log-normal). Table 2 reports omega on
    # the log scale with the CV% in parentheses; variance = omega^2.
    # =================================================================
    etalcl + etalvc ~ c(
      0.0784,          # omega Cl,DDAVP = 0.28 (28.32% CV); var 0.28^2
      0.0728, 0.16     # cov(Cl,V1) = 0.65*0.28*0.40; omega V1,DDAVP = 0.40 (41.93% CV), var 0.40^2
    )                  # Table 2: wCl,DDAVP 0.28, wV1,DDAVP 0.40, correlation wClDDAVP_wV1DDAVP = 0.65

    etalec50 ~ 1.2544  # Table 2: wEC50 = 1.12 (159.16% CV); var 1.12^2

    etalrbase_vwf + etalkout_vwf ~ c(
      0.0676,            # omega Baseline,VWF = 0.26 (26.89% CV); var 0.26^2
      -0.06006, 0.1225   # cov = -0.66*0.26*0.35; omega Kout,VWF = 0.35 (36.2% CV), var 0.35^2
    )                    # Table 2: wBaseline,VWF 0.26, wKout,VWF 0.35, correlation wKeVWF_wBaselineVWF = -0.66

    etalrbase_fviii ~ 0.1764  # Table 2: wBaseline,FVIII = 0.42 (43.43% CV); var 0.42^2
    etalkout_bound  ~ 0.2304  # Table 2: wKout,bound,FVIII = 0.48 (51.3% CV); var 0.48^2

    # =================================================================
    # Residual unexplained variability (Buet 2026 Table 2, Error model
    # parameters): proportional for DDAVP, additive for VWF:Ag, combined
    # additive + proportional for FVIII:C. Additive SDs are in IU/mL.
    # =================================================================
    propSd       <- 0.15  ; label("Proportional residual error on DDAVP (fraction)")  # Table 2: p DDAVP = 0.15, RSE 7.8%
    addSd_Cvwf   <- 0.12  ; label("Additive residual error on VWF:Ag (IU/mL)")        # Table 2: a VWF:Ag = 0.12, RSE 6.09%
    addSd_Cfviii <- 0.023 ; label("Additive residual error on FVIII:C (IU/mL)")       # Table 2: a FVIII:C = 0.023, RSE 23.89%
    propSd_Cfviii <- 0.068; label("Proportional residual error on FVIII:C (fraction)") # Table 2: p FVIII:C = 0.068, RSE 16.24%
  })

  model({
    # -----------------------------------------------------------------
    # Covariate reference values.
    # -----------------------------------------------------------------
    wtRef  <- 70  # kg, population median (Table 1)
    ageRef <- 32  # years, population median (Table 1)

    # -----------------------------------------------------------------
    # DDAVP two-compartment disposition (IV infusion into central).
    # -----------------------------------------------------------------
    cl <- exp(lcl + etalcl) * (WT / wtRef)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / wtRef)^cov_wt_vc
    vp <- exp(lvp)
    q  <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # DDAVP plasma concentration (ng/mL): dose in ug / volume in L.
    Cc <- central / vc

    # -----------------------------------------------------------------
    # DDAVP-stimulated release signal (Emax of DDAVP concentration).
    # -----------------------------------------------------------------
    ec50 <- exp(lec50 + etalec50)
    krel <- emax * Cc / (ec50 + Cc)

    # -----------------------------------------------------------------
    # Endothelial storage pool (normalized; baseline 1). The pool is
    # replenished toward 1 and emptied by the regulated release signal
    # pool*(1 + krel) (Methods). At baseline krel = 0 and pool = 1.
    # -----------------------------------------------------------------
    d/dt(pool) <- ksyn_pool * (1 - pool * (1 + krel))
    pool(0) <- 1

    # -----------------------------------------------------------------
    # VWF:Ag turnover. Individual baseline and elimination carry the
    # covariate effects. The constitutive synthesis rate ksynVwf is
    # derived from the steady-state condition at baseline (release = 1,
    # pool = 1), ksynVwf = baseline * Kout,VWF, so the model reproduces
    # the estimated baseline VWF:Ag. (The paper's tabulated Ksynt,VWF of
    # 6.9 IU/dL/h does not reconcile with the 99 IU/dL baseline and its
    # Kout,VWF; see the vignette's Assumptions and deviations section.)
    # -----------------------------------------------------------------
    rbaseVwf <- exp(lrbase_vwf + etalrbase_vwf) *
      (WT / wtRef)^cov_wt_rbase_vwf *
      exp(cov_blood_group_o_rbase_vwf * BLOOD_GROUP_O)
    koutVwf <- exp(lkout_vwf + etalkout_vwf) * (AGE / ageRef)^cov_age_kout_vwf
    ksynVwf <- rbaseVwf * koutVwf

    releaseVwf <- fconst_vwf + (1 - fconst_vwf) * pool * (1 + krel)
    d/dt(vwf) <- ksynVwf * releaseVwf - koutVwf * vwf
    vwf(0) <- rbaseVwf
    Cvwf <- vwf

    # -----------------------------------------------------------------
    # FVIII:C turnover with VWF-binding-dependent clearance. The bound
    # fraction follows the equilibrium fbound = VWF / (VWF + KD), and the
    # overall elimination rate is the binding-weighted average of the
    # fast free rate and the slow bound rate. The synthesis rate ksynFviii
    # is derived from the steady-state condition at baseline, using the
    # elimination rate evaluated at the baseline VWF level, so the model
    # reproduces the estimated baseline FVIII:C.
    # -----------------------------------------------------------------
    rbaseFviii <- exp(lrbase_fviii + etalrbase_fviii) *
      exp(cov_sexf_rbase_fviii * (1 - SEXF)) *
      (AGE / ageRef)^cov_age_rbase_fviii
    kout_bound <- exp(lkout_bound + etalkout_bound)

    fbound0   <- rbaseVwf / (rbaseVwf + kd_fviii_vwf)
    kelFviii0 <- kout_unbound * (1 - fbound0) + kout_bound * fbound0
    ksynFviii <- rbaseFviii * kelFviii0

    fbound   <- vwf / (vwf + kd_fviii_vwf)
    kelFviii <- kout_unbound * (1 - fbound) + kout_bound * fbound

    releaseFviii <- fconst_fviii + (1 - fconst_fviii) * pool * (1 + ratio_potency_fviii_vwf * krel)
    d/dt(fviii) <- ksynFviii * releaseFviii - kelFviii * fviii
    fviii(0) <- rbaseFviii
    Cfviii <- fviii

    # -----------------------------------------------------------------
    # Observations and residual error.
    # -----------------------------------------------------------------
    Cc     ~ prop(propSd)
    Cvwf   ~ add(addSd_Cvwf)
    Cfviii ~ add(addSd_Cfviii) + prop(propSd_Cfviii)
  })
}
