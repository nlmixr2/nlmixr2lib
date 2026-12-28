vanEsdonk_2020_bim23b065_gh <- function() {
  description <- "Population PK/PD model of the inhibition of pulsatile endogenous growth hormone (GH) secretion by the subcutaneous somatostatin-dopamine chimera BIM23B065 in healthy men (van Esdonk 2020). PK: two-compartment BIM23B065 with first-order absorption (rate linear in BMI) and parallel linear and Michaelis-Menten elimination, each forming the metabolite BIM23B133 through its own transit compartment; two-compartment BIM23B133 whose clearance differs between the single- and multiple-ascending-dose parts (van Esdonk 2019). PD: serum GH turns over first-order around a basal level with Gaussian secretion pulses centred at subject-supplied pulse times (up to 14 per occasion, from deconvolution analysis); each pulse has its own random amplitude, and BIM23B065 in an effect compartment inhibits pulse secretion through an Emax function."
  reference <- paste(
    "van Esdonk MJ, Burggraaf J, Dehez M, van der Graaf PH, Stevens J.",
    "Quantification of the endogenous growth hormone and prolactin lowering",
    "effects of a somatostatin-dopamine chimera using population PK/PD modeling.",
    "J Pharmacokinet Pharmacodyn. 2020;47(3):229-239.",
    "doi:10.1007/s10928-020-09683-3.",
    "PK model from van Esdonk MJ, Stevens J, Stuurman FE, de Boon WMI, Dehez M,",
    "van der Graaf PH, Burggraaf J. The pharmacodynamic effects of a",
    "dopamine-somatostatin chimera agonist on the cardiovascular system.",
    "J Cardiovasc Pharmacol. 2019;74(2):128-136. doi:10.1097/FJC.0000000000000695.",
    sep = " "
  )
  vignette <- "vanEsdonk_2020_bim23b065_gh_prl"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")
  dosing <- "depot"

  covariateData <- list(
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Linear effect on the absorption rate constant, ka = (2.41 - 1.35 * BMI / 23.31) * exp(etalka) (van Esdonk 2019 Table 2 footnote); 23.31 kg/m^2 is the mean BMI of the BIM23B065-treated subjects (van Esdonk 2019 Table 1, 23.3 +/- 2.5 kg/m^2). Time-fixed.",
      source_name = "BMI"
    ),
    STUDY_BIM23B065_MAD = list(
      description = "Multiple-ascending-dose part indicator of the BIM23B065 phase 1 trial: 1 = multiple-ascending-dose part (13 days of dosing; GH sampled on day 7 and day 12), 0 = single-ascending-dose part (one dose, GH sampled once)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single-ascending-dose part)",
      notes = "Selects the BIM23B133 clearance (10.5 L/h in the single-ascending-dose part, 18.5 L/h in the multiple-ascending-dose part; van Esdonk 2019 Table 2) and switches off the extra initial GH amount, which the GH control stream (Online Resource 6) estimates only for PART = 1 (single-ascending-dose part). Time-fixed.",
      source_name = "PART (GH control stream, 1 = SAD, 2 = MAD); CLS.A.D./CLM.A.D. stratification of the PK model"
    ),
    OCC = list(
      description = "GH sampling occasion: 1 = the single-ascending-dose profile or the day-7 multiple-ascending-dose profile, 2 = the day-12 multiple-ascending-dose profile",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Consumed by the 'etaiov_lkel_growth_hormone ~ ... | OCC', 'etaiov_lpulse_width_growth_hormone ~ ... | OCC' and 'etalamp_growth_hormone_t<k> ~ ... | OCC' nesting syntax in ini(): between-occasion variability on the GH elimination rate and pulse width, and a fresh random amplitude for every pulse slot on every occasion (the control stream gives occasion 1 ETA(6)-ETA(19) and occasion 2 ETA(20)-ETA(28), all with the same variance). rxode2 draws an occasion effect per subject and occasion only when the event table has at least two OCC levels.",
      source_name = "OCC"
    ),
    GH_PULSE_T1 = list(
      description = "Centre time of GH secretion pulse slot 1",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "Time on the model time axis at which the Gaussian secretion pulse of slot 1 peaks. In the source the pulse times come from AutoDecon deconvolution of each subject's 20-min GH profile (Loc1 in the GH control stream). Set an unused slot to a time far outside the simulated window (e.g. -1e4) so its pulse contributes nothing.",
      source_name = "Loc1"
    ),
    GH_PULSE_T2 = list(
      description = "Centre time of GH secretion pulse slot 2",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 2.",
      source_name = "Loc2"
    ),
    GH_PULSE_T3 = list(
      description = "Centre time of GH secretion pulse slot 3",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 3.",
      source_name = "Loc3"
    ),
    GH_PULSE_T4 = list(
      description = "Centre time of GH secretion pulse slot 4",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 4.",
      source_name = "Loc4"
    ),
    GH_PULSE_T5 = list(
      description = "Centre time of GH secretion pulse slot 5",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 5.",
      source_name = "Loc5"
    ),
    GH_PULSE_T6 = list(
      description = "Centre time of GH secretion pulse slot 6",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 6.",
      source_name = "Loc6"
    ),
    GH_PULSE_T7 = list(
      description = "Centre time of GH secretion pulse slot 7",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 7.",
      source_name = "Loc7"
    ),
    GH_PULSE_T8 = list(
      description = "Centre time of GH secretion pulse slot 8",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 8.",
      source_name = "Loc8"
    ),
    GH_PULSE_T9 = list(
      description = "Centre time of GH secretion pulse slot 9",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 9.",
      source_name = "Loc9"
    ),
    GH_PULSE_T10 = list(
      description = "Centre time of GH secretion pulse slot 10",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 10.",
      source_name = "Loc10"
    ),
    GH_PULSE_T11 = list(
      description = "Centre time of GH secretion pulse slot 11",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 11.",
      source_name = "Loc11"
    ),
    GH_PULSE_T12 = list(
      description = "Centre time of GH secretion pulse slot 12",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 12.",
      source_name = "Loc12"
    ),
    GH_PULSE_T13 = list(
      description = "Centre time of GH secretion pulse slot 13",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 13.",
      source_name = "Loc13"
    ),
    GH_PULSE_T14 = list(
      description = "Centre time of GH secretion pulse slot 14",
      units = "h",
      type = "continuous",
      no_reference = paste(
        "A pulse onset time, which enters only as the elapsed time since that pulse (t -",
        "GH_PULSE_Tn); the covariate is a time origin, not a level with a reference."
      ),
      reference_category = NULL,
      notes = "As GH_PULSE_T1, for slot 14.",
      source_name = "Loc14"
    )
  )

  paper_specific_parameters <- c("lpulse_width_growth_hormone")

  compartmentData <- list(
    depot = list(analyte = "BIM23B065", units = "ug", specimen = "administration site", verified = TRUE),
    central = list(analyte = "BIM23B065", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "BIM23B065", units = "ug", specimen = "not applicable", verified = TRUE),
    transit_lin_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "not applicable", verified = TRUE),
    transit_mm_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "not applicable", verified = TRUE),
    central_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "plasma", verified = TRUE),
    peripheral1_bim23b133 = list(analyte = "BIM23B133", units = "ug", specimen = "not applicable", verified = TRUE),
    effect = list(analyte = "BIM23B065", units = "ug/L", specimen = "not applicable", verified = TRUE),
    growth_hormone = list(analyte = "growth hormone", units = "ng/mL", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 59L,
    n_studies = 1L,
    age_range = "mean 23.8 +/- 5.8 years (BIM23B065-treated) and 23.1 +/- 4.0 years (placebo)",
    weight_range = "mean 78.2 +/- 10.7 kg (BIM23B065-treated) and 78.0 +/- 10.3 kg (placebo)",
    sex_female_pct = 0,
    disease_state = "healthy male volunteers",
    dose_range = "BIM23B065 subcutaneous single doses of 0.1, 0.4, 0.8, 1.2 and 1.5 mg; multiple doses (13 days including a 6-day up-titration) of 1.2 mg q.d., 0.8 mg b.i.d. and 1.0 mg b.i.d. (b.i.d. at 8 h / 16 h intervals); placebo",
    regions = "Netherlands (Centre for Human Drug Research, Leiden)",
    notes = "Phase 1 randomized, double-blind, placebo-controlled SAD/MAD trial: 64 healthy men enrolled, 63 dosed (6 active + 2 placebo per cohort). GH analysis: 77 12-h profiles (20-min sampling) from 59 subjects, 3054 GH observations; 4 subjects with no GH above the LLOQ of 0.05 ng/mL were excluded, and values below the LLOQ were set to 0.05 ng/mL (van Esdonk 2020 Results). Demographics from van Esdonk 2019 Table 1 (same trial). The PK parameters come from van Esdonk 2019 (453 BIM23B065 and 589 BIM23B133 concentrations)."
  )

  ini({
    # ---- BIM23B065 (parent) PK: van Esdonk 2019 Table 2 ----
    lka <- log(2.41)
    label("Absorption rate constant intercept of the linear BMI relationship, ka at BMI = 0 (1/h)") # 2019 Table 2 'ka-intercept' 2.41 /h
    cov_bmi_ka <- -1.35
    label("Slope of ka per unit of BMI / 23.31 kg/m^2; ka = 2.41 - 1.35 * BMI / 23.31 (1/h)") # 2019 Table 2 'ka-slope' -1.35 /h/23.31 kg/m2
    lvc <- log(8.76)
    label("Central volume of distribution of BIM23B065 (L)") # 2019 Table 2 'Vcentral-parent' 8.76 L
    lvp <- log(334)
    label("Peripheral volume of distribution of BIM23B065 (L)") # 2019 Table 2 'Vperipheral-parent' 334 L
    lq <- log(41.5)
    label("Intercompartmental clearance of BIM23B065 (L/h)") # 2019 Table 2 'Qparent' 41.5 L/h
    lcl <- log(21.8)
    label("Linear clearance of BIM23B065, forming BIM23B133 through the linear transit compartment (L/h)") # 2019 Table 2 'CLparent' 21.8 L/h
    lvmax <- log(78.8)
    label("Maximum rate of the Michaelis-Menten elimination of BIM23B065, forming BIM23B133 (ug/h)") # 2019 Table 2 'Vmax' 0.0788 mg/h = 78.8 ug/h
    lkm <- log(0.673)
    label("Michaelis-Menten constant of BIM23B065 elimination (ug/L)") # 2019 Table 2 'KM' 0.673 ug/L

    # ---- BIM23B133 (metabolite) PK: van Esdonk 2019 Table 2 ----
    lktr_lin_bim23b133 <- log(0.22)
    label("Transit rate constant of BIM23B133 formed by linear BIM23B065 clearance (1/h)") # 2019 Table 2 'KT linear' 0.22 /h
    lktr_mm_bim23b133 <- log(0.332)
    label("Transit rate constant of BIM23B133 formed by Michaelis-Menten BIM23B065 elimination (1/h)") # 2019 Table 2 'KT non-linear' 0.332 /h
    lvc_bim23b133 <- log(5.51)
    label("Central volume of distribution of BIM23B133 (L)") # 2019 Table 2 'Vcentral-metabolite' 5.51 L
    lvp_bim23b133 <- log(4230)
    label("Peripheral volume of distribution of BIM23B133 (L)") # 2019 Table 2 'Vperipheral-metabolite' 4230 L
    lq_bim23b133 <- log(11.1)
    label("Intercompartmental clearance of BIM23B133 (L/h)") # 2019 Table 2 'Qmetabolite' 11.1 L/h
    lcl_bim23b133 <- log(10.5)
    label("Clearance of BIM23B133 in the single-ascending-dose part (L/h)") # 2019 Table 2 'CLS.A.D.-metabolite' 10.5 L/h
    lcl_bim23b133_bim23b065_mad <- log(18.5)
    label("Clearance of BIM23B133 in the multiple-ascending-dose part (L/h)") # 2019 Table 2 'CLM.A.D.-metabolite' 18.5 L/h

    # ---- GH system parameters: van Esdonk 2020 Table 1 and Online Resource 6 ----
    lrbase_growth_hormone <- log(0.056)
    label("Basal serum GH concentration; basal secretion rate = rbase * kel (ng/mL)") # Table 1 'Baseline' 0.056 ng/mL; OR6 THETA(1)
    lkel_growth_hormone <- log(3.6)
    label("First-order elimination rate constant of serum GH (1/h)") # Table 1 'kel-GH' 3.6 /h; OR6 THETA(2)
    lpulse_width_growth_hormone <- log(0.184)
    label("Standard deviation of the Gaussian GH secretion pulse (h)") # Table 1 'Secretion width' 0.184 h; OR6 THETA(3)
    lamp_growth_hormone <- log(1.69)
    label("Typical peak GH secretion rate of one pulse (ng/mL/h)") # Table 1 'Amplitude' 1.69 (printed unit ng/mL); OR6 THETA(4)
    lc0_growth_hormone <- log(0.0544)
    label("Extra GH above the basal level at the start of a single-ascending-dose record (ng/mL)") # OR6 THETA(5) 'A(0)' 0.0544; not in Table 1

    # ---- BIM23B065 effect on GH pulse secretion: Table 1 and OR6 ----
    lke0 <- log(1.25)
    label("Effect-compartment equilibration rate constant (1/h)") # Table 1 'Effect compartment rate' 1.25 /h; OR6 THETA(11)
    emax_growth_hormone <- 0.648
    label("Maximum fractional inhibition of GH pulse secretion (fraction)") # Table 1 'EMAX' -64.8 %; OR6 THETA(8) 0.648
    lec50_growth_hormone <- log(0.609)
    label("BIM23B065 effect-site concentration giving half-maximal inhibition of GH pulse secretion (ug/L)") # Table 1 'EC50' 0.609 ug/L; OR6 THETA(9)
    hill_growth_hormone <- fixed(1)
    label("Hill coefficient of the GH pulse inhibition (unitless)") # Table 1 'gamma' 1 (footnote b); OR6 THETA(10) 1 FIX

    # ---- IIV: van Esdonk 2019 Table 2 (PK) ----
    etalka ~ 0.0579 # 2019 Table 2 omega2 ka 0.0579 (CV 24.4%)
    etalkm ~ 0.351 # 2019 Table 2 omega2 KM 0.351 (CV 64.8%)
    etalcl ~ 0.304 # 2019 Table 2 omega2 CLparent 0.304 (CV 59.6%)
    etalktr_mm_bim23b133 ~ 0.585 # 2019 Table 2 omega2 KT non-linear 0.585 (CV 89.1%)
    etalcl_bim23b133 ~ 0.142 # 2019 Table 2 omega2 CL S.A.D.-metabolite 0.142 (CV 39%)
    etalcl_bim23b133_bim23b065_mad ~ 0.0662 # 2019 Table 2 omega2 CL M.A.D.-metabolite 0.0662 (CV 26.2%)
    etalvc_bim23b133 ~ 0.346 # 2019 Table 2 omega2 Vcentral-metabolite 0.346 (CV 64.3%)

    # ---- IIV: van Esdonk 2020 Table 1 and OR6 (GH) ----
    etalrbase_growth_hormone ~ 0.0288 # Table 1 omega2 baseline 0.0288 (CV 17.1%); OR6 OMEGA(1)
    etalkel_growth_hormone ~ 0.225 # Table 1 omega2 kel-GH 0.225 (CV 50.2%); OR6 OMEGA(2)
    etalpulse_width_growth_hormone ~ 0.0434 # Table 1 omega2 secretion width 0.0434 (CV 21%); OR6 OMEGA(3)
    etalc0_growth_hormone ~ 0.797 # OR6 OMEGA(5) 'A(0) initial amount in GH compartment' 0.797; not in Table 1

    # ---- BOV between GH sampling occasions: Table 1 and OR6 ----
    etaiov_lkel_growth_hormone ~ fix(0.00775) | OCC # Table 1 omega2 BOV kel-GH 0.00775 (CV 8.82%); OR6 ETA(33)/ETA(34)
    etaiov_lpulse_width_growth_hormone ~ fix(0.104) | OCC # Table 1 omega2 BOV secretion width 0.104 (CV 33.2%); OR6 ETA(35)/ETA(36)

    # ---- Inter-pulse amplitude variability, one random amplitude per pulse slot and occasion ----
    etalamp_growth_hormone_t1 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46 (CV 555%); OR6 ETA(6) occasion 1, ETA(20) occasion 2
    etalamp_growth_hormone_t2 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(7) / ETA(21)
    etalamp_growth_hormone_t3 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(8) / ETA(22)
    etalamp_growth_hormone_t4 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(9) / ETA(23)
    etalamp_growth_hormone_t5 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(10) / ETA(24)
    etalamp_growth_hormone_t6 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(11) / ETA(25)
    etalamp_growth_hormone_t7 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(12) / ETA(26)
    etalamp_growth_hormone_t8 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(13) / ETA(27)
    etalamp_growth_hormone_t9 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(14) / ETA(28)
    etalamp_growth_hormone_t10 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(15) (occasion 1 only in the source)
    etalamp_growth_hormone_t11 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(16) (occasion 1 only in the source)
    etalamp_growth_hormone_t12 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(17) (occasion 1 only in the source)
    etalamp_growth_hormone_t13 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(18) (occasion 1 only in the source)
    etalamp_growth_hormone_t14 ~ fix(3.46) | OCC # Table 1 omega2 amplitude between pulses 3.46; OR6 ETA(19) (occasion 1 only in the source)

    # ---- Residual error ----
    propSd <- sqrt(0.0216)
    label("Proportional residual error on BIM23B065 plasma concentration (fraction)") # 2019 Table 2 sigma2 proportional parent 0.0216
    addSd <- sqrt(1.69e-3)
    label("Additive residual error on BIM23B065 plasma concentration (ng/mL)") # 2019 Table 2 sigma2 additive parent 1.69e-03
    propSd_bim23b133 <- sqrt(0.062)
    label("Proportional residual error on BIM23B133 plasma concentration (fraction)") # 2019 Table 2 sigma2 proportional metabolite 0.062
    propSd_growth_hormone <- sqrt(0.0247)
    label("Proportional residual error on serum GH (fraction)") # Table 1 sigma2 proportional error 0.0247; OR6 SIGMA(1)
  })
  model({
    # ---- Individual PK parameters (van Esdonk 2019; OR6 $PK) ----
    ka <- (exp(lka) + cov_bmi_ka * BMI / 23.31) * exp(etalka)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q <- exp(lq)
    cl <- exp(lcl + etalcl)
    vmax <- exp(lvmax)
    km <- exp(lkm + etalkm)
    ktr_lin_bim23b133 <- exp(lktr_lin_bim23b133)
    ktr_mm_bim23b133 <- exp(lktr_mm_bim23b133 + etalktr_mm_bim23b133)
    vc_bim23b133 <- exp(lvc_bim23b133 + etalvc_bim23b133)
    vp_bim23b133 <- exp(lvp_bim23b133)
    q_bim23b133 <- exp(lq_bim23b133)
    cl_bim23b133_sad <- exp(lcl_bim23b133 + etalcl_bim23b133)
    cl_bim23b133_bim23b065_mad <- exp(lcl_bim23b133_bim23b065_mad + etalcl_bim23b133_bim23b065_mad)
    cl_bim23b133 <- cl_bim23b133_sad * (1 - STUDY_BIM23B065_MAD) + cl_bim23b133_bim23b065_mad * STUDY_BIM23B065_MAD

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_bim23b133 <- cl_bim23b133 / vc_bim23b133
    k12_bim23b133 <- q_bim23b133 / vc_bim23b133
    k21_bim23b133 <- q_bim23b133 / vp_bim23b133

    # ---- Individual GH parameters (OR6 $PK) ----
    rbase_growth_hormone <- exp(lrbase_growth_hormone + etalrbase_growth_hormone)
    kel_growth_hormone <- exp(lkel_growth_hormone + etalkel_growth_hormone + etaiov_lkel_growth_hormone)
    pulse_width_growth_hormone <- exp(lpulse_width_growth_hormone + etalpulse_width_growth_hormone + etaiov_lpulse_width_growth_hormone)
    kin_growth_hormone <- rbase_growth_hormone * kel_growth_hormone
    c0_growth_hormone <- exp(lc0_growth_hormone + etalc0_growth_hormone) * (1 - STUDY_BIM23B065_MAD)
    ke0 <- exp(lke0)
    ec50_growth_hormone <- exp(lec50_growth_hormone)

    amp1 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t1)
    amp2 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t2)
    amp3 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t3)
    amp4 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t4)
    amp5 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t5)
    amp6 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t6)
    amp7 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t7)
    amp8 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t8)
    amp9 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t9)
    amp10 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t10)
    amp11 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t11)
    amp12 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t12)
    amp13 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t13)
    amp14 <- exp(lamp_growth_hormone + etalamp_growth_hormone_t14)

    # ---- PK ODEs (OR6 $DES DADT(1)-DADT(7)) ----
    Cc <- central / vc
    mm_elim <- vmax * Cc / (km + Cc)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - k12 * central + k21 * peripheral1 - mm_elim - kel * central
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(transit_lin_bim23b133) <- kel * central - ktr_lin_bim23b133 * transit_lin_bim23b133
    d/dt(transit_mm_bim23b133) <- mm_elim - ktr_mm_bim23b133 * transit_mm_bim23b133
    d/dt(central_bim23b133) <- ktr_lin_bim23b133 * transit_lin_bim23b133 + ktr_mm_bim23b133 * transit_mm_bim23b133 -
      kel_bim23b133 * central_bim23b133 - k12_bim23b133 * central_bim23b133 + k21_bim23b133 * peripheral1_bim23b133
    d/dt(peripheral1_bim23b133) <- k12_bim23b133 * central_bim23b133 - k21_bim23b133 * peripheral1_bim23b133

    # ---- Effect compartment driven by the BIM23B065 plasma concentration (Table 1 EC50 in ug/L) ----
    d/dt(effect) <- ke0 * (Cc - effect)
    eff <- emax_growth_hormone * effect^hill_growth_hormone /
      (ec50_growth_hormone^hill_growth_hormone + effect^hill_growth_hormone)

    # ---- Gaussian secretion pulses at the supplied centre times, inhibited by the drug (OR6 RIN1-RIN14) ----
    secretion <- (amp1 * exp(-0.5 * ((t - GH_PULSE_T1) / pulse_width_growth_hormone)^2) +
      amp2 * exp(-0.5 * ((t - GH_PULSE_T2) / pulse_width_growth_hormone)^2) +
      amp3 * exp(-0.5 * ((t - GH_PULSE_T3) / pulse_width_growth_hormone)^2) +
      amp4 * exp(-0.5 * ((t - GH_PULSE_T4) / pulse_width_growth_hormone)^2) +
      amp5 * exp(-0.5 * ((t - GH_PULSE_T5) / pulse_width_growth_hormone)^2) +
      amp6 * exp(-0.5 * ((t - GH_PULSE_T6) / pulse_width_growth_hormone)^2) +
      amp7 * exp(-0.5 * ((t - GH_PULSE_T7) / pulse_width_growth_hormone)^2) +
      amp8 * exp(-0.5 * ((t - GH_PULSE_T8) / pulse_width_growth_hormone)^2) +
      amp9 * exp(-0.5 * ((t - GH_PULSE_T9) / pulse_width_growth_hormone)^2) +
      amp10 * exp(-0.5 * ((t - GH_PULSE_T10) / pulse_width_growth_hormone)^2) +
      amp11 * exp(-0.5 * ((t - GH_PULSE_T11) / pulse_width_growth_hormone)^2) +
      amp12 * exp(-0.5 * ((t - GH_PULSE_T12) / pulse_width_growth_hormone)^2) +
      amp13 * exp(-0.5 * ((t - GH_PULSE_T13) / pulse_width_growth_hormone)^2) +
      amp14 * exp(-0.5 * ((t - GH_PULSE_T14) / pulse_width_growth_hormone)^2)) * (1 - eff)

    # ---- Serum GH turnover (OR6 DADT(8); A_0(8) = BASELINE + initA) ----
    growth_hormone(0) <- rbase_growth_hormone + c0_growth_hormone
    d/dt(growth_hormone) <- kin_growth_hormone + secretion - kel_growth_hormone * growth_hormone

    # ---- Observations ----
    Cc_bim23b133 <- central_bim23b133 / vc_bim23b133
    Cc ~ add(addSd) + prop(propSd)
    Cc_bim23b133 ~ prop(propSd_bim23b133)
    growth_hormone ~ prop(propSd_growth_hormone)
  })
}
