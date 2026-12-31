Keller_2024_BI836880 <- function() {
  description <- "Population PK/PD model for BI 836880 (humanized bispecific VEGF/Ang-2-blocking nanobody with an albumin-binding module) in adults with advanced solid tumours (Keller 2024): two-compartment PK with linear clearance, allometric body-weight scaling and a time-varying serum-albumin effect on clearance, sequentially linked to a mass-action binding model in which BI 836880 in the central compartment binds free angiopoietin-2 (Ang-2) into a complex cleared at its own rate; Ang-2 synthesis carries between-occasion variability."
  reference <- "Keller S, Kunz U, Schmid U, Beusmans J, Buchert M, He M, Jayadeva G, Le Tourneau C, Luedtke D, Niessen HG, Oum'hamed Z, Pleiner S, Wang X, Graeser R. Comprehensive biomarker and modeling approach to support dose finding for BI 836880, a VEGF/Ang-2 inhibitor. J Transl Med. 2024;22:934. doi:10.1186/s12967-024-05612-x"
  vignette <- "Keller_2024_BI836880"

  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline (time-fixed). Allometric power scaling with reference 70 kg; the exponents were FIXED at 0.75 on CL and Q and 1 on Vc and Vp because the estimated exponents were imprecise (Results, PopPK/PD modeling; Supplement Table S2 rows 'CL, Q weight' and 'Vc, VP weight').",
      source_name = "Weight"
    ),
    ALB = list(
      description = "Serum albumin (human serum albumin, HSA)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "TIME-VARYING (Methods: 'HSA, eGFR and ALP were included as time-varying covariates', missing values imputed by last observation carried forward). Power effect on CL with reference 40 g/L and exponent -0.744 (Supplement Table S2 footnote: individual clearance = CL * (HSA/40 g/L)^CLHSA * (Weight/70 kg)^0.75 * exp(IIV)); lower albumin gives faster clearance, consistent with the albumin-binding half-life extension.",
      source_name = "HSA"
    ),
    STUDY_1336_6 = list(
      description = "Study 1336.6 (NCT02689505, once-weekly dosing) indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (study 1336.1, NCT02674152, every-3-weeks dosing)",
      notes = "Subject-level (time-fixed). Selects the study-specific additive residual SD of the BI 836880 plasma concentration (Supplement Table S2: sigma-add (study .1) 2.27 mg/L, sigma-add (study .6) 0.803 mg/L). It has no effect on any structural parameter or on the Ang-2 endpoints.",
      source_name = "study"
    ),
    OCC = list(
      description = "Occasion: 3-week treatment cycle number (1, 2, ..., 12)",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- decomposed into occasion indicators that select the per-occasion eta on the Ang-2 synthesis rate",
      notes = "Carries only the between-occasion variability on the Ang-2 synthesis rate (Supplement Table S3 'omega IOV-synthesis Ang-2' 27.8% CV; Methods: 'IOV was included on Ang-2 synthesis to accommodate for the variability in total Ang-2 levels over time'). The paper does not define an occasion; one occasion per 3-week treatment cycle is assumed here, with twelve slots covering the cycles 1-12 sampling schedule of study 1336.1. An OCC value outside 1-12 switches the IOV term off (typical-value occasion).",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Sex indicator (1 = female)",
      units = "(binary)",
      type = "binary",
      notes = "In the full covariate model on CL; removed from the final model (Results: of the five covariates on CL in the full model, 'only HSA had a statistically significant, but minor effect')."
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate (time-varying)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = "eGFR was in the full covariate model on CL and was removed from the final model because of its small effect size and high estimation uncertainty (Results)."
    ),
    ALP = list(
      description = "Alkaline phosphatase (time-varying)",
      units = "U/L",
      type = "continuous",
      notes = "In the full covariate model on CL; removed from the final model because of its small effect size and high estimation uncertainty (Results)."
    ),
    ECOG_GE1 = list(
      description = "ECOG performance status >= 1 indicator",
      units = "(binary)",
      type = "binary",
      notes = "ECOG performance status was in the full covariate model on CL and was removed from the final model (Results); the paper does not state how the status was coded."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positive indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened in the initial PK covariate screening (Methods) and not retained."
    )
  )

  paper_specific_parameters <- c(
    "sd_ratio_q",
    "sd_ratio_vp"
  )

  compartmentData <- list(
    central = list(analyte = "BI 836880 (total)", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "BI 836880", units = "mg", specimen = "tissue", verified = TRUE),
    target = list(analyte = "free angiopoietin-2", units = "ug/L", specimen = "plasma", verified = TRUE),
    complex = list(analyte = "BI 836880-angiopoietin-2 complex", units = "ug/L", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = NA_integer_,
    n_studies = 2,
    disease_state = "Adults with locally advanced or metastatic solid tumours refractory to standard therapy, or for which standard therapy was not reliably effective",
    dose_range = "40-1000 mg IV infusion every 3 weeks (study 1336.1) and from 40 mg IV once weekly (study 1336.6, maximum tolerated dose 180 mg qw); the paper's simulations use 40-720 mg q3w as 90-min infusions",
    regions = "Not reported in the source (country of study site was screened as a PK covariate)",
    notes = "Pooled phase I dose-escalation studies 1336.1 (NCT02674152, q3w) and 1336.6 (NCT02689505, qw). The paper reports neither the number of patients in the PopPK/PD dataset nor their demographics (study 1336.1 biomarker analysis: 29 patients at baseline across 40, 120, 360, 720 and 1000 mg q3w; 771 free Ang-2 samples, 25% quantifiable). Body-weight and albumin reference values are 70 kg and 40 g/L (Supplement Table S2 footnote)."
  )

  ini({
    # ---- Structural PK (Supplement Table S2; reference 70 kg, albumin 40 g/L) ----
    lcl <- log(0.0125); label("Clearance at 70 kg and albumin 40 g/L, CL (L/h)") # Table S2 CL 0.0125 L/h (RSE 3.61%)
    lvc <- log(3.48); label("Central volume at 70 kg, Vc (L)") # Table S2 Vc 3.48 L (RSE 2.68%)
    lq <- log(0.0326); label("Intercompartmental clearance at 70 kg, Q (L/h)") # Table S2 Q 0.0326 L/h (RSE 6.82%)
    lvp <- log(2.79); label("Peripheral volume at 70 kg, Vp (L)") # Table S2 Vp 2.79 L (RSE 4.82%)

    # ---- PK covariate effects ----
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CL (unitless)") # Table S2 'CL, Q weight' 0.750 Fixed
    cov_wt_q <- fixed(0.75); label("Allometric exponent of WT/70 on Q (unitless)") # Table S2 'CL, Q weight' 0.750 Fixed (one shared exponent)
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on Vc (unitless)") # Table S2 'Vc, VP weight' 1.00 Fixed
    cov_wt_vp <- fixed(1); label("Allometric exponent of WT/70 on Vp (unitless)") # Table S2 'Vc, VP weight' 1.00 Fixed (one shared exponent)
    cov_alb_cl <- -0.744; label("Power exponent of ALB/40 on CL (unitless)") # Table S2 CLHSA -0.744 (RSE 16.9%)

    # ---- Shared Vc/Vp/Q random effect (Table S2 footnote) ----
    # One eta is shared by Vc, Vp and Q; Vp and Q apply it scaled:
    # 'IIV on Q = omega Vc/Vp/Q * IIV Q scale', 'IIV on Vp = omega Vc/Vp/Q * IIV Vp scale'.
    sd_ratio_q <- 0.973; label("Ratio of the Q to the Vc IIV standard deviation, shared eta (unitless)") # Table S2 'IIV Q scale' 0.973 (RSE 32.4%)
    sd_ratio_vp <- 1.30; label("Ratio of the Vp to the Vc IIV standard deviation, shared eta (unitless)") # Table S2 'IIV Vp scale' 1.30 (RSE 17.3%)

    # ---- Structural PD: free Ang-2 turnover and BI 836880 binding (Supplement Table S3) ----
    lrbase_target <- log(2.21); label("Baseline free (= total) Ang-2 concentration, recombinant-standard equivalents (ug/L)") # Table S3 'Baseline Ang-2' 2.21 ugEq/L (RSE 8.56%)
    lkdeg <- log(15.0); label("First-order turnover rate constant of free Ang-2 (1/h)") # Table S3 'Turnover Ang-2' 15.0 /h (RSE 13.2%)
    lkon <- log(14.8); label("Association rate constant of BI 836880 with Ang-2 (L/mg/h)") # Table S3 Kon 14.8 /(h mg/L) (RSE 17.3%)
    lkoff <- fixed(log(0.00674)); label("Dissociation rate constant of the BI 836880-Ang-2 complex (1/h)") # Table S3 Koff 0.00674 /h Fixed
    lcl_complex <- log(0.313); label("Clearance of the BI 836880-Ang-2 complex (L/h)") # Table S3 'CL complex' 0.313 L/h (RSE 22.6%)

    # ---- IIV and IOV ----
    # Tables S2/S3 report IIV and IOV as 'CV %'. The conversion is
    # omega^2 = log(1 + CV^2): the printed 95% CIs are a symmetric Wald interval
    # on omega^2 mapped back through CV = sqrt(exp(omega^2) - 1), and only that
    # reading reproduces the wide rows -- Kon 79.1% (45.6, 109): log(1 + 0.791^2)
    # = 0.4860 against the CI-bound midpoint (0.1888 + 0.7830) / 2 = 0.4859, with
    # RSE 15.6% on the SD scale exactly; omega = CV / 100 would put the midpoint
    # at 0.698 against 0.626. Baseline Ang-2 43.2% (27.0, 55.9) agrees the same
    # way (0.1711 vs 0.1711).
    # 'CorVc/Vp/Q-CL' 0.533 is the correlation of the CL eta with the shared eta.
    etalcl + etalvc ~ c(
      log(1 + 0.231^2),
      0.533 * sqrt(log(1 + 0.231^2) * log(1 + 0.189^2)),
      log(1 + 0.189^2)
    ) # Table S2 omega CL 23.1% CV; CorVc/Vp/Q-CL 0.533; omega Vc/Vp/Q 18.9% CV
    etalrbase_target ~ log(1 + 0.432^2) # Table S3 omega 'Baseline Ang-2' 43.2% CV
    etalcl_complex ~ log(1 + 0.406^2) # Table S3 omega 'CL complex' 40.6% CV
    etalkon ~ log(1 + 0.791^2) # Table S3 omega Kon 79.1% CV
    # One IOV variance shared by every occasion (NONMEM SAME); occasions 2-12 fixed to it.
    etaiov_ksyn_1 ~ log(1 + 0.278^2) # Table S3 omega 'IOV-synthesis Ang-2' 27.8% CV
    etaiov_ksyn_2 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 2
    etaiov_ksyn_3 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 3
    etaiov_ksyn_4 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 4
    etaiov_ksyn_5 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 5
    etaiov_ksyn_6 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 6
    etaiov_ksyn_7 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 7
    etaiov_ksyn_8 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 8
    etaiov_ksyn_9 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 9
    etaiov_ksyn_10 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 10
    etaiov_ksyn_11 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 11
    etaiov_ksyn_12 ~ fixed(log(1 + 0.278^2)) # Table S3 27.8% CV; shared variance, occasion 12

    # ---- Residual error ----
    # The residual rows carry a CI symmetric on the SD scale with the RSE on that
    # scale (free Ang-2 59.8% (54.6, 64.9): midpoint 59.75, half-width / 1.96 =
    # 2.63 = 4.39% of 59.8, as printed), i.e. they were estimated as SD-scale
    # THETAs, so the CV% / 100 is the proportional SD.
    propSd <- 0.128; label("Proportional residual SD, BI 836880 plasma concentration (fraction)") # Table S2 sigma prop 12.8% CV (RSE 2.32%)
    addSd_Cc_study1 <- 2.27; label("Additive residual SD, BI 836880, study 1336.1 (mg/L)") # Table S2 'sigma add (study .1)' 2.27 mg/L (RSE 10.6%)
    addSd_Cc_study6 <- 0.803; label("Additive residual SD, BI 836880, study 1336.6 (mg/L)") # Table S2 'sigma add (study .6)' 0.803 mg/L (RSE 18.8%)
    propSd_Ctarget <- 0.598; label("Proportional residual SD, free Ang-2 (fraction)") # Table S3 sigma 'Free Ang-2' 59.8% CV (RSE 4.39%)
    propSd_Ctotal_target <- 0.286; label("Proportional residual SD, total Ang-2 (fraction)") # Table S3 sigma 'Total Ang-2' 28.6% CV (RSE 3.45%)
  })

  model({
    # ---- Individual PK parameters (Table S2 footnote) ----
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * (ALB / 40)^cov_alb_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq + sd_ratio_q * etalvc) * (WT / 70)^cov_wt_q
    vp <- exp(lvp + sd_ratio_vp * etalvc) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # ---- Individual PD parameters ----
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    oc10 <- (OCC == 10)
    oc11 <- (OCC == 11)
    oc12 <- (OCC == 12)
    iov_ksyn <- oc1 * etaiov_ksyn_1 + oc2 * etaiov_ksyn_2 + oc3 * etaiov_ksyn_3 +
      oc4 * etaiov_ksyn_4 + oc5 * etaiov_ksyn_5 + oc6 * etaiov_ksyn_6 +
      oc7 * etaiov_ksyn_7 + oc8 * etaiov_ksyn_8 + oc9 * etaiov_ksyn_9 +
      oc10 * etaiov_ksyn_10 + oc11 * etaiov_ksyn_11 + oc12 * etaiov_ksyn_12

    rbase_target <- exp(lrbase_target + etalrbase_target)
    kdeg <- exp(lkdeg)
    kon <- exp(lkon + etalkon)
    koff <- exp(lkoff)
    cl_complex <- exp(lcl_complex + etalcl_complex)
    # The complex sits in the central compartment and is eliminated by its own
    # clearance over the individual central volume.
    kint <- cl_complex / vc
    # Table S3 footnote: synthesis rate of Ang-2 = Baseline Ang-2 * Ang-2 Turnover,
    # with the between-occasion variability on that product.
    ksyn <- rbase_target * kdeg * exp(iov_ksyn)

    Cc <- central / vc

    # ---- PK (two-compartment, linear) ----
    # Sequential PK/PD: the PD was fitted on PK-model-predicted concentrations,
    # so binding to Ang-2 does not feed back on the drug.
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # ---- Mass-action binding of free Ang-2 (Results, PopPK/PD modeling) ----
    # target and complex are concentrations in ug/L (ugEq/L in the source); kon is per mg/L of BI 836880.
    target(0) <- rbase_target
    d/dt(target) <- ksyn - kdeg * target - kon * Cc * target + koff * complex
    d/dt(complex) <- kon * Cc * target - koff * complex - kint * complex

    Ctarget <- target
    Ctotal_target <- target + complex

    addSd <- addSd_Cc_study1 * (1 - STUDY_1336_6) + addSd_Cc_study6 * STUDY_1336_6

    Cc ~ add(addSd) + prop(propSd)
    Ctarget ~ prop(propSd_Ctarget)
    Ctotal_target ~ prop(propSd_Ctotal_target)
  })
}
