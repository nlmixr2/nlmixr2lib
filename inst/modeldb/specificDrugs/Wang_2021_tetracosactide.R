Wang_2021_tetracosactide <- function() {
  description <- paste(
    "Population PK/PD model for subcutaneous synthetic ACTH1-24 depot",
    "(tetracosactide zinc suspension, MNK-1411) in healthy adults (Wang",
    "2021). PK: two-compartment disposition of plasma ACTH1-24 with dual",
    "absorption -- a fast zero-order input straight into the central",
    "compartment (fraction F0 = 0.3, duration 0.2 h, no lag) and a slow",
    "first-order input (ka 0.2 1/h) after a 1-h lag -- and allometric body",
    "weight scaling on a 75 kg reference (exponent 0.75 on CL and CL2, 1 on",
    "V and V2), with inter-occasion variability on CL between day 1 and day",
    "5. PD: indirect-response stimulation of baseline-adjusted plasma free",
    "cortisol, d(dfree)/dt = Emax * C / (EC50 + C) - Kout * dfree, where",
    "Emax = Kin x E'max is a production rate (ng/mL/h) and the Hill",
    "coefficient, unreported, is taken as 1."
  )
  reference <- paste(
    "Wang X, Pham L, Poola N, Brooks LR, Due B (2021). Comparison of",
    "Steroidogenic Exposure Following the Administration of Repository",
    "Corticotropin Injection With a Synthetic ACTH1-24 Depot and",
    "Methylprednisolone in Healthy Subjects. Clinical Pharmacology in Drug",
    "Development 10(7):777-788. doi:10.1002/cpdd.894."
  )
  vignette <- "Wang_2021_tetracosactide"
  units <- list(time = "h", dosing = "mg", concentration = "pg/mL")

  # Change-from-baseline free-cortisol response state of this paper's
  # indirect-response model; not a reusable compartment role.
  paper_specific_compartments <- c("cortisolcfb_unbound")

  compartmentData <- list(
    depot = list(analyte = "tetracosactide", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tetracosactide", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tetracosactide", units = "mg", specimen = "plasma", verified = TRUE),
    cortisolcfb_unbound = list(analyte = "cortisol", units = "ng/mL", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Supplementary Table S1: V and V2 scale as (WT/75), CL and CL2 as",
        "(WT/75)^0.75; the exponents carry no RSE and are treated as fixed.",
        "Discussion: 'only body weight was found to be a significant",
        "covariate for clearance and volume of distribution' and the",
        "analysis data set spanned 53-96 kg."
      ),
      source_name = "WT"
    ),
    OCC = list(
      description = "Occasion index for the inter-occasion variability on CL",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Supplementary Table S1 reports IOV on CL of 27% with separate",
        "shrinkage for 'Day 1' and 'Day 5', the two intensive-sampling days",
        "of the once-daily 5-day multiple-ascending-dose study. OCC = 1",
        "marks records of the day-1 occasion and OCC = 2 the day-5",
        "occasion. Decomposed inside model() into indicators oc1 / oc2. For",
        "a single-occasion simulation pass OCC = 1."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55,
    n_studies = 1,
    age_range = "18-55 years (cohort means 29-35 years)",
    weight_range = "53-96 kg in the modelling data set (cohort means 74-79 kg)",
    sex_female_pct = 38,
    race_ethnicity = "White 67%, Black 31%, Asian 2%; Hispanic or Latino 35% (Table 1, the four synthetic ACTH1-24 depot cohorts)",
    disease_state = "Healthy adults",
    dose_range = "Synthetic ACTH1-24 depot 0.5, 0.75 or 1 mg SC, or 1 mg IM, once daily for 5 days",
    regions = "United States (single centre, Austin, Texas)",
    notes = paste(
      "Phase 1 multiple-ascending-dose study of MNK-1411 (August-December",
      "2016). 55 subjects in the four multiple-dose cohorts (14, 14, 14, 13);",
      "the 1.5 mg single-dose cohort (n = 14) was excluded. Supplementary",
      "Table S1 is titled for SC administration. Free cortisol was measured",
      "by LC-MS/MS in plasma ultrafiltrate; day -1 profiles were subtracted",
      "to give baseline-adjusted values. Sex and race percentages are",
      "computed from Table 1 over the four cohorts."
    )
  )

  ini({
    # PK: Supplementary Table S1 (ACTH1-24 after SC synthetic ACTH1-24 depot)
    lcl <- log(1538)
    label("Apparent clearance CL at 75 kg (L/h)") # Table S1 'CL (L/h)' 1538 (RSE 5%) x (WT/75)^0.75
    lvc <- log(1184)
    label("Apparent central volume V at 75 kg (L)") # Table S1 'V (L)' 1184 (RSE 8%) x (WT/75)
    lq <- log(281)
    label("Apparent intercompartmental clearance CL2 at 75 kg (L/h)") # Table S1 'CL2 (L/h)' 281 (RSE 35%) x (WT/75)^0.75
    lvp <- log(11870)
    label("Apparent peripheral volume V2 at 75 kg (L)") # Table S1 'V2 (L)' 11870 (RSE 48%) x (WT/75)
    lka <- log(0.2)
    label("First-order absorption rate constant ka (1/h)") # Table S1 '1st-order: Ka (h-1)' 0.2 (RSE 6%)
    ltlag <- log(1)
    label("Lag time of the first-order absorption (h)") # Table S1 'Lag (h) of 1st order absorption' 1 (RSE 1%)
    ld1 <- log(0.2)
    label("Duration of the zero-order absorption into central (h)") # Table S1 '0-order: Dur (h)' 0.2 (RSE 0.3%)
    # The paper estimates F0, the zero-order fraction; the canonical logitffo
    # is the complementary first-order fraction, logit(1 - F0) = -logit(F0).
    logitf_first_order <- qlogis(1 - 0.3)
    label("Logit of the first-order (lagged) fraction of the dose, 1 - F0 (unitless)") # Table S1 'F0' 0.3 (RSE 4%)

    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent of WT on CL and CL2 (unitless)") # Table S1 '(WT/75)^0.75' on CL and CL2, no RSE
    cov_wt_vc <- fixed(1)
    label("Allometric exponent of WT on V and V2 (unitless)") # Table S1 '(WT/75)' on V and V2, no RSE

    # BSV/IOV reported as CV%; no CV definition is given, so variances are
    # log(1 + CV^2).
    etalcl ~ log(1 + 0.29^2) # Table S1 BSV CL 29% (shrinkage 11%)
    etalvc ~ log(1 + 0.38^2) # Table S1 BSV V 38%
    etalka ~ log(1 + 0.22^2) # Table S1 BSV Ka 22% (shrinkage 23%)
    # The paper's eta sits on logit(F0); on logitffo = -logit(F0) it has the
    # same variance with opposite sign.
    etalogitf_first_order ~ log(1 + 0.24^2) # Table S1 BSV F0 24% (shrinkage 26%), 'BSV on the logit for F0'
    etaiov_cl_1 ~ log(1 + 0.27^2) # Table S1 IOV CL 27% (shrinkage day 1 15%)
    etaiov_cl_2 ~ fixed(log(1 + 0.27^2)) # same IOV variance on the day-5 occasion (shrinkage 22%)

    propSd <- 0.26
    label("Proportional residual error, ACTH1-24 (fraction)") # Table S1 'Multiplicative error (%)' 26
    addSd <- 0.2
    label("Additive residual error, ACTH1-24 (pg/mL)") # Table S1 'Additive error (pg/mL)' 0.2

    # PD: Supplementary Table S2 (baseline-adjusted free cortisol)
    lemax <- log(21)
    label("Maximum ACTH1-24-stimulated free cortisol production rate, Kin x E'max (ng/mL/h)") # Table S2 'Emax (ng/mL/h)' 21 (RSE 5%)
    lkout <- log(0.4)
    label("First-order elimination rate constant of free cortisol Kout (1/h)") # Table S2 'Kout (1/h)' 0.4 (RSE 6%)
    lec50 <- log(0.8)
    label("ACTH1-24 concentration giving half-maximal stimulation EC50 (pg/mL)") # Table S2 'EC50 (pg/mL)' 0.8 (RSE 43%)
    # Main-text equations 3-4 and the Table S2 equation carry a Hill exponent
    # gamma, but no value is reported; the hyperbolic form (1) reproduces the
    # simulated Emax[BA] of Table S3 / Table 5 (56 ng/mL).
    hill <- fixed(1)
    label("Hill coefficient of the stimulation (unitless)") # not reported; assumed 1, see vignette

    etalemax ~ log(1 + 0.50^2) # Table S2 BSV Emax 50% (shrinkage 3%)
    etalkout ~ log(1 + 0.38^2) # Table S2 BSV Kout 38% (shrinkage 5%)
    etalec50 ~ log(1 + 2.19^2) # Table S2 BSV EC50 219% (shrinkage 16%)

    addSd_cortisolcfb_unbound <- 2
    label("Additive residual error, baseline-adjusted free cortisol (ng/mL)") # Table S2 'Residual additive error (ng/mL)' 2
    propSd_cortisolcfb_unbound <- 0.07
    label("Proportional residual error, baseline-adjusted free cortisol (fraction)") # Table S2 'Multiplicative error (%)' 7%
  })
  model({
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    cl <- exp(lcl + etalcl + iov_cl) * (WT / 75)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 75)^cov_wt_vc
    q <- exp(lq) * (WT / 75)^cov_wt_cl
    vp <- exp(lvp) * (WT / 75)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    d1 <- exp(ld1)
    f_first_order <- expit(logitf_first_order + etalogitf_first_order)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Each dose is given as two records of the same amount: one into depot
    # (first-order fraction ffo after the lag) and one into central with
    # rate = -2 (zero-order fraction 1 - ffo over d1, no lag).
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    f(depot) <- f_first_order
    alag(depot) <- tlag
    f(central) <- 1 - f_first_order
    dur(central) <- d1

    # mg/L -> pg/mL: x 1e9 pg/mg / 1e3 mL/L
    Cc <- central / vc * 1e6

    emax <- exp(lemax + etalemax)
    kout <- exp(lkout + etalkout)
    ec50 <- exp(lec50 + etalec50)
    stim <- emax * Cc^hill / (ec50^hill + Cc^hill)
    d/dt(cortisolcfb_unbound) <- stim - kout * cortisolcfb_unbound

    Cc ~ add(addSd) + prop(propSd)
    cortisolcfb_unbound ~ add(addSd_cortisolcfb_unbound) + prop(propSd_cortisolcfb_unbound)
  })
}
