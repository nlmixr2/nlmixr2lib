Akashita_2015_biapenem <- function() {
  description <- "Two-compartment IV PK model for biapenem in 7 Japanese adult intensive care patients undergoing continuous hemodiafiltration (CHDF) with a polysulfone membrane (Akashita 2015). Elimination from the central compartment is the sum of a first-order non-CHDF route (residual renal plus non-renal, k10) and a CHDF route whose clearance is the effluent flow (dialysate plus filtrate flow, QD + QF) times the membrane sieving coefficient (k13 = (QF + QD) x SC / V1). Typical values are the arithmetic means of the standard two-stage individual fits; between-subject variability is carried as log-normal from the two-stage coefficients of variation. The filtrate-dialysate (hemofilter) compartment of the source is not included because its volume is not reported."
  reference <- "Akashita G, Hosaka Y, Noda T, Isoda K, Shimada T, Sawamoto K, Miyamoto K, Taniguchi T, Sai Y. PK/PD analysis of biapenem in patients undergoing continuous hemodiafiltration. J Pharm Health Care Sci. 2015;1:31. doi:10.1186/s40780-015-0031-6"
  vignette <- "Akashita_2015_biapenem"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  # Issue #482: what each ODE state holds, in what amount units, in what
  # biological matrix. verified = TRUE: Akashita 2015 Methods (biapenem in
  # plasma by HPLC-UV; X1 and X2 are amounts in mg) and Figure 1.
  compartmentData <- list(
    central = list(analyte = "biapenem", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "biapenem", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    RRT_CRRT_EFFLUENT_FLOW = list(
      description = "CHDF effluent flow rate, the sum of the dialysate flow rate QD and the filtration flow rate QF",
      units = "mL/h",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Akashita 2015 Methods 'CHDF': standard prescription QB 80 mL/min, QD 500 mL/h, QS 500 mL/h",
        "(post-dilution substitution) and QF 1000 mL/h, so QF + QD = 1500 mL/h, adjusted to each",
        "patient's status. Equations for k13 and k30: k13 = (QF + QD) x SC / V1 with QF and QD in L/h;",
        "the model divides this column by 1000 to get L/h. QF is the total ultrafiltrate (it already",
        "contains the substitution volume), so QF + QD is the total effluent leaving the filter, which",
        "is what the canonical column records. The Discussion gives QF + QD = 1.5-1.7 L/h across the",
        "cohort and Figure 4 simulates 1.5, 1.6 and 1.7 L/h. The model applies only while CHDF is",
        "running: every patient was on CHDF and the non-CHDF clearance was estimated under it."
      ),
      source_name = "QF + QD"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Glomerular filtration rate before CHDF, from the Japanese eGFR equation de-indexed by body surface area",
      units = "mL/min",
      type = "continuous",
      notes = paste(
        "Akashita 2015 Methods: GFR (mL/min/body) = eGFR x BSA / 1.73 with the Japanese Society of",
        "Nephrology serum-creatinine eGFR equation; Table 1 range 8.4-63.3 mL/min (mean 30.7). Figure 3",
        "reports a post hoc linear regression CL_non-CHDF (L/h) = 1.86 x GFR (L/h) + 1.02 (r^2 = 0.97)",
        "across the 7 individual estimates, but the compartmental model and the Monte Carlo simulation",
        "do not include renal function (Discussion, limitations). The regression is shown in the",
        "vignette as an override of the non-CHDF clearance; it is not part of this model."
      )
    )
  )

  population <- list(
    species = "human",
    n_subjects = 7L,
    n_studies = 1L,
    age_range = "33-80 years (Table 1)",
    age_mean = "63.1 +/- 15.6 years (Table 1)",
    weight_range = "47.8-95.1 kg (Table 1)",
    weight_mean = "64.3 +/- 15.3 kg (Table 1)",
    height_mean = "160.1 +/- 7.5 cm (Table 1)",
    bsa_mean = "1.65 +/- 0.19 m^2 (Table 1)",
    sex_female_pct = 28.6,
    race_ethnicity = "Japanese (single centre, Kanazawa University Hospital)",
    disease_state = "Adult intensive care patients receiving CHDF for acute renal failure or cytokine removal and prescribed biapenem for infection; the Discussion notes that some patients had sepsis.",
    renal_function = "GFR before CHDF 8.4-63.3 mL/min/body (mean 30.7 +/- 21.9, Table 1). CHDF through a 1.3 m^2 polysulfone hemofilter (EXCELFLO AEF-13); QB 80 mL/min, QD 500 mL/h, QS 500 mL/h, QF 1000 mL/h, adjusted per patient.",
    dose_range = "Biapenem 300 mg by 0.5 h (2 patients) or 1 h (5 patients) intravenous infusion every 6, 8 or 12 h (Table 1).",
    regions = "Japan",
    notes = "Plasma and filtrate-dialysate sampled before dosing, at 0, 0.5, 1, 2 and 4 h after the infusion and just before the next dose; HPLC-UV, linear 0.1-50 ug/mL. Plasma and filtrate-dialysate concentrations were fitted concurrently, patient by patient, in Napp 2.31 (standard two-stage method); Table 3 reports the individual estimates with their mean and SD. Sieving coefficient 1.00 +/- 0.06 by non-compartmental analysis (Table 2)."
  )

  ini({
    # Typical values: Akashita 2015 Table 3 'Mean' row (also Results text),
    # the arithmetic means of the 7 standard two-stage individual fits. The
    # micro-constants are stored as published; model() routes the ODEs through
    # q / vp so a default rxSolve() keeps the peripheral compartment.
    lvc <- log(13.46); label("Central volume of distribution V1 (L)") # Table 3 mean V1 = 13.46 L (SD 5.29)
    lkel <- log(0.39); label("Non-CHDF elimination rate constant k10 (1/h)") # Table 3 mean k10 = 0.39 1/h (SD 0.22)
    lk12 <- log(0.75); label("Central-to-peripheral rate constant k12 (1/h)") # Table 3 mean k12 = 0.75 1/h (SD 0.71)
    lk21 <- log(0.95); label("Peripheral-to-central rate constant k21 (1/h)") # Table 3 mean k21 = 0.95 1/h (SD 0.27)

    # Sieving coefficient of the polysulfone membrane by non-compartmental
    # analysis (AUC_FD / AUC_plasma); enters k13 = (QF + QD) x SC / V1.
    sieving <- fixed(1.00); label("Sieving coefficient of the hemofilter membrane (fraction)") # Table 2 mean SC = 1.00 (SD 0.06); Results 'SC of the PS membrane was calculated to be 1.00 +/- 0.06'

    # Between-subject variability: Table 3 two-stage SD / mean, carried as
    # log-normal with omega^2 = log(CV^2 + 1). The paper's own Monte Carlo
    # simulation instead draws normal k21, V1, alpha and beta; the vignette
    # reproduces that separately.
    etalvc ~ 0.14363 # Table 3 V1 SD 5.29 / mean 13.46 = CV 39.3%; log(0.393^2 + 1)
    etalkel ~ 0.27628 # Table 3 k10 SD 0.22 / mean 0.39 = CV 56.4%; log(0.564^2 + 1)
    etalk12 ~ 0.63984 # Table 3 k12 SD 0.71 / mean 0.75 = CV 94.7%; log(0.947^2 + 1)
    etalk21 ~ 0.077679 # Table 3 k21 SD 0.27 / mean 0.95 = CV 28.4%; log(0.284^2 + 1)

    # The source reports no residual error model (individual least-squares fits).
    propSd <- fixed(0); label("Proportional residual SD; not reported in the source (fraction)")
  })

  model({
    vc <- exp(lvc + etalvc)
    kcl <- exp(lkel + etalkel)
    kcp <- exp(lk12 + etalk12)
    kpc <- exp(lk21 + etalk21)

    # Non-CHDF clearance (Methods: CL_non-CHDF = k10 x V1) and the
    # intercompartmental flow and peripheral volume implied by k12 and k21.
    cl <- kcl * vc
    q <- kcp * vc
    vp <- q / kpc

    # CHDF clearance (Methods: CL_CHDF = (QF + QD) x SC; k13 = CL_CHDF / V1);
    # effluent flow converted from mL/h to L/h.
    cl_crrt <- RRT_CRRT_EFFLUENT_FLOW / 1000 * sieving

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    k13 <- cl_crrt / vc

    # Figure 1 / mass-balance equations for X1 and X2. X3 (the hemofilter
    # compartment) receives k13 x X1 but never returns drug to the body, so
    # plasma concentrations do not depend on it.
    d/dt(central) <- -(kel + k12 + k13) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
