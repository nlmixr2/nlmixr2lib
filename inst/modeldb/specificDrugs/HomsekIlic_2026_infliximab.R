HomsekIlic_2026_infliximab <- function() {
  description <- paste(
    "Two-compartment population PK model of intravenous infliximab in adults",
    "with inflammatory bowel disease (Crohn's disease or ulcerative colitis)",
    "from sparse real-world therapeutic-drug-monitoring trough concentrations",
    "at a single Serbian centre. Fitted in NONMEM with informative",
    "normal-inverse-Wishart priors (NWPRI) from the Aubourg 2015 model on",
    "Vc, Q, Vp and the Vc variance; clearance and its variability were",
    "estimated from the data. No covariates in the final model; IIV on CL",
    "and Vc; proportional residual error."
  )
  reference <- paste(
    "Homsek Ilic A, Jovanovic M, Markovic S, Vezmar Kovacevic S,",
    "Knezevic Ivanovski T, Svorcan P, Savic R, Vucicevic K.",
    "Connecting the Dots Between Pharmacokinetics, Inflammatory Biomarkers,",
    "and Mucosal Healing in Patients on Infliximab with Inflammatory Bowel",
    "Disease. Pharmaceutics. 2026;18(9):1146.",
    "doi:10.3390/pharmaceutics18091146.",
    "Final estimates from Table 1; model structure from the NONMEM control",
    "stream in Supplementary File S1.",
    sep = " "
  )
  vignette <- "HomsekIlic_2026_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list()

  covariatesDataExcluded <- list(
    PLT = list(
      description = "Platelet count",
      units = "10^9 cells/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Retained on CL by the stepwise covariate search but dropped from",
        "the final model: effect on typical CL below 15% (7.7-13.7%) and a",
        "0.5% reduction in IIV on CL (Section 3.1). No coefficient printed."
      ),
      source_name = "PLT"
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Retained on CL by the stepwise covariate search but dropped from",
        "the final model: clinically meaningful only in about 3% of patients",
        "with extreme values (Section 3.1). No coefficient printed."
      ),
      source_name = "CRP"
    )
  )

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = FALSE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = FALSE)
  )

  population <- list(
    species = "human",
    n_subjects = 298L,
    n_studies = 1L,
    n_observations = 1482L,
    age_range = "Adults (> 18 years at check-ups); median 37 years (IQR 27-45)",
    weight_range = "Median 75 kg (IQR 64-82)",
    sex_female_pct = 44.3,
    race_ethnicity = "Not reported (single centre in Belgrade, Serbia)",
    disease_state = "Inflammatory bowel disease: Crohn's disease or ulcerative colitis on infliximab",
    dose_range = paste(
      "5-10 mg/kg as a 2-hour IV infusion, rounded to the nearest 100 mg",
      "(median 400 mg, IQR 300-500); induction at weeks 0, 2 and 6 (or",
      "accelerated), then every 4, 6 or 8 weeks"
    ),
    regions = "Serbia",
    notes = paste(
      "Retrospective real-world TDM data, February 2023 - January 2025,",
      "University Medical Centre Zvezdara (Supplementary Table S1).",
      "Trough-only sampling (median time since last dose 39 days, IQR 28-56);",
      "1236 of 1482 concentrations (83.4%) were TDM samples; 84 (5.34%)",
      "below the LLOQ of 0.5 ug/mL handled with M3. Anti-drug antibodies",
      "present in 57 samples (3.85%); concomitant immunomodulators in 58.4%",
      "of records; previous biologic in 24.5% of patients."
    )
  )

  ini({
    lcl <- log(0.422); label("Clearance (L/day)") # Table 1 CL = 0.422 L/day (RSE 1.9%); estimated from the data, no prior
    lvc <- log(2.86); label("Central volume of distribution (L)") # Table 1 Vc = 2.86 L (RSE 3.4%); NWPRI prior mean 2.6 L (File S1 $THETAP)
    lq <- log(1.92); label("Intercompartmental clearance (L/day)") # Table 1 Q = 1.92 L/day (RSE 3.3%); NWPRI prior mean 1.992 L/day
    lvp <- log(4.58); label("Peripheral volume of distribution (L)") # Table 1 Vp = 4.58 L (RSE 1%); NWPRI prior mean 4.5 L

    # Table 1 prints IIV as an approximate CV (footnote '*'), i.e.
    # sqrt(omega); omega = CV^2. File S1 $OMEGA IIV Q and IIV V2 are 0 FIX,
    # so Q and Vp carry no eta.
    etalcl ~ 0.055225 # Table 1 IIVCL 23.5% approximate CV (RSE 1.7%), shrinkage 4%; 0.235^2
    etalvc ~ 0.075076 # Table 1 IIVVc 27.4% approximate CV (RSE 4.2%), shrinkage 69%; 0.274^2

    propSd <- 0.593; label("Proportional residual error (fraction)") # Table 1 proportional residual error 0.593 (RSE 2.6%); File S1 THETA(5) is the SD with $SIGMA 1 FIX; additive THETA(6) = 0 FIX
  })
  model({
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc

    Cc ~ prop(propSd)
  })
}
