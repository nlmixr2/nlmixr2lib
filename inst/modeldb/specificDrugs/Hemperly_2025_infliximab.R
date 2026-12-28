Hemperly_2025_infliximab <- function() {
  description <- "Two-compartment population PK model of intravenous infliximab during induction therapy in children and young adults with inflammatory bowel disease (Crohn's disease, ulcerative colitis, IBD-unclassified), with fixed allometric body-weight scaling (exponent 0.75 on CL and Q, 1 on Vc and Vp) and power effects of baseline serum albumin on CL, Vc and Vp (Hemperly 2025). IIV on CL and Vc; proportional residual error."
  reference <- paste(
    "Hemperly A, Yang J, Ta A, Vande Casteele N.",
    "Pharmacokinetics and Exposure-Response During Infliximab Induction Therapy",
    "in Pediatric IBD Using Point-of-Care Assay.",
    "J Clin Med. 2025;14(22):7968. doi:10.3390/jcm14227968.",
    sep = " "
  )
  vignette <- "Hemperly_2025_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  # Hemperly 2025 Section 3.4: "A two-compartment model was used as the
  # structural model"; Section 2.3.1: serum infliximab by RIDASCREEN ELISA.
  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at infliximab start (baseline)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric power scaling normalised to 51.2 kg (the cohort median, Table 1): exponent 0.75 on CL and Q, 1 on Vc and Vp (Table 3 footnote equations). The exponents carry no estimate or standard error in Table 3 and Methods 2.4 says structural parameters 'were scaled by size prior to covariate assessments', so they are fixed. Baseline covariate per Methods 2.4.",
      source_name = "WT"
    ),
    ALB = list(
      description = "Serum albumin at infliximab start (baseline)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL, Vc and Vp normalised to 4.2 g/dL (Table 3 footnote equations): exponents -1.73 (CL), -0.906 (Vc), -1.86 (Vp). Hemperly 2025 calibrated on US-convention g/dL: Figure 3 axes are labelled g/dL with values 2-5, and the Table 1 median of 4 (IQR 3.05-4.6) is in g/dL although the row label says g/L. The canonical column is SI g/L, so model() converts with alb_gdL <- ALB * 0.1; the 4.2 g/dL reference is 42 g/L. Baseline covariate per Methods 2.4.",
      source_name = "Albumin"
    )
  )

  # Methods 2.4 lists the baseline covariates screened; only WT and ALB were
  # retained (Section 3.5). No point estimates are reported for the rest.
  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Female sex indicator",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 13/30 (43%) female per Table 1."
    ),
    AGE = list(
      description = "Age at infliximab start",
      units = "years",
      type = "continuous",
      notes = "Screened; not retained. Median 15 years (range 8-17) per Table 1."
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened; not retained. Table 1 reports BMI as a z-score, median 0.1 (range -3.2 to 1.8)."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Screened; not retained. Table 1 median 1 (IQR 0.25-4.35), printed as mg/L."
    ),
    CONMED_IMMUNOMOD = list(
      description = "Concomitant immunomodulator (methotrexate or thiopurine)",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 13/30 (43%) at baseline (9 methotrexate, 4 6-MP or azathioprine) per Table 1."
    ),
    CONMED_STEROID = list(
      description = "Concomitant systemic corticosteroid use",
      units = "(binary)",
      type = "binary",
      notes = "Screened; not retained. 12/30 (40%) at baseline per Table 1."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30L,
    n_studies = 1L,
    age_range = "8-17 years at infliximab start (median 15); eligibility 6 to <21 years",
    weight_range = "24.9-92.8 kg (median 51.2)",
    sex_female_pct = 43.3,
    race_ethnicity = "White 67%, Asian 13%, Native Hawaiian or Other Pacific Islander 3%, Other 17%; Hispanic or Latino 33%",
    disease_state = "Active, endoscopically confirmed inflammatory bowel disease starting infliximab, anti-TNF naive: Crohn's disease 17 (57%), ulcerative colitis 7 (23%), IBD-unclassified 6 (20%); 17 (57%) hospitalised at infliximab start. Median baseline albumin 4 g/dL (IQR 3.05-4.6).",
    dose_range = "IV infliximab induction per physician judgement (doses not tabulated); 4 patients (13%) received an accelerated regimen. No patient had detectable antibodies to infliximab during induction.",
    regions = "Single centre, University of California San Diego (Rady Children's), USA; enrolment December 2018 to December 2020.",
    sampling = "Pre-infusion troughs at every induction infusion, peaks about 1 h after the end of the first and second infusions, and intermediate samples in hospitalised patients; serum infliximab by RIDASCREEN ELISA (limit of detection 27.3 ng/mL).",
    notes = "Hemperly 2025 Table 1 (n = 30 completers of 31 enrolled). Reference subject for the typical values: WT = 51.2 kg, albumin = 4.2 g/dL (42 g/L). NONMEM 7.3."
  )

  ini({
    # Typical values at WT = 51.2 kg and albumin = 4.2 g/dL (Table 3 and its
    # footnote equations). The footnote prints the Vc equation as
    # '2.47 x (WT/51.2) x (Albumin/4.2)^-0.906', which disagrees with
    # Theta1 = 3.43 in the same table, the abstract, Section 3.4 and the
    # Discussion. 3.43 is used: it reproduces the reported median terminal
    # half-life (15 days) and the Figure 3B empirical-Bayes Vc values; see the
    # vignette.
    lvc <- log(3.43); label("Central volume of distribution at 51.2 kg and albumin 4.2 g/dL (L)") # Table 3 Theta1 (VC) = 3.43 L (SE 0.224); abstract; Section 3.4
    lcl <- log(0.252); label("Clearance at 51.2 kg and albumin 4.2 g/dL (L/day)") # Table 3 Theta2 (CL) = 0.252 L/day (SE 0.0244)
    lvp <- log(2.11); label("Peripheral volume of distribution at 51.2 kg and albumin 4.2 g/dL (L)") # Table 3 Theta3 (VP) = 2.11 L (SE 0.403)
    lq <- log(1.41); label("Intercompartmental clearance at 51.2 kg (L/day)") # Table 3 Theta4 (Q) = 1.41 L/day (SE 0.438)

    # Fixed allometric exponents (Table 3 footnote equations; no estimate or
    # SE reported, and Methods 2.4 scales by size before covariate search).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Table 3 footnote: CL ... (WT/51.2)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc (unitless)") # Table 3 footnote: VC ... (WT/51.2)
    cov_wt_vp <- fixed(1); label("Allometric exponent of body weight on Vp (unitless)") # Table 3 footnote: Vp ... (WT/51.2)
    cov_wt_q <- fixed(0.75); label("Allometric exponent of body weight on Q (unitless)") # Table 3 footnote: Q ... (WT/51.2)^0.75

    # Albumin power exponents on the g/dL scale, normalised to 4.2 g/dL.
    cov_alb_cl <- -1.73; label("Power exponent of serum albumin on CL, albumin/4.2 g/dL (unitless)") # Table 3 Theta5 = -1.73 (SE 0.31); footnote CL equation
    cov_alb_vp <- -1.86; label("Power exponent of serum albumin on Vp, albumin/4.2 g/dL (unitless)") # Table 3 Theta6 = -1.86 (SE 0.27); footnote Vp equation
    cov_alb_vc <- -0.906; label("Power exponent of serum albumin on Vc, albumin/4.2 g/dL (unitless)") # Table 3 Theta7 = -0.906 (SE 0.27); footnote VC equation

    # IIV: exponential-normal (Methods 2.4), reported as %CV; converted with
    # omega^2 = log(1 + CV^2).
    etalcl ~ 0.18742 # Table 3 IIV on CL = 45.4% -> log(1 + 0.454^2)
    etalvc ~ 0.04560 # Table 3 IIV on VC = 21.6% -> log(1 + 0.216^2)

    propSd <- 0.269; label("Proportional residual error (fraction)") # Table 3 Error, Proportional = 26.9% (SE 3.3%)
  })
  model({
    # Canonical ALB is SI g/L; the exponents were calibrated on g/dL.
    alb_gdL <- ALB * 0.1 # SI g/L -> US-convention g/dL (reference 4.2 g/dL = 42 g/L)

    # Table 3 footnote equations
    cl <- exp(lcl + etalcl) * (WT / 51.2)^cov_wt_cl * (alb_gdL / 4.2)^cov_alb_cl
    vc <- exp(lvc + etalvc) * (WT / 51.2)^cov_wt_vc * (alb_gdL / 4.2)^cov_alb_vc
    vp <- exp(lvp) * (WT / 51.2)^cov_wt_vp * (alb_gdL / 4.2)^cov_alb_vp
    q <- exp(lq) * (WT / 51.2)^cov_wt_q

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
