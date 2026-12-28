Mulders_2026_infliximab <- function() {
  description <- "Two-compartment population PK model of intravenous infliximab during induction (weeks 0-14) in adults with Crohn's disease with or without perianal fistulizing disease, with weight, serum albumin, anti-drug antibody and progressive perianal fistula effects on clearance (Mulders 2026, ATLANTIC)"
  reference <- "Mulders LGM, Anjie SI, Chevallot-Beroux M, Loeff F, Wildenberg ME, Mathot RAA, D'Haens GRAM, Gecse KB. Perianal fistulizing Crohn's disease increases infliximab clearance and causes low infliximab exposure (ATLANTIC). J Crohns Colitis. 2026;20(10):jjag151. doi:10.1093/ecco-jcc/jjag151"
  vignette <- "Mulders_2026_infliximab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "infliximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "infliximab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight (time-varying)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (estimated exponent 0.465), Vc (0.385), Vp (1.08) and Q (1.26) with reference 70 kg (Mulders 2026 Table 2 and its footnote equations). The Vc, Vp and Q exponents were fixed to Hanzel 2021 (Table 2 '#'). Time-dependent per Supplementary Table S1.",
      source_name = "weight"
    ),
    ALB = list(
      description = "Serum albumin (time-varying)",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on CL with reference 44 g/L (Mulders 2026 Table 2 footnote equation). Time-dependent per Supplementary Table S1.",
      source_name = "albumin"
    ),
    ADA_POS = list(
      description = "Anti-drug (anti-infliximab) antibody presence (time-varying)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA absent)",
      notes = "Multiplicative effect on CL as 4.19^ADA_POS (+319%) per Mulders 2026 Table 2 footnote. ADAs were measured with a drug-sensitive radioimmunoassay only when the infliximab trough was below 1.0 ug/mL; positivity was time-dependent (Supplementary Table S1).",
      source_name = "anti-drug antibodies"
    ),
    DIS_PERIANAL_FISTULA_SEV = list(
      description = "Severe, progressive perianal fistulizing Crohn's disease (TOpClass 2c-i, 2c-ii or 4)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no perianal fistula, or TOpClass 1, 2a or 2b)",
      notes = "Multiplicative effect on CL as 1.23^DIS_PERIANAL_FISTULA_SEV (+23%) per Mulders 2026 Table 2 ('Fistula disease activity on CL') and its footnote ('fistula disease activity equals 1 if severe'). Time-fixed per subject (Supplementary Table S1). Luminal-only Crohn's disease patients and PFCD patients with TOpClass 1-2b both have 0.",
      source_name = "fistula disease activity"
    )
  )

  population <- list(
    n_subjects = 148L,
    n_studies = 1L,
    age_range = "16 years and older; median 31 [IQR 22-46] years (PFCD) and 34 [IQR 25-49] years (LCD)",
    weight_range = "median 69 [IQR 60-78] kg (PFCD) and 72 [IQR 63-81] kg (LCD); the Results cite a 44-125 kg range for the weight effect",
    sex_female_pct = 57.4,
    race_ethnicity = "Not reported.",
    disease_state = "Crohn's disease starting intravenous infliximab: 62 with perianal fistulizing Crohn's disease (PFCD; TOpClass 1/2a 25%, 2b 48%, 2c-i/2c-ii/4 27%) and 86 with luminal Crohn's disease only (LCD).",
    dose_range = "5 mg/kg IV at weeks 0, 2 and 6, then every 8 weeks; 2% (PFCD) and 1% (LCD) received 10 mg/kg intensified induction, 21% and 15% an extra infusion at week 10.",
    regions = "Single centre, Amsterdam UMC, The Netherlands (ATLANTIC, NL-OMON50413).",
    albumin = "Baseline serum albumin median 41 [IQR 38-44] g/L in both groups.",
    immunomodulators = "Concomitant immunomodulator or methotrexate 66% (PFCD) and 83% (LCD).",
    notes = "Baseline demographics from Mulders 2026 Table 1 (85/148 female). The covariate model was fitted to 398 induction-phase samples (387 troughs + 11 intermediate levels, weeks 0-14), 45 (11%) below the 0.03 ug/mL LLOQ handled with the M3 method. Typical patient: 70 kg, albumin 44 g/L, ADA absent, no progressive perianal disease."
  )

  ini({
    # Structural parameters for the reference patient (70 kg, albumin 44 g/L,
    # ADA absent, no progressive perianal disease), Mulders 2026 Table 2
    # 'Estimate (%RSE)' column. Table 2 labels the volumes 'L/day'; they are L.
    lcl <- log(0.324); label("Clearance for the reference patient (L/day)") # Table 2: CL 0.324 L/day (RSE 5%)
    lvc <- log(4.35); label("Central volume of distribution for the reference patient (L)") # Table 2: Vc 4.35 (RSE 10%); footnote equation prints 4.44
    lvp <- log(1.63); label("Peripheral volume of distribution for the reference patient (L)") # Table 2: Vp 1.63 (RSE 13%); footnote equation prints 1.62
    lq <- log(0.140); label("Intercompartmental clearance for the reference patient (L/day)") # Table 2: Q 0.140 L/day (RSE 31%); footnote equation prints 0.147

    # Covariate effects on CL (Table 2, 'Covariate effects')
    cov_wt_cl <- 0.465; label("Power exponent of body weight on CL, WT/70 (unitless)") # Table 2: 0.465 (RSE 32%)
    cov_alb_cl <- -0.931; label("Power exponent of serum albumin on CL, ALB/44 (unitless)") # Table 2: -0.931 (RSE 19%)
    cov_ada_cl <- 4.19; label("Multiplicative factor on CL when anti-drug antibodies are present (unitless)") # Table 2: 4.19 (RSE 11%)
    cov_dis_perianal_fistula_sev_cl <- 1.23; label("Multiplicative factor on CL for progressive perianal fistulizing disease, TOpClass >= 2c-i (unitless)") # Table 2: 1.23 (RSE 7%)

    # Weight exponents on Vc, Vp, Q fixed to Hanzel 2021 (Table 2 '#' footnote)
    cov_wt_vc <- fixed(0.385); label("Power exponent of body weight on Vc, WT/70 (unitless)") # Table 2: 0.385 # (fixed, Hanzel 2021)
    cov_wt_vp <- fixed(1.08); label("Power exponent of body weight on Vp, WT/70 (unitless)") # Table 2: 1.08 # (fixed, Hanzel 2021)
    cov_wt_q <- fixed(1.26); label("Power exponent of body weight on Q, WT/70 (unitless)") # Table 2: 1.26 # (fixed, Hanzel 2021)

    # IIV on CL only (Methods 2.4); Table 2 'IIV on CL (%)' = 28.0 (CV%),
    # omega^2 = log(1 + 0.28^2) = 0.075478
    etalcl ~ 0.075478 # Table 2: IIV on CL 28.0% (RSE 7%, shrinkage 6%)

    # Combined additive + proportional residual error (Methods 2.4; Table 2)
    addSd <- 0.603; label("Additive residual error (mg/L)") # Table 2: additive error 0.603 mg/L (RSE 29%)
    propSd <- 0.295; label("Proportional residual error (fraction)") # Table 2: proportional error 0.295 (RSE 3%)
  })
  model({
    # Mulders 2026 Table 2 footnote equations:
    #   CL = 0.324 * (albumin/44)^-0.931 * (weight/70)^0.465 * 4.19^ADA * 1.23^fistula
    #   Vc = Vc_typ * (weight/70)^0.385; Vp = Vp_typ * (weight/70)^1.08; Q = Q_typ * (weight/70)^1.26
    cl <- exp(lcl + etalcl) *
      (ALB / 44)^cov_alb_cl *
      (WT / 70)^cov_wt_cl *
      cov_ada_cl^ADA_POS *
      cov_dis_perianal_fistula_sev_cl^DIS_PERIANAL_FISTULA_SEV
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp
    q <- exp(lq) * (WT / 70)^cov_wt_q

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> mg/L (= ug/mL)
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
