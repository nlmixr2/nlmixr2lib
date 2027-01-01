Knuijver_2024_ibogaine <- function() {
  description <- paste(
    "Integrated parent-metabolite population PK model of oral ibogaine,",
    "noribogaine and noribogaine glucuronide, with a direct-effect Emax",
    "model of the Fridericia-corrected QT interval driven by the plasma",
    "ibogaine concentration, in adults with opioid use disorder given a",
    "single 10 mg/kg dose of ibogaine hydrochloride (Knuijver 2024).",
    "Ibogaine: first-order absorption, two-compartment disposition, cleared",
    "entirely by conversion to noribogaine with a clearance linear in the",
    "CYP2D6 activity score; noribogaine and its glucuronide: one",
    "compartment each, formed sequentially with complete conversion",
    "assumed. Allometric scaling to 70 kg (fixed exponents 0.75 / 1 /",
    "-0.25). All amounts and concentrations are molar.",
    sep = " "
  )
  reference <- paste(
    "Knuijver T, ter Heine R, Schellekens AFA, Heydari P, Lucas L, Westra S,",
    "Belgers M, van Oosteren T, Verkes RJ, Kramers C (2024). The",
    "pharmacokinetics and pharmacodynamics of ibogaine in opioid use",
    "disorder patients. Journal of Psychopharmacology 38(5):481-488.",
    "doi:10.1177/02698811241237873. Parameter estimates from Supplemental",
    "Material Tables S2 (PK) and S3 (PK-QTc).",
    sep = " "
  )
  vignette <- "Knuijver_2024_ibogaine"
  units <- list(
    time = "h",
    dosing = "umol",
    concentration = "umol/L"
  )

  compartmentData <- list(
    depot = list(analyte = "ibogaine", units = "umol", specimen = "administration site", verified = TRUE),
    central = list(analyte = "ibogaine", units = "umol", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ibogaine", units = "umol", specimen = "tissue", verified = TRUE),
    central_noribogaine = list(analyte = "noribogaine", units = "umol", specimen = "plasma", verified = TRUE),
    central_noribogaineg = list(
      analyte = "noribogaine glucuronide",
      units = "umol",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "All PK parameters allometrically scaled to 70 kg with fixed",
        "exponents 0.75 (clearances and Q), 1 (volumes) and -0.25 (ka)",
        "(Supplemental Material, 'Structural pharmacokinetic model'). Body",
        "weight is not tabulated in the paper; the dose (10 mg/kg) also",
        "depends on it."
      ),
      source_name = "total body weight"
    ),
    CYP2D6 = list(
      description = "CYP2D6 activity score (Gaedigk 2008 genotype-derived sum)",
      units = "(score)",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Observed range 0-3. Sum of per-allele Gaedigk 2008 values (0 = no function, 0.5 =",
        "reduced function, e.g. *41; 1 = normal function), with a",
        "duplication counted per copy (3 x *1 = 3); Supplemental Table S1.",
        "Not the CPIC score (no 0.25 for *10). Enters linearly and without",
        "centring: CL_ibo = 0.824 + 30.7 * AS (L/h at 70 kg)."
      ),
      source_name = "AS"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 14L,
    n_studies = 1L,
    age_range = "median 48 years (IQR 44-51) (Table 1)",
    weight_range = "not reported",
    sex_female_pct = 14.3,
    race_ethnicity = "not reported",
    disease_state = paste(
      "Opioid use disorder on methadone (12) or buprenorphine (2) maintenance,",
      "converted to oral morphine (median 124 mg/24 h, range 60-240) before",
      "dosing; last morphine dose 4.5 h before ibogaine (Table 1; Methods)."
    ),
    dose_range = paste(
      "Single oral dose of 10 mg/kg ibogaine hydrochloride in yoghurt,",
      "after 20 mg metoclopramide"
    ),
    regions = "Netherlands (Nijmegen)",
    cyp2d6 = paste(
      "Activity scores 0 (n = 1), 0.5 (1), 1 (6), 1.5 (3), 2 (2), 3 (1)",
      "(Supplemental Table S1)"
    ),
    notes = paste(
      "PK sampled pre-dose and at 1-12 h hourly and 24 h post-dose; 386 QTc",
      "(Fridericia) measurements, every 30 min for 12 h. EudraCT",
      "2014-000354-11."
    )
  )

  ini({
    # Allometric exponents, fixed a priori (Supplemental Material,
    # 'Structural pharmacokinetic model': 'exponents of 0.75, 1 and -0.25
    # for flow, volume and rate parameters').
    cov_wt_cl <- fixed(0.75)
    label("Allometric exponent on clearances and Q (unitless)")
    cov_wt_vc <- fixed(1)
    label("Allometric exponent on volumes (unitless)")
    cov_wt_ka <- fixed(-0.25)
    label("Allometric exponent on ka (unitless)")

    # Ibogaine. Table S2 'Fixed effects', 70 kg typical values.
    lka <- log(5.29)
    label("Ibogaine absorption rate constant (1/h)") # Table S2 ka = 5.29 1/h (RSE 19%)
    lcl <- log(0.824)
    label("Ibogaine-to-noribogaine clearance at CYP2D6 activity score 0 (L/h)") # Table S2 CL_ibobase = 0.824 L/h (RSE 17%)
    cov_cyp2d6_cl <- 30.7
    label("Additive increase in ibogaine-to-noribogaine clearance per CYP2D6 activity-score unit (L/h)") # Table S2 theta_AS = 30.7 L/h per AS (RSE 12%)
    lvc <- log(343)
    label("Ibogaine central volume (L)") # Table S2 V2 = 343 L (RSE 13%)
    lvp <- log(1230)
    label("Ibogaine peripheral volume (L)") # Table S2 V3 = 1230 L (RSE 14%)
    lq <- log(47.8)
    label("Ibogaine intercompartmental clearance (L/h)") # Table S2 Q = 47.8 L/h (RSE 7%)

    # Noribogaine. Table S2.
    lcl_noribogaine <- log(32.2)
    label("Noribogaine-to-glucuronide clearance (L/h)") # Table S2 CL_noribo = 32.2 L/h (RSE 18%)
    lvc_noribogaine <- log(416)
    label("Noribogaine volume (L)") # Table S2 V4 = 416 L (RSE 7%)

    # Noribogaine glucuronide. Table S2.
    lcl_noribogaineg <- log(1640)
    label("Noribogaine glucuronide clearance (L/h)") # Table S2 CL_noribogluc = 1640 L/h (RSE 22%)
    lvc_noribogaineg <- log(2230)
    label("Noribogaine glucuronide volume (L)") # Table S2 V5 = 2230 L (RSE 23%)

    # QTc Emax model. Table S3 'Fixed effects'.
    lrbase <- log(398)
    label("Baseline QTcF without ibogaine (ms)") # Table S3 QTC_base = 398 ms (RSE 2.2%)
    emax <- 67.9
    label("Maximum ibogaine-related QTcF prolongation (ms)") # Table S3 Emax = 67.9 ms (RSE 10.9%)
    lec50 <- log(0.195)
    label("Ibogaine concentration giving half-maximal QTcF prolongation (umol/L)") # Table S3 EC50 = 0.195 uM (RSE 64.1%)

    # IIV: log-normal (Supplemental 'Statistical model'); CV% converted
    # with omega^2 = log(1 + CV^2).
    etalcl ~ 0.11308 # Table S2 IIV CL_ibo 34.6% (RSE 46%)
    etalvc ~ 0.18665 # Table S2 IIV V2 45.3% (RSE 47%)
    etalcl_noribogaine ~ 0.32169 # Table S2 IIV CL_noribo 61.6% (RSE 42%)
    etalcl_noribogaineg ~ 0.4588 # Table S2 IIV CL_noribogluc 76.3% (RSE 40%)
    etalvc_noribogaineg ~ 0.50936 # Table S2 IIV V5 81.5% (RSE 42%)
    etalrbase ~ 0.0028051 # Table S3 IIV QTC_base 5.3% (RSE 46.8%)
    etalec50 ~ 1.52 # Table S3 IIV EC50 189% (RSE 59.6%)

    # Residual error. Table S2 'Proportional residual variability'; Table S3.
    propSd <- 0.339
    label("Proportional residual error, ibogaine (fraction)") # Table S2 Ibogaine 33.9% (RSE 17%)
    propSd_noribogaine <- 0.122
    label("Proportional residual error, noribogaine (fraction)") # Table S2 Noribogaine 12.2% (RSE 18%)
    propSd_noribogaineg <- 0.151
    label("Proportional residual error, noribogaine glucuronide (fraction)") # Table S2 Noribogaineglucuronide 15.1% (RSE 13%)
    addSd_QTc <- 25.6
    label("Additive residual error, QTcF (ms)") # Table S3 'Additive error (ms)' = 25.6 (RSE 7.3%)
  })

  model({
    # Supplemental Material, 'Pharmacokinetic covariate model':
    # CL_ibo = CL_ibobase + AS * theta_AS, then allometric scaling.
    cl <- (exp(lcl) + cov_cyp2d6_cl * CYP2D6) * (WT / 70)^cov_wt_cl * exp(etalcl)
    ka <- exp(lka) * (WT / 70)^cov_wt_ka
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl

    cl_noribogaine <- exp(lcl_noribogaine + etalcl_noribogaine) * (WT / 70)^cov_wt_cl
    vc_noribogaine <- exp(lvc_noribogaine) * (WT / 70)^cov_wt_vc
    cl_noribogaineg <- exp(lcl_noribogaineg + etalcl_noribogaineg) * (WT / 70)^cov_wt_cl
    vc_noribogaineg <- exp(lvc_noribogaineg + etalvc_noribogaineg) * (WT / 70)^cov_wt_vc

    # Rate constants, Supplemental Figure S1 (k12 = ka, k24 = CL_ibo/V2,
    # k23 = Q/V2, k32 = Q/V3, k45 = CL_noribo/V4, k50 = CL_noribogluc/V5).
    # Complete conversion ibogaine -> noribogaine -> glucuronide on a molar
    # basis, so each clearance is also the formation clearance of the next
    # species.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_noribogaine <- cl_noribogaine / vc_noribogaine
    kel_noribogaineg <- cl_noribogaineg / vc_noribogaineg

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_noribogaine) <- kel * central - kel_noribogaine * central_noribogaine
    d/dt(central_noribogaineg) <- kel_noribogaine * central_noribogaine - kel_noribogaineg * central_noribogaineg

    Cc <- central / vc
    Cc_noribogaine <- central_noribogaine / vc_noribogaine
    Cc_noribogaineg <- central_noribogaineg / vc_noribogaineg

    # Direct-effect Emax on QTcF (Supplemental 'Pharmacokinetic-QTc
    # modelling results'; Table S3 has no Hill coefficient).
    rbase <- exp(lrbase + etalrbase)
    ec50 <- exp(lec50 + etalec50)
    QTc <- rbase + emax * Cc / (ec50 + Cc)

    Cc ~ prop(propSd)
    Cc_noribogaine ~ prop(propSd_noribogaine)
    Cc_noribogaineg ~ prop(propSd_noribogaineg)
    QTc ~ add(addSd_QTc)
  })
}
