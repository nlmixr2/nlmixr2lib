Imperial_2022_linezolid_hemoglobin <- function() {
  description <- paste(
    "Sequential PK-toxicodynamic model of hemoglobin level during and after",
    "linezolid treatment of extensively drug-resistant tuberculosis in the",
    "Nix-TB trial (Imperial 2022). An indirect-response turnover model (zero-",
    "order synthesis kin = Hb0*kout inhibited by a sigmoidal Emax function of",
    "the embedded Imperial 2022 linezolid plasma concentration, first-order",
    "loss kout) is adjoined to a logistic-growth term that lets hemoglobin",
    "rise toward a treatment ceiling (TRT_cap) as the tuberculosis improves.",
    "Correlated inter-individual variability on Hb0, kout, the growth rate,",
    "the growth ceiling and the IC50. Pretreatment hemoglobin is 11% lower in",
    "women. The PK layer (modellib('Imperial_2022_linezolid')) is embedded",
    "with its parameters fixed, as in the paper's sequential fit.",
    sep = " "
  )
  reference <- paste(
    "Imperial MZ, Nedelman JR, Conradie F, Savic RM.",
    "Proposed Linezolid Dosing Strategies to Minimize Adverse Events for",
    "Treatment of Extensively Drug-Resistant Tuberculosis.",
    "Clin Infect Dis. 2022;74(10):1736-1747.",
    "doi:10.1093/cid/ciab699. PMID:34604901. PMCID:PMC9155613.",
    sep = " "
  )
  vignette <- "Imperial_2022_linezolid"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "g/dL (hemoglobin level in the hb compartment; Cc is linezolid plasma concentration in mg/L)"
  )

  compartmentData <- list(
    depot = list(analyte = "linezolid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "linezolid", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "linezolid", units = "mg", specimen = "tissue", verified = TRUE),
    hb = list(analyte = "hemoglobin", units = "g/dL", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Pretreatment hemoglobin is lower in women: Hb0_female =",
        "Hb0_male * (1 - theta_female) with theta_female = 0.11",
        "(Supp Table 5). Only retained covariate in the hemoglobin model."
      ),
      source_name = "SEX"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(description = "Age", units = "years", type = "continuous", notes = "Screened, not retained (Table 2)."),
    WT = list(description = "Body weight", units = "kg", type = "continuous", notes = "Screened, not retained."),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      notes = "Screened, not retained."
    ),
    STUDY_GSUS2004072 = list(
      description = "HIV-positive status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (HIV negative)",
      notes = "Screened, not retained."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 88L,
    n_studies = 1L,
    age_range = "18-60 years (Table 1)",
    weight_range = "29-112 kg (Table 1)",
    sex_female_pct = 48,
    disease_state = "Pulmonary XDR-TB or TI/NR MDR-TB; 42-54% living with HIV (Table 1).",
    dose_range = "Oral linezolid 1200 mg daily (600 mg twice daily or 1200 mg once daily) within the 6-month BPaL regimen, with recorded dose reductions/interruptions.",
    regions = "South Africa (Nix-TB trial, NCT02333799)",
    notes = paste(
      "1608 hemoglobin samples in the 88 model-development participants",
      "(1927 across all 104). Pretreatment hemoglobin median 12.1 g/dL rose",
      "to 13.5 g/dL by end of treatment. The logistic-growth ceiling was",
      "calibrated against independent OFLOTUB/REMox/RIFAQUIN hemoglobin data",
      "from linezolid-free TB patients, then all parameters re-estimated for",
      "Nix-TB. Sequential PK-toxicodynamic fit in NONMEM 7.4.1."
    )
  )

  ini({
    # ---- Embedded Imperial 2022 linezolid PK layer (fixed, sequential fit) ----
    lvmax <- fixed(log(126.4))
    label("Maximum rate of saturable linezolid elimination, Vmax = CLint * Km (mg/h)")
    # Supp Table 2 CLint 7.9 L/h * Km 16 mg/L = 126.4 mg/h (fixed from the PK model)
    lkm <- fixed(log(16))
    label("Michaelis-Menten constant Km (mg/L)")
    # Supp Table 2 Km = 16 mg/L
    lvc <- fixed(log(49))
    label("Apparent central volume of distribution Vc/F (L)")
    # Supp Table 2 Vc = 49 L
    lka <- fixed(log(1.1))
    label("First-order absorption rate constant ka (1/h)")
    # Supp Table 2 ka = 1.1 1/h
    lq <- fixed(log(0.8))
    label("Apparent intercompartmental clearance Q/F (L/h)")
    # Supp Table 2 Q = 0.8 L/h
    lvp <- fixed(log(14))
    label("Apparent peripheral volume of distribution Vp/F (L)")
    # Supp Table 2 Vp = 14 L
    etalvmax ~ fixed(0.031886)
    # Supp Table 2 IIV CLint 18% CV -> 0.031886 (fixed)
    etalvc ~ fixed(0.09749)
    # Supp Table 2 IIV Vc 32% CV -> 0.09749 (fixed)
    etalka ~ fixed(0.543777)
    # Supp Table 2 IIV ka 85% CV -> 0.543777 (fixed)

    # ---- Hemoglobin indirect-response + logistic-growth layer (Supp Tables 4-5) ----
    lrbase <- log(13)
    label("Pretreatment hemoglobin level in men, Hb0_male (g/dL)")
    # Supp Table 5 'Pretreatment hemoglobin level for males, Hb0,male' = 13 g/dL (RSE 2)
    cov_sexf_rbase <- 0.11
    label("Fractional decrease in pretreatment hemoglobin for women, theta_female (unitless)")
    # Supp Table 5 'Fractional decrease in pretreatment hemoglobin level for females, theta_FEMALE' = 0.11 (RSE 19)
    lkout <- log(1 / 3649)
    label("First-order hemoglobin elimination rate constant kout = 1/3649 (1/h)")
    # Supp Table 5 '1/rate of elimination of hemoglobin [1/kout]' = 3649 h (RSE 8) -> kout = 1/3649 /h
    lkgrow <- log(0.00069)
    label("Logistic-growth rate for treatment progression, TRT_rate (1/h)")
    # Supp Table 5 'Logistic growth rate for treatment progression, TRT_rate*1000' = 0.69 (RSE 13) -> TRT_rate = 0.69e-3 = 0.00069 /h
    lrmax_hb <- log(17)
    label("Logistic-growth hemoglobin ceiling for treatment progression, TRT_cap (g/dL)")
    # Supp Table 5 'Logistic growth capacity for treatment progression, TRT_cap' = 17 g/dL (RSE 4)
    lic50 <- log(6.9)
    label("Linezolid concentration for half-maximal inhibition of hemoglobin synthesis, IC50_Hb (mg/L)")
    # Supp Table 5 'IC50_Hb' = 6.9 mg/L (RSE 13)
    limax <- fixed(log(1))
    label("Maximum fractional inhibition of hemoglobin synthesis, Emax_Hb = 100% (unitless)")
    # Supp Table 5 'Emax_Hb' = 100% FIX -> fraction 1.0
    hill <- fixed(10)
    label("Hill coefficient of the hemoglobin exposure response, HILL_Hb (unitless)")
    # Supp Table 5 'HILL_Hb' = 10 FIX

    # Correlated random effects. IIV is reported on 1/kout; the eta here is on
    # kout = 1/(1/kout), so log(kout) = -log(1/kout) and every covariance that
    # involves kout flips sign relative to the Supp Table 5 'Correlations'
    # block (which is on 1/kout). Variances are unchanged by the sign flip.
    # The printed 'Correlations' formula omega_ab/(omega_a^2+omega_b^2) is not
    # a standard correlation and yields |r|>1 as written, so the values are
    # read as standard Pearson correlations (vignette Assumptions).
    etalkout + etalkgrow + etalrmax_hb + etalic50 ~ c(
      0.733137,
      0, 0.343306,
      0.088545, -0.088003, 0.060625,
      0.368673, 0, 0, 0.389403
    )
    # diagonals: Supp Table 5 IIV 1/kout 104% CV -> 0.733137; TRT_rate 64% -> 0.343306;
    #   TRT_cap 25% -> 0.060625; IC50_Hb 69% -> 0.389403.
    # off-diagonals (standard-correlation x SDs, kout sign flipped):
    #   TRT_rate&TRT_cap -0.61 -> -0.088003; TRT_cap&1/kout -0.42 -> +0.088545 on kout;
    #   1/kout&IC50 -0.69 -> +0.368673 on kout.
    etalrbase ~ 0.014297
    # Supp Table 5 IIV Hb0 12% CV -> log(1 + 0.12^2) = 0.014297 (uncorrelated)

    addSd <- 0.66
    label("Additive residual SD on hemoglobin level (g/dL)")
    # Supp Table 5 'Standard deviation of additive residual error, sigma' = 0.66 g/dL (RSE 5)
  })

  model({
    # ---- Embedded PK layer (Supp Table 1) ----
    vmax <- exp(lvmax + etalvmax)
    km <- exp(lkm)
    vc <- exp(lvc + etalvc)
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)

    cp <- central / vc
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * cp / (km + cp) + q / vp * peripheral1 - q / vc * central
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    Cc <- cp

    # ---- Hemoglobin layer (Supp Table 4) ----
    rbase <- exp(lrbase + etalrbase) * (1 - cov_sexf_rbase * SEXF)
    kout <- exp(lkout + etalkout)
    kgrow <- exp(lkgrow + etalkgrow)
    rmax_hb <- exp(lrmax_hb + etalrmax_hb)
    ic50 <- exp(lic50 + etalic50)
    imax <- exp(limax)

    # kin = Hb0 * kout (zero-order synthesis equal to the baseline turnover).
    kin <- rbase * kout
    # Sigmoidal inhibition of synthesis by plasma linezolid (Supp Table 4).
    e_hb <- imax * cp^hill / (ic50^hill + cp^hill)

    # dHb/dt = kin*(1 - E_Hb) - kout*Hb + TRT_rate*Hb*((TRT_cap - Hb)/TRT_cap)
    # (indirect response plus logistic growth toward the treatment ceiling).
    d/dt(hb) <- kin * (1 - e_hb) - kout * hb + kgrow * hb * ((rmax_hb - hb) / rmax_hb)
    hb(0) <- rbase

    hb ~ add(addSd)
  })
}
