Gong_2011_warfarin_s <- function() {
  description <- "S-warfarin PK/PD during warfarin initiation in adults (95% Caucasian, n = 167): a one-compartment first-order-absorption PK model for S-warfarin (ka and volume fixed from the literature, bioavailability complete) drives an indirect-response model in which S-warfarin inhibits the first-order loss of the international normalized ratio (INR) through a classical Imax / IC50 term. Individual S-warfarin clearance and the maximal inhibitory factor Imax were estimated by two-stage individual least-squares fitting, then each regressed on covariates: CL(S) on CYP2C9*2 / *3 genotype, kidney function and sex (Gong 2011 Table 1, square-root scale); Imax on VKORC1 -1639G>A and CYP4F2*3 genotype, warfarin indication, baseline PIVKA-II (vitamin K status) and body weight (Gong 2011 Table 2, square-root scale). The model is deterministic: no inter-individual or residual variability was reported for the integrated model, so covariates fully determine the predicted response. Dosing is expressed as the S-warfarin dose, i.e. half the racemic warfarin dose. R-warfarin is not described by this model."
  reference <- paste(
    "Gong IY, Schwarz UI, Crown N, Dresser GK, Lazo-Langner A, Zou G,",
    "Roden DM, Stein CM, Rodger M, Wells PS, Kim RB, Tirona RG.",
    "Clinical and genetic determinants of warfarin pharmacokinetics and",
    "pharmacodynamics during treatment initiation.",
    "PLoS One. 2011;6(11):e27808. doi:10.1371/journal.pone.0027808.",
    "PMID: 22114699. PMCID: PMC3218053.",
    "Structural PK/PD model from Methods (PK-PD modeling) and Eq 1 (indirect-response INR);",
    "fixed PK constants (ka, V, F) and PD constants (R, kout, IC50) from Methods;",
    "CL(S) covariate regression (square-root scale) from Table 1;",
    "Imax covariate regression (square-root scale) from Table 2;",
    "cohort demographics from Methods (Study subjects and design) and Results.",
    sep = " "
  )
  vignette <- "Gong_2011_warfarin"

  # `inr` is the international-normalized-ratio response state of the
  # indirect-response model (Gong 2011 Eq 1). It is a dimensionless clinical
  # ratio driven by turnover, not a drug compartment, so it has no canonical
  # equivalent in data-raw/registers/compartments/.
  paper_specific_compartments <- c("inr")

  # Gong 2011 reports S-warfarin concentrations in ug/mL, numerically identical
  # to the mg/L used here; IC50 of 1500 ng/mL is therefore 1.5 mg/L.
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")
  dosing <- c("depot", "central")

  compartmentData <- list(
    depot = list(analyte = "S-warfarin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "S-warfarin", units = "mg", specimen = "plasma", verified = TRUE),
    inr = list(
      analyte = "international normalized ratio (prothrombin-time ratio)",
      units = "(ratio)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at baseline",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Load-bearing in two places: it scales the fixed per-kilogram volume of distribution (V = 0.14 L/kg x WT) and it enters the Imax regression as a linear term on the square-root scale (Gong 2011 Table 2, +0.002 per kg). Cohort mean 84 kg (range 43-155).",
      source_name = "Weight (Kg)"
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Linear term on the square-root scale of the CL(S) regression (Gong 2011 Table 1, -0.357 for females): females had on average lower S-warfarin clearance than males.",
      source_name = "Gender (F)"
    ),
    CRCL = list(
      description = "CKD-EPI estimated glomerular filtration rate (BSA-normalized renal function)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      notes = paste(
        "Estimated with the CKD-EPI equation from LC-MS/MS plasma creatinine (Gong 2011 Methods). The CL(S) regression does not use the continuous value: it uses the National Kidney Foundation chronic-kidney-disease stage, coded 0-4 as >= 90 -> 0, 60-89 -> 1, 30-59 -> 2, 15-29 -> 3, < 15 -> 4 (Gong 2011 Table 1 footnote a). The model derives this category from CRCL in model(). The footnote writes the lowest two bins as '15-29, 3' and '<= 15, 4', which overlap at exactly 15; the model follows the standard KDIGO G4/G5 boundary and places 15 in category 3. Cohort mean eGFR 91 mL/min/1.73 m^2 (SD 23, range 22-140).",
        "Reference as the source reports it: eGFR category 0 (>= 90 mL/min/1.73 m^2) is the CL(S) reference."
      ),
      source_name = "eGFR"
    ),
    CYP2C9_S2_COUNT = list(
      description = "Count of CYP2C9*2 (rs1799853) reduced-function alleles per subject (0, 1 or 2)",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Per-allele linear term on the square-root scale of the CL(S) regression (Gong 2011 Table 1, -0.274 per allele); a reduced-function allele lowers S-warfarin clearance. Allelic frequency 11.1% in the cohort. Units: 0/1/2 alleles per subject.",
        "Reference as the source reports it: *1/*1 (count 0) is the reference."
      ),
      source_name = "CYP2C9 *2, per allele"
    ),
    CYP2C9_S3_COUNT = list(
      description = "Count of CYP2C9*3 (rs1057910) reduced-function alleles per subject (0, 1 or 2)",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Per-allele linear term on the square-root scale of the CL(S) regression (Gong 2011 Table 1, -0.812 per allele), the largest single clearance determinant. Allelic frequency 4.8%; no CYP2C9*3 homozygote was present in the cohort. Units: 0/1/2 alleles per subject.",
        "Reference as the source reports it: *1/*1 (count 0) is the reference."
      ),
      source_name = "CYP2C9 *3, per allele"
    ),
    VKORC1_1639G_COUNT = list(
      description = "Count of VKORC1 -1639G (rs9923231) alleles per subject (0, 1 or 2). The complementary -1639A count is 2 - VKORC1_1639G_COUNT.",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Gong 2011 Table 2 reports 'VKORC1, per allele' = +0.211 on the square-root scale of Imax, counting the -1639A allele (mean Imax A/A 3.7 > G/A 2.8 > G/G 2.2). The register canonical counts the -1639G allele, so the model uses the -1639A count = 2 - VKORC1_1639G_COUNT. The A allele lowers VKORC1 expression and raises PD sensitivity. -1639A allelic frequency 38.0% in the cohort. Units: 0/1/2 alleles per subject.",
        "Reference as the source reports it: The Imax regression counts the -1639A (variant) allele; -1639 G/G (A count 0, i.e. VKORC1_1639G_COUNT = 2) is the lowest-Imax genotype."
      ),
      source_name = "VKORC1 (-1639G>A, per A allele)"
    ),
    SNP_CYP4F2_RS2108622_T_COUNT = list(
      description = "Count of CYP4F2 c.1297C>T (rs2108622, p.V433M; the CYP4F2*3 allele) T alleles per subject (0, 1 or 2)",
      units = "(count)",
      type = "continuous",
      notes = paste(
        "Per-allele linear term on the square-root scale of Imax (Gong 2011 Table 2, -0.072 per allele). CYP4F2 is the hepatic vitamin-K1 oxidase; the *3 (433M) variant has reduced activity, raising hepatic vitamin K and lowering warfarin PD sensitivity. The paper reports the SNP as c.1297G>A in Methods and 1297C>T / 1297G>A in text; these are strand-opposite labels for rs2108622, whose variant allele is the CYP4F2*3 (T / p.433M) allele. Variant allelic frequency 31.7% in the cohort. Units: 0/1/2 alleles per subject.",
        "Reference as the source reports it: CYP4F2*1/*1 (T count 0, the C/C increased-sensitivity genotype) is the reference."
      ),
      source_name = "CYP4F2, per allele"
    ),
    PIVKA2_BASE = list(
      description = "Baseline (pre-treatment) plasma PIVKA-II concentration (proteins induced by vitamin K absence, factor II; des-carboxy prothrombin), a biomarker of hepatic vitamin K status and dietary vitamin K intake",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = "Measured before the first warfarin dose by ELISA (Diagnostica-Stago; Gong 2011 Methods). Linear term on the square-root scale of Imax (Gong 2011 Table 2, +0.017 per ng/mL): higher baseline PIVKA-II (lower vitamin K status) is associated with greater PD sensitivity. Cohort mean 7.1 ng/mL (SD 4.8, range 1.8-30.6), indicating most patients were vitamin-K replete. Distinct from the fully-carboxylated normal-prothrombin (NPT) biomarker used in other warfarin PD models.",
      source_name = "PIVKA-II (ng/mL)"
    ),
    DIS_VTE = list(
      description = "Venous-thromboembolism-treatment indication indicator, 1 = warfarin indicated for treatment of venous thromboembolism, 0 = other indication",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (reference is atrial fibrillation in the founding cohort; the 8 'other' patients also take 0)",
      notes = "Gong 2011 Table 2 'Indication (VTE)' = -0.281 on the square-root scale of Imax: PD sensitivity was lower (warfarin resistance higher) in VTE-treatment patients than in atrial-fibrillation patients, independent of genotype. Cohort: atrial fibrillation n = 61 (reference), VTE n = 98 (indicator = 1), other n = 8 (indicator = 0). Deliberately distinct from DIS_VTE_P, which flags a VTE-PREVENTION (post-orthopaedic-surgery thromboprophylaxis) cohort; DIS_VTE flags patients with an existing acute thrombus being treated. Using DIS_VTE_P would invert the clinical meaning.",
      source_name = "Indication (VTE)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 167L,
    n_studies = 1L,
    age_range = "19-88 years (mean 60)",
    age_median = "60 years (mean)",
    weight_range = "43-155 kg (mean 84)",
    weight_median = "84 kg (mean)",
    race_ethnicity = "95% Caucasian",
    disease_state = "Adults starting new warfarin therapy (target INR 2.0-3.0) for atrial fibrillation (n = 61), venous thromboembolism (n = 98) or other indications (n = 8); initiated with the pharmacogenetics-guided WRAPID dosing protocol.",
    renal_function = "eGFR (CKD-EPI) mean 91 mL/min/1.73 m^2 (SD 23, range 22-140)",
    dose_range = "Racemic warfarin pharmacogenetics-guided loading then maintenance dosing; mean maintenance dose 4.4 mg/day (VKORC1 A/A), 5.0 (G/A), 7.6 (G/G). Modelled dose input is S-warfarin = half the racemic dose.",
    regions = "Canada (London Health Sciences Centre and The Ottawa Hospital)",
    cyp2c9_freq = "CYP2C9*2 allelic frequency 11.1%; CYP2C9*3 4.8% (no *3 homozygote)",
    vkorc1_freq = "VKORC1 -1639G>A (rs9923231) A-allele frequency 38.0%",
    cyp4f2_freq = "CYP4F2 c.1297G>A (rs2108622) variant-allele frequency 31.7%",
    biomarkers = "Baseline PIVKA-II 7.1 ng/mL (SD 4.8, range 1.8-30.6). Estimated S-warfarin clearance mean 7.5 L/day (SD 3.4, range 0.8-20.8); estimated Imax mean 2.7 (SD 1.0, range 0.3-6.9).",
    comedications = "Amiodarone 2%, statin 45%, antiplatelet 55%, antibiotic 6%, antifungal 1%, NSAID 12%",
    notes = paste(
      "Individual S-warfarin clearance and Imax were obtained by two-stage individual",
      "least-squares fitting (Scientist, Micromath) of the first 9 days of S-warfarin",
      "concentrations and INR, then regressed on covariates by stepwise forward linear",
      "regression on a square-root-transformed scale with 1000-sample bootstrap validation.",
      "The clearance regression explained 36.5% and the Imax regression 41.0% of the",
      "respective parameter variability; the substantial unexplained variation means the",
      "model is intended for population-level comparisons of initiation protocols, not",
      "precise individual prediction (Gong 2011 Discussion). No inter-individual or residual",
      "error model was reported for the integrated PK-PD model, so it is encoded as",
      "deterministic (covariates fully determine CL(S) and Imax)."
    )
  )

  ini({
    # =====================================================================
    # PK: S-warfarin, one compartment with first-order absorption.
    # All PK structural constants are fixed from the literature
    # (Gong 2011 Methods, PK-PD modeling); only CL(S) varies, via the
    # Table 1 covariate regression below.
    # =====================================================================
    lfdepot <- fixed(log(1))     ; label("Oral bioavailability of S-warfarin (fraction)")                 # Gong 2011 Methods: "Bioavailability was assumed to be complete" (ref 32)
    lka     <- fixed(log(28.56)) ; label("Absorption rate constant (1/day)")                              # Gong 2011 Methods: "Parameter values for ka were fixed (28.56 day-1)" (ref 31)
    lvc     <- fixed(log(0.14))  ; label("Volume of distribution per kg body weight (L/kg)")              # Gong 2011 Methods: "a set volume of distribution (V; 0.14 L/kg) on a per patient basis" (ref 12)

    # CL(S) covariate regression on the SQUARE-ROOT scale (Gong 2011 Table 1):
    #   sqrt(CL) = 3.105 - 0.812*CYP2C9*3 - 0.278*eGFRcat - 0.357*female - 0.274*CYP2C9*2
    #   CL = sqrt(CL)^2    (L/day)
    cl_sqrt_int       <- fixed(3.105)  ; label("Intercept of the square-root-scale CL(S) regression on the L/day scale, reference male / *1/*1 / eGFR>=90 (unitless)")  # Gong 2011 Table 1 intercept (95% CI 2.966, 3.248)
    cov_cyp2c9s3_clsqrt <- fixed(-0.812) ; label("Effect of each CYP2C9*3 allele on square-root-scale CL(S) (unitless)")                 # Gong 2011 Table 1 (95% CI -1.093, -0.510)
    cov_crcl_clsqrt     <- fixed(-0.278) ; label("Effect of each CKD eGFR category step on square-root-scale CL(S) (unitless)")          # Gong 2011 Table 1 (95% CI -0.417, -0.145)
    cov_sexf_clsqrt     <- fixed(-0.357) ; label("Effect of female sex on square-root-scale CL(S) (unitless)")                           # Gong 2011 Table 1 (95% CI -0.511, -0.186)
    cov_cyp2c9s2_clsqrt <- fixed(-0.274) ; label("Effect of each CYP2C9*2 allele on square-root-scale CL(S) (unitless)")                 # Gong 2011 Table 1 (95% CI -0.427, -0.113)

    # =====================================================================
    # PD: indirect-response INR model (Gong 2011 Eq 1):
    #   dINR/dt = R - INR*kout*(1 - Imax*Cp/(IC50 + Cp))
    # R (zero-order input) and kout are both fixed at 1; IC50 is fixed.
    # Only Imax varies, via the Table 2 covariate regression below.
    # =====================================================================
    lkin  <- fixed(log(1))    ; label("Zero-order INR input rate R (1/day)")                         # Gong 2011 Methods: "Rmax and kout values ... were both fixed at 1"
    lkout <- fixed(log(1))    ; label("First-order INR loss rate constant kout (1/day)")             # Gong 2011 Methods: "Rmax and kout values ... were both fixed at 1"
    lic50 <- fixed(log(1.5))  ; label("S-warfarin concentration giving half-maximal inhibition, IC50 (mg/L)")  # Gong 2011 Methods: "IC50 for S-warfarin was fixed at 1500 ng/mL" (ref 35) = 1.5 mg/L

    # Imax covariate regression on the SQUARE-ROOT scale (Gong 2011 Table 2):
    #   sqrt(Imax) = 1.383 + 0.211*(-1639A count) - 0.281*VTE + 0.017*PIVKA-II
    #                - 0.072*CYP4F2*3 + 0.002*weight
    #   Imax = sqrt(Imax)^2    (unitless inhibitory factor; can exceed 1)
    imax_sqrt_int      <- fixed(1.383)  ; label("Intercept of the square-root-scale Imax regression (unitless)")          # Gong 2011 Table 2 intercept (95% CI 1.156, 1.570)
    cov_vkorc1a_imaxsqrt <- fixed(0.211)  ; label("Effect of each VKORC1 -1639A allele on square-root-scale Imax (unitless)")  # Gong 2011 Table 2 (95% CI 0.148, 0.267)
    cov_disvte_imaxsqrt  <- fixed(-0.281) ; label("Effect of VTE-treatment indication on square-root-scale Imax (unitless)")   # Gong 2011 Table 2 (95% CI -0.380, -0.190)
    cov_pivka_imaxsqrt   <- fixed(0.017)  ; label("Effect of baseline PIVKA-II per ng/mL on square-root-scale Imax (unitless)")  # Gong 2011 Table 2 (95% CI 0.005, 0.033)
    cov_cyp4f2_imaxsqrt  <- fixed(-0.072) ; label("Effect of each CYP4F2*3 allele on square-root-scale Imax (unitless)")       # Gong 2011 Table 2 (95% CI -0.133, -0.009)
    cov_wt_imaxsqrt      <- fixed(0.002)  ; label("Effect of body weight per kg on square-root-scale Imax (unitless)")         # Gong 2011 Table 2 (95% CI 0.000, 0.004)

    # =====================================================================
    # Residual error. Gong 2011 fitted individual parameters by two-stage
    # least squares and reported no inter-individual or residual error model
    # for the integrated PK-PD model, so both endpoints are deterministic
    # (fixed(0) proportional error).
    # =====================================================================
    propSd     <- fixed(0) ; label("Proportional residual error on S-warfarin concentration (fraction)")  # Not reported; deterministic two-stage fit (Gong 2011 Methods)
    propSd_INR <- fixed(0) ; label("Proportional residual error on INR (fraction)")                        # Not reported; deterministic two-stage fit (Gong 2011 Methods)
  })

  model({
    # -----------------------------------------------------------------
    # 1. Derived covariate terms
    # -----------------------------------------------------------------
    # CKD eGFR category 0-4 from CRCL (Gong 2011 Table 1 footnote a):
    #   >= 90 -> 0, 60-89 -> 1, 30-59 -> 2, 15-29 -> 3, < 15 -> 4.
    egfrCat <- (CRCL < 90) + (CRCL < 60) + (CRCL < 30) + (CRCL < 15)
    # VKORC1 -1639A (variant) allele count = 2 - G-allele count.
    vkorc1aCount <- 2 - VKORC1_1639G_COUNT

    # -----------------------------------------------------------------
    # 2. Individual parameters
    # -----------------------------------------------------------------
    ka <- exp(lka)
    # Volume is weight-proportional at the fixed 0.14 L/kg.
    vc <- exp(lvc) * WT
    # CL(S) from the square-root-scale regression (Gong 2011 Table 1).
    # Valid where the regression prediction is non-negative; squaring a
    # negative prediction (only an extreme multi-variant / severe-CKD /
    # female combination) would mis-sign CL, outside the fitted domain.
    clSqrt <- cl_sqrt_int +
      cov_cyp2c9s3_clsqrt * CYP2C9_S3_COUNT +
      cov_crcl_clsqrt * egfrCat +
      cov_sexf_clsqrt * SEXF +
      cov_cyp2c9s2_clsqrt * CYP2C9_S2_COUNT
    cl <- clSqrt^2

    # Imax from the square-root-scale regression (Gong 2011 Table 2).
    imaxSqrt <- imax_sqrt_int +
      cov_vkorc1a_imaxsqrt * vkorc1aCount +
      cov_disvte_imaxsqrt * DIS_VTE +
      cov_pivka_imaxsqrt * PIVKA2_BASE +
      cov_cyp4f2_imaxsqrt * SNP_CYP4F2_RS2108622_T_COUNT +
      cov_wt_imaxsqrt * WT
    imax <- imaxSqrt^2

    kin  <- exp(lkin)
    kout <- exp(lkout)
    ic50 <- exp(lic50)

    # -----------------------------------------------------------------
    # 3. Micro-constants
    # -----------------------------------------------------------------
    kel <- cl / vc

    # -----------------------------------------------------------------
    # 4. ODE system (Gong 2011 Eq 1)
    #
    # The S-warfarin concentration (central / vc) is written inline inside
    # d/dt(inr) rather than routed through a named intermediate: a named
    # state expression used inside d/dt() can silently evaluate to zero in
    # the nlmixr2 model-function form.
    # -----------------------------------------------------------------
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central
    d/dt(inr)     <-  kin - inr * kout * (1 - imax * (central / vc) / (ic50 + central / vc))

    # Baseline INR is the drug-free steady state R / kout (= 1 here).
    inr(0) <- kin / kout

    # -----------------------------------------------------------------
    # 5. Bioavailability
    # -----------------------------------------------------------------
    f(depot) <- exp(lfdepot)

    # -----------------------------------------------------------------
    # 6. Observations and error models
    # -----------------------------------------------------------------
    Cc <- central / vc
    INR <- inr

    Cc  ~ prop(propSd)
    INR ~ prop(propSd_INR)
  })
}
