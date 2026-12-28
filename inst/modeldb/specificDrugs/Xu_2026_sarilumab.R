Xu_2026_sarilumab <- function() {
  description <- "Two-compartment population PK model for subcutaneous sarilumab fitted to pooled data from children with polyarticular-course juvenile idiopathic arthritis (pcJIA) and adults with rheumatoid arthritis (Xu 2026), with first-order absorption and parallel linear plus Michaelis-Menten (target-mediated) elimination from the central compartment; body weight on Vm, Vc/F and CL0/F and creatinine clearance on Vm."
  reference <- "Xu C, Zhang M, Liu Y, Baret-Cormel L, De Benedetti F, Abdallah H, Kanamaluru V, Meng Z. Modeling, Simulation, and Extrapolation to Optimize Pediatric Development Plan: Sarilumab Polyarticular-Course Juvenile Arthritis Application. J Pharmacokinet Pharmacodyn. 2026. doi:10.1007/s10928-026-10024-z"
  vignette <- "Xu_2026_sarilumab_pcjia"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effects on Vm (exponent 0.617), Vc/F (0.672) and CL0/F (0.975) per Xu 2026 Table 1. The paper does not print the reference weight; 70 kg is used (see the vignette's Assumptions and deviations). The adult predecessor model (Xu 2019) centred on 71 kg, the adult-RA median.",
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on Vm (exponent 0.284) per Xu 2026 Table 1. The paper labels CLCR 'mL/min' (Table S5) and does not state the estimating equation or the reference value. Taken as the BSA-normalized creatinine clearance of the Xu 2019 predecessor model (1.73 * CrCl / BSA, reference 100), because the pcJIA cohort (mean weight 31.7 kg) has a mean CLCR of 106, a value only a BSA-normalized measure reaches in children of that size. Reference 100 mL/min/1.73 m^2 (pooled median 101).",
      source_name = "CLCR"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened in the forward-selection covariate search (Methods) but not retained (Results: 'age, gender, albumin, BLCRP, ADA status, and population (pcJIA vs. adult RA) showed no statistically significant effect')."
    ),
    SEXF = list(
      description = "Biological sex indicator, 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained (Results)."
    ),
    ALB = list(
      description = "Serum albumin",
      units = "g/L",
      type = "continuous",
      notes = "Screened but not retained (Results)."
    ),
    CRP = list(
      description = "Baseline C-reactive protein",
      units = "mg/L",
      type = "continuous",
      notes = "Screened as BLCRP but not retained (Results)."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity",
      units = "(binary)",
      type = "binary",
      notes = "Screened but not retained (Results)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "sarilumab", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "sarilumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "sarilumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 209L,
    n_observations = 2181L,
    n_studies = 4L,
    age_range = "2-87 years (pcJIA 2-17 years; adult RA 27-87 years)",
    age_median = "48 years (pcJIA 8.5 years; adult RA 53 years)",
    weight_range = "11.5-177 kg (pcJIA 11.5-59.0 kg; adult RA 37.3-177 kg)",
    weight_median = "67.6 kg (pcJIA 29.1 kg; adult RA 72.8 kg)",
    sex_female_pct = 79.4,
    race_ethnicity = c(Caucasian = 72.7, Black = 8.1, Asian = 11.0, Other = 8.1),
    disease_state = "Polyarticular-course juvenile idiopathic arthritis (42 children, phase 2 dose-finding portion of NCT02776735) pooled with adult rheumatoid arthritis (167 adults from NCT01328522, NCT01850680 and NCT02057250).",
    dose_range = "pcJIA: 2 or 2.5 mg/kg SC Q2W, 3 or 4 mg/kg SC Q2W, 2 or 2.5 mg/kg SC QW (the lower dose in the 30-60 kg group, the higher in the 10-<30 kg group) for 12 weeks; adults: repeated SC sarilumab.",
    regions = "Multinational.",
    notes = "Demographics from Xu 2026 Supplemental Tables S5 (continuous) and S6 (categorical). CLCR mean 107 (pooled median 101, range 42.3-309); ADA-positive 17.7%. NONMEM 7.3."
  )

  ini({
    # Xu 2026 Table 1 final pooled pcJIA + adult RA PopPK estimates. Reference
    # covariate values (not printed in the paper): WT 70 kg, CRCL 100.
    lvmax <- log(5.63)
    label("Maximum Michaelis-Menten elimination rate Vm (mg/day)") # Table 1, theta1 (Vm, mg/day) = 5.63
    lkm <- log(0.694)
    label("Michaelis-Menten constant Km (mg/L)") # Table 1, theta2 (Km, mg/L) = 0.694
    lvc <- log(1.54)
    label("Apparent central volume Vc/F (L)") # Table 1, theta3 (Vc/F, L) = 1.54
    lcl <- log(0.218)
    label("Apparent linear clearance CL0/F (L/day)") # Table 1, theta4 (CLO/F, L/day) = 0.218
    lka <- log(0.117)
    label("Absorption rate constant Ka (1/day)") # Table 1, theta5 (Ka, day-1) = 0.117
    lq <- log(0.148)
    label("Apparent intercompartmental clearance Q/F (L/day)") # Table 1, theta6 (Q/F, L/day) = 0.148
    lvp <- log(12.7)
    label("Apparent peripheral volume Vp/F (L)") # Table 1, theta7 (Vp/F, L) = 12.7

    cov_wt_vmax <- 0.617
    label("Power exponent of WT/70 on Vm (unitless)") # Table 1, theta9 (WT effect on Vm) = 0.617
    cov_wt_vc <- 0.672
    label("Power exponent of WT/70 on Vc/F (unitless)") # Table 1, theta10 (WT effect on Vc) = 0.672
    cov_wt_cl <- 0.975
    label("Power exponent of WT/70 on CL0/F (unitless)") # Table 1, theta11 (WT effect on CL0/F) = 0.975
    cov_crcl_vmax <- 0.284
    label("Power exponent of CRCL/100 on Vm (unitless)") # Table 1, theta12 (CLCR effect on Vm) = 0.284

    # IIV reported as CV%; omega^2 = log(1 + CV^2).
    # Vm 39.7% -> 0.14634; CL0/F 73.2% -> 0.42908; Vc/F 29.9% -> 0.08561; Ka 36.6% -> 0.12582.
    # Vm-CL0/F block reported as a correlation of -0.195 (Table 1 footnote e).
    etalvmax + etalcl ~ c(
      log(1 + 0.397^2),
      -0.195 * sqrt(log(1 + 0.397^2) * log(1 + 0.732^2)),
      log(1 + 0.732^2)
    ) # Table 1, IIV Vm 39.7% and CL0/F 73.2% CV, Block Vm-CL0/F correlation -0.195
    etalvc ~ log(1 + 0.299^2) # Table 1, IIV Vc/F 29.9% CV (shrinkage 49.4%)
    etalka ~ log(1 + 0.366^2) # Table 1, IIV Ka 36.6% CV

    # Additive residual error on log-transformed concentrations (Methods), sigma^2 = 0.460.
    expSd <- sqrt(0.460)
    label("Additive residual SD on log-transformed sarilumab concentration (unitless)") # Table 1, residual variability sigma2 = 0.460
  })
  model({
    vmax <- exp(lvmax + etalvmax) * (WT / 70)^cov_wt_vmax * (CRCL / 100)^cov_crcl_vmax
    km <- exp(lkm)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    ka <- exp(lka + etalka)
    q <- exp(lq)
    vp <- exp(lvp)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc ~ lnorm(expSd)
  })
}
