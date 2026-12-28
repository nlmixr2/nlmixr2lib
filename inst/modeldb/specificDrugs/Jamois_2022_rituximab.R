Jamois_2022_rituximab <- function() {
  description <- "Two-compartment population PK model with linear elimination for intravenous rituximab in pooled pediatric and adult patients with granulomatosis with polyangiitis (GPA) or microscopic polyangiitis (MPA) from the PePRS and RAVE trials (Jamois 2022). Body surface area scales CL and VC with exponent 0.952 and Q and VP with exponent 1.48 (reference 1.84 m^2); anti-drug antibody positivity increases CL by a factor of 1.38."
  reference <- "Jamois C, Gibiansky L, Chavanne C, Cheu M, Lehane PB, Pordeli P, Melega S, Gaudreault J. Rituximab pediatric drug development: Pharmacokinetic and pharmacodynamic modeling to inform regulatory approval for rituximab treatment in patients with granulomatosis with polyangiitis or microscopic polyangiitis. Clin Transl Sci. 2022;15(9):2172-2183. doi:10.1111/cts.13351"
  vignette <- "Jamois_2022_rituximab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("central")

  compartmentData <- list(
    central = list(analyte = "rituximab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "rituximab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Reference 1.84 m^2 (Table 1 pooled cohort median; Supplemental Figure S1 caption: CL_BSA = (BSA/1.84)^0.952). Power exponent 0.952 shared on CL and VC, and 1.48 shared on Q and VP (Supplemental Table S1). BSA computation formula is unspecified in the source.",
      source_name = "BSA"
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positivity indicator (1 = ADA-positive, 0 = ADA-negative)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ADA-negative)",
      notes = "Samples screened by validated ELISA and confirmed by immunodepletion (Methods). Multiplicative effect cov_ada_pos_cl^ADA_POS on CL with cov_ada_pos_cl = 1.38 (38% higher CL when ADA-positive; Supplemental Table S1). Set to 0 for ADA-negative bridging simulations as in Figures 1, 4, and S3.",
      source_name = "ADA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 122L,
    n_studies = 2L,
    n_observations = 691L,
    age_range = "6-92 years (median 50; PePRS pediatric 6-17 [median 14], RAVE adult 16-92 [median 55])",
    weight_range = "23.0-128.0 kg (median 73.9; PePRS 23.0-80.8 [median 50.9], RAVE 47.3-128.0 [median 80.5])",
    bsa_range = "0.9-2.5 m^2 (median 1.84; PePRS 0.9-1.9 [median 1.45], RAVE 1.4-2.5 [median 1.9])",
    sex_female_pct = 59,
    disease_state = "Granulomatosis with polyangiitis (GPA) or microscopic polyangiitis (MPA)",
    dose_range = "Induction: 375 mg/m^2 IV weekly for 4 weeks; maintenance simulations: 250 mg/m^2 (pediatric) or 500 mg (adult) IV twice 2 weeks apart then every 6 months",
    regions = "International (multicenter; PePRS enrolled across 6 countries)",
    studies = "RAVE (N = 97, including 3 patients aged 16-17 years; 487 serum concentrations) and PePRS (N = 25, aged 6-17 years; 204 serum concentrations)",
    baseline_b_cell_count = "Median 273 (range 10-2320) x 10^6 cells/L (PePRS median 603 [197-2170]; RAVE median 221 [10-2320])",
    lloq = "500 ng/mL (0.5 ug/mL)",
    notes = "Baseline demographics from Table 1; final PK parameter estimates from Supplemental Table S1. After adjusting for BSA, no PK difference remained between pediatric and adult patients."
  )

  ini({
    # Structural PK parameters (Supplemental Table S1). Paper reports mL and
    # mL/day; converted to L and L/day (divide by 1000) so mg / L = ug/mL.
    lcl <- log(0.258); label("Clearance at reference BSA 1.84 m^2 without ADA (L/day)") # Supplemental Table S1: CL = 258 mL/day (RSE 4.22%)
    lvc <- log(3.07); label("Central volume of distribution at reference BSA 1.84 m^2 (L)") # Supplemental Table S1: VC = 3070 mL (RSE 9.30%)
    lvp <- log(4.16); label("Peripheral volume of distribution at reference BSA 1.84 m^2 (L)") # Supplemental Table S1: VP = 4160 mL (RSE 3.59%)
    lq <- log(0.317); label("Intercompartmental clearance at reference BSA 1.84 m^2 (L/day)") # Supplemental Table S1: Q = 317 mL/day (RSE 4.85%)

    # Covariate effects (Supplemental Table S1; reference BSA 1.84 m^2 from
    # Supplemental Figure S1 caption and Table 1)
    cov_bsa_cl_vc <- 0.952; label("Power exponent of (BSA/1.84) on CL and VC (unitless)") # Supplemental Table S1: Effect of BSA on CL and VC = 0.952 (RSE 19.6%)
    cov_bsa_q_vp <- 1.48; label("Power exponent of (BSA/1.84) on Q and VP (unitless)") # Supplemental Table S1: Effect of BSA on Q and Vp = 1.48 (RSE 12.7%)
    cov_ada_pos_cl <- 1.38; label("Multiplicative factor on CL for ADA-positive status (unitless)") # Supplemental Table S1: Effect of ADAs on CL = 1.38 (RSE 9.9%)

    # Inter-individual variability (Supplemental Table S1; omega^2 = log(CV^2 + 1))
    etalcl ~ 0.11869 # Supplemental Table S1: CL CV% = 35.5% (RSE 15.4%); log(0.355^2 + 1)
    etalvc ~ 0.03961 # Supplemental Table S1: VC CV% = 20.1% (RSE 50.4%); log(0.201^2 + 1)
    etalvp ~ 0.05375 # Supplemental Table S1: VP CV% = 23.5% (RSE 18.6%); log(0.235^2 + 1)

    # Residual error (Supplemental Table S1)
    propSd <- 0.198; label("Proportional residual error (fraction)") # Supplemental Table S1: Error model = 19.8% (RSE 2.7%)
  })

  model({
    # Normalized body surface area (Supplemental Figure S1 caption)
    bsa_ratio <- BSA / 1.84

    # Individual PK parameters (Supplemental Table S1)
    cl <- exp(lcl + etalcl) * bsa_ratio^cov_bsa_cl_vc * cov_ada_pos_cl^ADA_POS
    vc <- exp(lvc + etalvc) * bsa_ratio^cov_bsa_cl_vc
    vp <- exp(lvp + etalvp) * bsa_ratio^cov_bsa_q_vp
    q <- exp(lq) * bsa_ratio^cov_bsa_q_vp

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear IV ODE system
    d/dt(central) <- -(kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Serum rituximab concentration (mg / L = ug/mL) and proportional error
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
