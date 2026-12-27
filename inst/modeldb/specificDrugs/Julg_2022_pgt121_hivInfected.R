Julg_2022_pgt121_hivInfected <- function() {
  description <- paste(
    "Two-compartment population PK model for the HIV-1 V3-glycan broadly",
    "neutralizing IgG1 monoclonal antibody PGT121 administered by",
    "intravenous infusion (20 mg/kg with PGDM1400 and VRC07-523LS, or",
    "30 mg/kg with PGDM1400) in viremic adults living with HIV-1 not on",
    "antiretroviral therapy (Julg 2022, Supplemental Table 6). One of four",
    "independent analyte-by-HIV-status models from the phase 1 trial",
    "NCT03205917; sibling models are Julg_2022_pgdm1400_hivUninfected,",
    "Julg_2022_pgdm1400_hivInfected, and Julg_2022_vrc07523ls_hivInfected.",
    sep = " "
  )
  reference <- paste(
    "Julg B, Stephenson KE, Wagh K, Tan SC, Zash R, Walsh S, et al.",
    "Safety and antiviral activity of triple combination broadly neutralizing",
    "monoclonal antibody therapy against HIV-1: a phase 1 clinical trial.",
    "Nat Med. 2022;28(6):1288-1296. doi:10.1038/s41591-022-01815-1.",
    sep = " "
  )
  vignette <- "Julg_2022_pgdm1400_pgt121_vrc07523ls"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- "central"

  # Verified against Julg 2022 Methods (Determination of bNAb serum levels:
  # serum concentrations assayed by anti-idiotype BAMA in ug/mL) and IV dosing
  # in mg (20 or 30 mg/kg over ~60 min into central).
  compartmentData <- list(
    central     = list(analyte = "PGT121", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGT121", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species         = "human",
    n_subjects      = 5L,
    n_studies       = 1L,
    age_range       = "24-59 years (HIV-1-infected cohort; Table 1)",
    age_mean        = "38 years",
    bmi_eligibility = ">18 and <35 kg/m^2 (Methods, Study participants)",
    sex_female_pct  = 0,
    race_ethnicity  = c(White = 60, Black = 40),
    ethnicity_hispanic_pct = 40,
    cd4_baseline    = "Mean 505 cells/uL (range 392-575; relative 28.4%, range 21.8-36%)",
    hiv_rna_baseline = "Geometric mean 16,066 copies/mL (range 2,770-163,130; mean log10 4.2, range 3.44-5.21)",
    disease_state   = "Viremic adults living with HIV-1 not on antiretroviral therapy (ART) for >6 months",
    dose_range      = "Single 60-min IV infusion of 20 mg/kg PGT121 + PGDM1400 + VRC07-523LS (Group 3A, n = 4) or 30 mg/kg PGT121 + PGDM1400 (Group 3B, n = 1)",
    regions         = "United States (BIDMC Boston, MA; OIC Orlando, FL; HART Houston, TX; NCT03205917)",
    assay           = "Anti-idiotype-specific Binding Antibody Multiplex Assay (BAMA) in serum; LLoQ = 0.310 ug/mL (Group 3A) and 0.710 ug/mL (Group 3B)",
    notes           = "Baseline demographics from Julg 2022 Table 1 (HIV-1-infected column, n = 5; one Group 3A participant, 693-2290, was lost to follow-up on day 28 and excluded from virological analyses but contributed follow-up prior to discontinuation). PopPK parameter estimates from Supplemental Table 6 (Monolix 2019R1 SAEM). No popPK parameter table was published for PGT121 in HIV-uninfected participants (Group 2, n = 9), although Supplemental Table 7 summarizes their individual half-lives (median elimination t1/2 20.2 days vs 11.8 days in HIV-infected participants)."
  )

  ini({
    # Structural PK parameters - Julg 2022 Supplemental Table 6 (PGT121
    # HIV-infected two-compartment model, fitted in Monolix 2019R1 via SAEM).
    # Units (L/day for CL and Q, L for Vc and Vp) are confirmed by exact
    # analytical agreement with the published half-lives in Supplemental Table 7
    # (median distribution/elimination t1/2 = 1.6 / 11.8 days; typical-value
    # 1.65 / 12.71 days) and Figure 1c-d.
    lcl <- log(0.421); label("Clearance (L/day)")                       # Supplemental Table 6 (PGT121): CL = 0.421 (95% CI 0.341-0.501, RSE 9.706%)
    lvc <- log(2.581); label("Central volume of distribution (L)")      # Supplemental Table 6 (PGT121): Vc = 2.581 (95% CI 2.362-2.799, RSE 4.314%)
    lq  <- log(0.442); label("Inter-compartmental clearance (L/day)")   # Supplemental Table 6 (PGT121): Q = 0.442 (95% CI 0.284-0.6, RSE 18.235%)
    lvp <- log(3.146); label("Peripheral volume of distribution (L)")   # Supplemental Table 6 (PGT121): Vp = 3.146 (95% CI 2.379-3.914, RSE 12.448%)

    # Inter-individual variability - Julg 2022 Supplemental Table 6 (PGT121).
    # Monolix reports omega as log-scale SD; ini() takes omega^2. Random effects
    # were estimated on CL and Vc only (no random effects on Q or Vp, and no
    # off-diagonal correlations).
    etalcl ~ 0.206^2  # Supplemental Table 6 (PGT121): omega CL = 0.206 (95% CI 0.072-0.34, RSE 33.243%)
    etalvc ~ 0.208^2  # Supplemental Table 6 (PGT121): omega Vc = 0.208 (95% CI 0.033-0.384, RSE 42.934%)

    # Residual error - Julg 2022 Supplemental Table 6 (PGT121): proportional only.
    propSd <- 0.197; label("Proportional residual error (fraction)")    # Supplemental Table 6 (PGT121): sigma proportional = 0.197 (95% CI 0.16-0.234, RSE 9.685%)
  })

  model({
    # Individual PK parameters (log-normal IIV on CL and Vc per Monolix default).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq)
    vp <- exp(lvp)

    # Micro-constants (1/day).
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Standard linear two-compartment ODE system (IV infusion into central).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Serum concentration: amount in mg divided by vc in L gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
