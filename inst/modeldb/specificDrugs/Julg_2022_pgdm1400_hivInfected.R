Julg_2022_pgdm1400_hivInfected <- function() {
  description <- paste(
    "Two-compartment population PK model for the HIV-1 V2-apex broadly",
    "neutralizing IgG1 monoclonal antibody PGDM1400 administered by",
    "intravenous infusion (20 mg/kg with PGT121 and VRC07-523LS, or 30 mg/kg",
    "with PGT121) in viremic adults living with HIV-1 not on antiretroviral",
    "therapy (Julg 2022, Supplemental Table 6). One of four independent",
    "analyte-by-HIV-status models from the phase 1 trial NCT03205917; sibling",
    "models are Julg_2022_pgdm1400_hivUninfected,",
    "Julg_2022_pgt121_hivInfected, and Julg_2022_vrc07523ls_hivInfected.",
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
    central     = list(analyte = "PGDM1400", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGDM1400", units = "mg", specimen = "serum", verified = TRUE)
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
    dose_range      = "Single 60-min IV infusion of 20 mg/kg PGDM1400 + PGT121 + VRC07-523LS (Group 3A, n = 4) or 30 mg/kg PGDM1400 + PGT121 (Group 3B, n = 1)",
    regions         = "United States (BIDMC Boston, MA; OIC Orlando, FL; HART Houston, TX; NCT03205917)",
    assay           = "Anti-idiotype-specific Binding Antibody Multiplex Assay (BAMA) in serum; LLoQ = 0.107 ug/mL (Group 3A) and 0.270 ug/mL (Group 3B)",
    notes           = "Baseline demographics from Julg 2022 Table 1 (HIV-1-infected column, n = 5; one Group 3A participant, 693-2290, was lost to follow-up on day 28 and excluded from virological analyses but contributed follow-up prior to discontinuation). PopPK parameter estimates from Supplemental Table 6 (Monolix 2019R1 SAEM). No covariates were included; HIV-infected adults exhibited faster PGDM1400 clearance and shorter elimination half-life (median 11.0 days) than HIV-uninfected adults (median 19.4 days)."
  )

  ini({
    # Structural PK parameters - Julg 2022 Supplemental Table 6 (PGDM1400
    # HIV-infected two-compartment model, fitted in Monolix 2019R1 via SAEM).
    # Units (L/day for CL and Q, L for Vc and Vp) are confirmed by exact
    # analytical agreement with the published half-lives in Supplemental Table 7
    # (median distribution/elimination t1/2 = 3.1 / 11.0 days; typical-value
    # 3.10 / 11.67 days) and Figure 1c-d.
    lcl <- log(0.254); label("Clearance (L/day)")                       # Supplemental Table 6 (PGDM1400): CL = 0.254 (95% CI 0.207-0.3, RSE 9.370%)
    lvc <- log(2.054); label("Central volume of distribution (L)")      # Supplemental Table 6 (PGDM1400): Vc = 2.054 (95% CI 1.676-2.431, RSE 9.385%)
    lq  <- log(0.107); label("Inter-compartmental clearance (L/day)")   # Supplemental Table 6 (PGDM1400): Q = 0.107 (95% CI 0.053-0.161, RSE 25.692%)
    lvp <- log(0.995); label("Peripheral volume of distribution (L)")   # Supplemental Table 6 (PGDM1400): Vp = 0.995 (95% CI 0.835-1.155, RSE 8.195%)

    # Inter-individual variability - Julg 2022 Supplemental Table 6 (PGDM1400).
    # Monolix reports omega as log-scale SD; ini() takes omega^2. Random effects
    # were estimated on CL and Vc only (no random effects on Q or Vp, and no
    # off-diagonal correlations).
    etalcl ~ 0.204^2  # Supplemental Table 6 (PGDM1400): omega CL = 0.204 (95% CI 0.075-0.333, RSE 32.340%)
    etalvc ~ 0.201^2  # Supplemental Table 6 (PGDM1400): omega Vc = 0.201 (95% CI 0.07-0.333, RSE 33.290%)

    # Residual error - Julg 2022 Supplemental Table 6 (PGDM1400): proportional only.
    propSd <- 0.142; label("Proportional residual error (fraction)")    # Supplemental Table 6 (PGDM1400): sigma proportional = 0.142 (95% CI 0.116-0.168, RSE 9.258%)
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
