Julg_2022_vrc07523ls_hivInfected <- function() {
  description <- paste(
    "Two-compartment population PK model for the half-life-extended HIV-1",
    "CD4-binding-site broadly neutralizing IgG1 monoclonal antibody",
    "VRC07-523LS administered by intravenous infusion (20 mg/kg sequentially",
    "with PGDM1400 and PGT121) in viremic adults living with HIV-1 not on",
    "antiretroviral therapy (Julg 2022, Supplemental Table 6). One of four",
    "independent analyte-by-HIV-status models from the phase 1 trial",
    "NCT03205917; sibling models are Julg_2022_pgdm1400_hivUninfected,",
    "Julg_2022_pgdm1400_hivInfected, and Julg_2022_pgt121_hivInfected.",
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
  # in mg (20 mg/kg over ~60 min into central).
  compartmentData <- list(
    central     = list(analyte = "VRC07-523LS", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "VRC07-523LS", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species         = "human",
    n_subjects      = 4L,
    n_studies       = 1L,
    age_range       = "24-59 years (Group 3 overall, n = 5; Table 1)",
    age_mean        = "38 years (Group 3 overall)",
    bmi_eligibility = ">18 and <35 kg/m^2 (Methods, Study participants)",
    sex_female_pct  = 0,
    race_ethnicity  = c(White = 60, Black = 40),
    ethnicity_hispanic_pct = 40,
    cd4_baseline    = "Group 3A median 529 cells/uL (range 500-575, n = 4; Supplemental Table 4)",
    hiv_rna_baseline = "Group 3 overall geometric mean 16,066 copies/mL (range 2,770-163,130; Table 1)",
    disease_state   = "Viremic adults living with HIV-1 not on antiretroviral therapy (ART) for >6 months",
    dose_range      = "Single 60-min IV infusion of 20 mg/kg VRC07-523LS sequentially with PGDM1400 and PGT121 (Group 3A, n = 4)",
    regions         = "United States (BIDMC Boston, MA; OIC Orlando, FL; HART Houston, TX; NCT03205917)",
    assay           = "Anti-idiotype-specific Binding Antibody Multiplex Assay (BAMA) in serum; LLoQ = 0.088 ug/mL (Group 3A)",
    notes           = "Demographics reported pooled across Group 3 (n = 5, Table 1); VRC07-523LS was administered only to Group 3A (n = 4; one participant, 693-2290, was lost to follow-up on day 28 and excluded from virological analyses but contributed follow-up prior to discontinuation). PopPK parameter estimates from Supplemental Table 6 (Monolix 2019R1 SAEM). VRC07-523LS carries the FcRn-affinity-enhancing LS mutation, yielding a substantially longer elimination half-life (median 29.3 days) than PGDM1400 (11.0 days) and PGT121 (11.8 days) in HIV-infected participants."
  )

  ini({
    # Structural PK parameters - Julg 2022 Supplemental Table 6 (VRC07-523LS
    # HIV-infected two-compartment model, fitted in Monolix 2019R1 via SAEM).
    # Units (L/day for CL and Q, L for Vc and Vp) are confirmed by exact
    # analytical agreement with the published half-lives in Supplemental Table 7
    # (median distribution/elimination t1/2 = 1.9 / 29.3 days; typical-value
    # 1.92 / 30.60 days) and Figure 1c.
    lcl <- log(0.163); label("Clearance (L/day)")                       # Supplemental Table 6 (VRC07-523LS): CL = 0.163 (95% CI 0.126-0.199, RSE 11.419%)
    lvc <- log(2.040); label("Central volume of distribution (L)")      # Supplemental Table 6 (VRC07-523LS): Vc = 2.040 (95% CI 1.518-2.562, RSE 13.048%)
    lq  <- log(0.410); label("Inter-compartmental clearance (L/day)")   # Supplemental Table 6 (VRC07-523LS): Q = 0.410 (95% CI 0.277-0.544, RSE 16.610%)
    lvp <- log(4.012); label("Peripheral volume of distribution (L)")   # Supplemental Table 6 (VRC07-523LS): Vp = 4.012 (95% CI 3.549-4.476, RSE 5.897%)

    # Inter-individual variability - Julg 2022 Supplemental Table 6 (VRC07-523LS).
    # Monolix reports omega as log-scale SD; ini() takes omega^2. Random effects
    # were estimated on CL and Vc only (no random effects on Q or Vp, and no
    # off-diagonal correlations).
    etalcl ~ 0.213^2  # Supplemental Table 6 (VRC07-523LS): omega CL = 0.213 (95% CI 0.05-0.377, RSE 39.026%)
    etalvc ~ 0.238^2  # Supplemental Table 6 (VRC07-523LS): omega Vc = 0.238 (95% CI 0.049-0.428, RSE 40.600%)

    # Residual error - Julg 2022 Supplemental Table 6 (VRC07-523LS): proportional only.
    propSd <- 0.173; label("Proportional residual error (fraction)")    # Supplemental Table 6 (VRC07-523LS): sigma proportional = 0.173 (95% CI 0.138-0.208, RSE 10.410%)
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
