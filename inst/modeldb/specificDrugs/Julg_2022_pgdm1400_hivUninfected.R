Julg_2022_pgdm1400_hivUninfected <- function() {
  description <- paste(
    "Two-compartment population PK model for the HIV-1 V2-apex broadly",
    "neutralizing IgG1 monoclonal antibody PGDM1400 administered by",
    "intravenous infusion (3, 10, or 30 mg/kg, alone or sequentially with",
    "PGT121) in HIV-uninfected adults (Julg 2022, Supplemental Table 5).",
    "One of four independent analyte-by-HIV-status models from the phase 1",
    "trial NCT03205917; sibling HIV-infected models are",
    "Julg_2022_pgdm1400_hivInfected, Julg_2022_pgt121_hivInfected, and",
    "Julg_2022_vrc07523ls_hivInfected.",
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
  # in mg (3, 10, or 30 mg/kg over ~60 min into central).
  compartmentData <- list(
    central     = list(analyte = "PGDM1400", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "PGDM1400", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list()

  population <- list(
    species        = "human",
    n_subjects     = 18L,
    n_studies      = 1L,
    age_range      = "20-49 years (active HIV-uninfected cohort; Table 1)",
    age_mean       = "27.1 years",
    bmi_eligibility = ">18 and <35 kg/m^2 (Methods, Study participants)",
    sex_female_pct = 44.4,
    race_ethnicity = c(
      White = 44.4,
      Black = 16.7,
      Asian = 27.8,
      White_Slavic = 5.6,
      Unknown = 5.6
    ),
    ethnicity_hispanic_pct = 11.1,
    disease_state  = "HIV-1-uninfected healthy adults at low risk for HIV infection",
    dose_range     = "Single 60-min IV infusion of 3, 10, or 30 mg/kg PGDM1400 alone (Group 1, n = 9 active) or sequentially with PGT121 at matching doses (Group 2, n = 9 active)",
    regions        = "United States (Beth Israel Deaconess Medical Center, Boston, MA; NCT03205917)",
    assay          = "Anti-idiotype-specific Binding Antibody Multiplex Assay (BAMA) in serum; LLoQ = 0.240 ug/mL for PGDM1400 in HIV-uninfected participants",
    notes          = "Baseline demographics from Julg 2022 Table 1 (active HIV-uninfected column, n = 18; 6 additional placebo recipients were excluded from PK modeling). PopPK parameter estimates from Supplemental Table 5 (Monolix 2019R1 SAEM). No covariates were included in the final popPK model; Group 1 vs Group 2 comparisons of empirical Bayes estimates are reported in Supplemental Table 8."
  )

  ini({
    # Structural PK parameters - Julg 2022 Supplemental Table 5 (PGDM1400
    # HIV-uninfected two-compartment model, fitted in Monolix 2019R1 via SAEM).
    # Supplemental Table 5 omits explicit unit labels; units (L/day for CL and
    # Q, L for Vc and Vp) are confirmed by exact analytical agreement with the
    # published distribution/elimination half-lives in Supplemental Table 7
    # (median 2.2 / 19.4 days; typical-value 2.57 / 18.04 days), Vz and AUC_ADJ
    # in Supplemental Table 8, and serum concentration profiles in Figure 1a-b.
    lcl <- log(0.191); label("Clearance (L/day)")                       # Supplemental Table 5: CL = 0.191 (95% CI 0.177-0.206, RSE 3.799%)
    lvc <- log(2.577); label("Central volume of distribution (L)")      # Supplemental Table 5: Vc = 2.577 (95% CI 2.232-2.922, RSE 6.826%)
    lq  <- log(0.243); label("Inter-compartmental clearance (L/day)")   # Supplemental Table 5: Q = 0.243 (95% CI 0.113-0.373, RSE 27.265%)
    lvp <- log(1.736); label("Peripheral volume of distribution (L)")   # Supplemental Table 5: Vp = 1.736 (95% CI 1.438-2.034, RSE 8.770%)

    # Inter-individual variability - Julg 2022 Supplemental Table 5.
    # Monolix reports omega as the log-scale standard deviation of log-normal
    # random effects, so ini() takes omega^2 for variances and rho * omega1 * omega2
    # for covariances. Two correlated 2x2 blocks: (CL, Vc) with rho = 0.781 and
    # (Q, Vp) with rho = 0.855.
    etalcl + etalvc ~ c(0.156^2,
                        0.781 * 0.156 * 0.282, 0.282^2)  # Supplemental Table 5: omega CL = 0.156 (RSE 17.054%), omega Vc = 0.282 (RSE 17.116%), rho Vc-CL = 0.781 (RSE 12.372%)
    etalq + etalvp  ~ c(1.072^2,
                        0.855 * 1.072 * 0.311, 0.311^2)  # Supplemental Table 5: omega Q = 1.072 (RSE 20.723%), omega Vp = 0.311 (RSE 24.822%), rho Vp-Q = 0.855 (RSE 11.638%)

    # Residual error - Julg 2022 Supplemental Table 5.
    # Monolix combined additive + proportional error model. The paper does not
    # specify Monolix combined1 (SD = a + b*f) vs combined2 (SD = sqrt(a^2 + (b*f)^2));
    # rxode2 default combined2 is used here per library precedent (see vignette
    # Assumptions and deviations).
    addSd  <- 0.227; label("Additive residual error (ug/mL)")           # Supplemental Table 5: sigma constant = 0.227 (95% CI 0.142-0.313, RSE 19.263%)
    propSd <- 0.114; label("Proportional residual error (fraction)")    # Supplemental Table 5: sigma proportional = 0.114 (95% CI 0.102-0.127, RSE 5.716%)
  })

  model({
    # Individual PK parameters (log-normal IIV per Monolix default).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc + etalvc)
    q  <- exp(lq  + etalq)
    vp <- exp(lvp + etalvp)

    # Micro-constants (1/day).
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Standard linear two-compartment ODE system (IV infusion into central).
    d/dt(central)     <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                  k12 * central - k21 * peripheral1

    # Serum concentration: amount in mg divided by vc in L gives mg/L = ug/mL.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
