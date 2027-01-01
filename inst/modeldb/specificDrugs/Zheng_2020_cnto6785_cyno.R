Zheng_2020_cnto6785_cyno <- function() {
  description <- "Preclinical (cynomolgus monkey). Two-compartment PK with quasi-equilibrium target-mediated drug disposition (QE-TMDD) model for CNTO 6785, a bivalent parental anti-IL-17A IgG1 antibody, and soluble IL-17A in healthy cynomolgus monkeys (Zheng 2020). Each CNTO 6785 molecule provides two independent IL-17A binding sites. Structural mean parameters only; final IIV and residual-error magnitudes were not reported."
  reference <- "Zheng S, Shen F, Jones B, Fink D, Geist B, Nnane I, Zhou Z, Hall J, Malaviya R, Ort T, Wang W. Characterization of concurrent target suppression by JNJ-61178104, a bispecific antibody against human tumor necrosis factor and interleukin-17A. mAbs. 2020;12(1):1770018. doi:10.1080/19420862.2020.1770018"
  vignette <- "Zheng_2020_jnj61178104"
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "ug/mL",
    Ctarget_total = "pg/mL",
    Ctarget_unbound = "pg/mL"
  )

  compartmentData <- list(
    central = list(
      analyte = "CNTO 6785 (total: free + IL-17A-bound)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "CNTO 6785",
      units = "mg/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    target_total = list(
      analyte = "IL-17A (total: free + CNTO 6785-bound)",
      units = "pmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 4L,
    n_studies = 1L,
    weight_range = "nominal 3.0 kg assumed for cyno (Materials and Methods)",
    disease_state = "Healthy biologics-naive cynomolgus monkeys",
    dose_range = "Single IV bolus 0.15 mg/kg (N = 4, main PK/TE study)",
    regions = "Charles River Labs, Reno, NV, USA",
    notes = "CNTO 6785 shares the anti-IL-17A Fab arm of JNJ-61178104 and was modeled as a bivalent antibody with two independent IL-17A binding sites per molecule (Materials and Methods 'PK/TE model'; Table 2). Baseline IL-17A was fixed at the observed mean free baseline in cynos (1.365 pg/mL = 0.039 pM, N = 10). Final IIV and residual-error magnitudes were not published."
  )

  ini({
    # ---- Structural PK parameters (Table 2, 'CNTO 6785 Cyno, estimated') ----
    lcl <- log(0.0072); label("Linear clearance CL (L/day/kg)") # Table 2: CL = 0.0072 L/day/kg (RSE 14%)
    lvc <- log(0.0405); label("Central volume of distribution V1 (L/kg)") # Table 2: V1 = 0.0405 L/kg (RSE 6%)
    lvp <- log(0.0302); label("Peripheral volume of distribution V2 (L/kg)") # Table 2: V2 = 0.0302 L/kg (RSE 5%)
    lq  <- log(0.023);  label("Inter-compartmental clearance Q (L/day/kg)") # Table 2: Q = 0.023 L/day/kg (RSE 9%)

    # ---- IL-17A QE-TMDD parameters (Table 2, 'CNTO 6785 Cyno, estimated') ----
    lkdeg <- log(100); label("Free IL-17A degradation rate constant kdeg (1/day)") # Table 2: kdeg = 100 1/day (RSE 31%)
    lrbase_target <- fixed(log(1.365 / 35)); label("Baseline free IL-17A concentration (pM)") # Table 2: 1.365 pg/mL (observed cyno mean; Supplement 1: 35 kDa dimer -> 0.039 pM)
    lkint <- log(0.504); label("CNTO 6785-IL-17A complex elimination rate constant kel_complex (1/day)") # Table 2: kel_complex = 0.504 1/day (RSE 39%)
    lkd <- log(38.9); label("Apparent in vivo equilibrium dissociation constant KD for IL-17A (pM)") # Table 2: KD = 38.9 pM (RSE 41%)

    # ---- Residual error (final magnitudes not reported in Table 2) ----
    propSd <- fixed(0); label("Proportional residual error, serum total CNTO 6785; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctarget_total <- fixed(0); label("Proportional residual error, serum total IL-17A; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctarget_unbound <- fixed(0); label("Proportional residual error, serum free IL-17A; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
  })

  model({
    # Molecular weights from Supplement 1: 150 kDa mAb, 35 kDa IL-17A dimer
    pmol_per_mg_mab <- 1e9 / 150000
    mw_il17a_kda <- 35
    valency <- 2 # Materials and Methods 'PK/TE model': bivalent CNTO 6785 has 2 independent IL-17A binding sites

    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q  <- exp(lq)

    kdeg <- exp(lkdeg)
    rbase_target <- exp(lrbase_target)
    kint <- exp(lkint)
    kd <- exp(lkd)
    ksyn <- rbase_target * kdeg

    target_total(0) <- rbase_target

    # Total mAb concentration (pM) and total binding-site concentration (pM)
    Cc_total_pM <- central * pmol_per_mg_mab / vc
    c_sites_total_pM <- valency * Cc_total_pM

    # Quasi-equilibrium free binding-site and complex concentrations (cancellation-safe quadratic)
    a_il17a <- c_sites_total_pM - target_total - kd
    sq_il17a <- sqrt(a_il17a * a_il17a + 4 * kd * c_sites_total_pM)
    if (a_il17a >= 0) {
      c_sites_unbound <- 0.5 * (a_il17a + sq_il17a)
    } else {
      c_sites_unbound <- 2 * kd * c_sites_total_pM / (sq_il17a - a_il17a)
    }
    rc <- target_total * c_sites_unbound / (kd + c_sites_unbound)
    target_unbound <- target_total * kd / (kd + c_sites_unbound)

    # ODEs (Supplement 1 $DES structure, scaled to mg/kg for central and peripheral1)
    d/dt(central) <- -(cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1 -
      kint * rc * vc / (valency * pmol_per_mg_mab)
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    d/dt(target_total) <- ksyn - kdeg * target_total - (kint - kdeg) * rc

    # Observations: total mAb (ug/mL and nM), total and free IL-17A (pg/mL and nM)
    Cc <- central / vc
    Cc_nM <- Cc_total_pM / 1000
    Ctarget_total <- target_total * mw_il17a_kda
    Ctarget_total_nM <- target_total / 1000
    Ctarget_unbound <- target_unbound * mw_il17a_kda
    Ctarget_unbound_nM <- target_unbound / 1000

    Cc ~ prop(propSd)
    Ctarget_total ~ prop(propSd_Ctarget_total)
    Ctarget_unbound ~ prop(propSd_Ctarget_unbound)
  })
}
