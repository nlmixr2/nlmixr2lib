Zheng_2020_golimumab_cyno <- function() {
  description <- "Preclinical (cynomolgus monkey). Two-compartment PK with quasi-equilibrium target-mediated drug disposition (QE-TMDD) model for golimumab (CNTO 148), a bivalent parental anti-TNF-alpha IgG1 antibody, and soluble TNF-alpha in healthy cynomolgus monkeys (Zheng 2020). Each golimumab molecule provides two independent TNF-alpha binding sites. Structural mean parameters only; final IIV and residual-error magnitudes were not reported."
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
      analyte = "golimumab (total: free + TNF-alpha-bound)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "golimumab",
      units = "mg/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    target_total = list(
      analyte = "TNF-alpha (total: free + golimumab-bound)",
      units = "pmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 22L,
    n_studies = 2L,
    weight_range = "nominal 3.0 kg assumed for cyno (Materials and Methods)",
    disease_state = "Healthy biologics-naive cynomolgus monkeys",
    dose_range = "Single IV bolus 0.15 or 0.5 mg/kg (N = 4/group, main PK/TE study); 14 weekly IV doses of 50 mg/kg alone (N = 10) or with CNTO 6785 50 mg/kg (N = 4) in 3-month GLP toxicology studies",
    regions = "Charles River Labs, Reno, NV, USA",
    notes = "Golimumab (CNTO 148) shares the anti-TNF-alpha Fab arm of JNJ-61178104 and was modeled as a bivalent antibody with two independent TNF-alpha binding sites per molecule (Materials and Methods 'PK/TE model'; Table 2). Final IIV and residual-error magnitudes were not published."
  )

  ini({
    # ---- Structural PK parameters (Table 2, 'Golimumab Cyno, estimated') ----
    lcl <- log(0.0131); label("Linear clearance CL (L/day/kg)") # Table 2: CL = 0.0131 L/day/kg (RSE 10%)
    lvc <- log(0.0588); label("Central volume of distribution V1 (L/kg)") # Table 2: V1 = 0.0588 L/kg (RSE 4%)
    lvp <- log(0.0342); label("Peripheral volume of distribution V2 (L/kg)") # Table 2: V2 = 0.0342 L/kg (RSE 9%)
    lq  <- log(0.0353); label("Inter-compartmental clearance Q (L/day/kg)") # Table 2: Q = 0.0353 L/day/kg (RSE 11%)

    # ---- TNF-alpha QE-TMDD parameters (Table 2, 'Golimumab Cyno, estimated'; Results 'TMDD model for TNF') ----
    lkdeg <- fixed(log(596)); label("Free TNF-alpha degradation rate constant kdeg (1/day)") # Table 2: kdeg = 596 1/day (derived from ksyn/baseline = 365/0.612)
    lrbase_target <- fixed(log(0.612 / 51)); label("Baseline free TNF-alpha concentration (pM)") # Table 2: 0.612 pg/mL (Results: 0.012 pM; trimeric TNF-alpha MW = 51 kDa)
    lkint <- fixed(log(0.365)); label("Golimumab-TNF-alpha complex elimination rate constant kel_complex (1/day)") # Table 2: kel_complex = 0.365 1/day (derived from 365/1000)
    lkd <- log(65.7); label("Apparent in vivo equilibrium dissociation constant KD for TNF-alpha (pM)") # Table 2: KD = 65.7 pM (RSE 10%)

    # ---- Residual error (final magnitudes not reported in Table 2) ----
    propSd <- fixed(0); label("Proportional residual error, serum total golimumab; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctarget_total <- fixed(0); label("Proportional residual error, serum total TNF-alpha; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
  })

  model({
    # Molecular weights: 150 kDa mAb (Supplement 1), 51 kDa TNF-alpha trimer (Results: 0.612 pg/mL = 0.012 pM)
    pmol_per_mg_mab <- 1e9 / 150000
    mw_tnf_kda <- 51
    valency <- 2 # Materials and Methods 'PK/TE model': bivalent golimumab has 2 independent TNF-alpha binding sites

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
    a_tnf <- c_sites_total_pM - target_total - kd
    sq_tnf <- sqrt(a_tnf * a_tnf + 4 * kd * c_sites_total_pM)
    if (a_tnf >= 0) {
      c_sites_unbound <- 0.5 * (a_tnf + sq_tnf)
    } else {
      c_sites_unbound <- 2 * kd * c_sites_total_pM / (sq_tnf - a_tnf)
    }
    rc <- target_total * c_sites_unbound / (kd + c_sites_unbound)
    target_unbound <- target_total * kd / (kd + c_sites_unbound)

    # ODEs (Supplement 1 $DES structure, scaled to mg/kg for central and peripheral1)
    d/dt(central) <- -(cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1 -
      kint * rc * vc / (valency * pmol_per_mg_mab)
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    d/dt(target_total) <- ksyn - kdeg * target_total - (kint - kdeg) * rc

    # Observations: total mAb (ug/mL and nM), total and free TNF-alpha (pg/mL and nM)
    Cc <- central / vc
    Cc_nM <- Cc_total_pM / 1000
    Ctarget_total <- target_total * mw_tnf_kda
    Ctarget_total_nM <- target_total / 1000
    Ctarget_unbound <- target_unbound * mw_tnf_kda
    Ctarget_unbound_nM <- target_unbound / 1000

    Cc ~ prop(propSd)
    Ctarget_total ~ prop(propSd_Ctarget_total)
  })
}
