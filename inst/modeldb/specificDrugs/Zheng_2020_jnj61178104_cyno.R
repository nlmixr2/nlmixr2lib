Zheng_2020_jnj61178104_cyno <- function() {
  description <- "Preclinical (cynomolgus monkey). Two-compartment PK with concurrent quasi-equilibrium target-mediated drug disposition (QE-TMDD) model for JNJ-61178104 (JNJ-8104), a monovalent bispecific anti-TNF-alpha/anti-IL-17A IgG1 antibody, and its soluble targets TNF-alpha and IL-17A in healthy cynomolgus monkeys (Zheng 2020). Each JNJ-61178104 molecule carries one independent binding site for TNF-alpha and one for IL-17A. Structural mean parameters only; final IIV and residual-error magnitudes were not reported."
  reference <- "Zheng S, Shen F, Jones B, Fink D, Geist B, Nnane I, Zhou Z, Hall J, Malaviya R, Ort T, Wang W. Characterization of concurrent target suppression by JNJ-61178104, a bispecific antibody against human tumor necrosis factor and interleukin-17A. mAbs. 2020;12(1):1770018. doi:10.1080/19420862.2020.1770018"
  vignette <- "Zheng_2020_jnj61178104"
  units <- list(
    time = "day",
    dosing = "mg/kg",
    concentration = "ug/mL",
    Ctotal_tnf = "pg/mL",
    Cfree_tnf = "pg/mL",
    Ctotal_il17a = "pg/mL",
    Cfree_il17a = "pg/mL"
  )

  # Concurrent target-engagement states for the two independent targets of the
  # bispecific antibody (TNF-alpha and IL-17A; Table 2 and Supplement 1).
  paper_specific_compartments <- c("total_target_tnf", "total_target_il17a")

  compartmentData <- list(
    central = list(
      analyte = "JNJ-61178104 (total: free + target-bound)",
      units = "mg/kg",
      specimen = "serum",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "JNJ-61178104",
      units = "mg/kg",
      specimen = "not applicable",
      verified = TRUE
    ),
    total_target_tnf = list(
      analyte = "TNF-alpha (total: free + JNJ-61178104-bound)",
      units = "pmol/L",
      specimen = "serum",
      verified = TRUE
    ),
    total_target_il17a = list(
      analyte = "IL-17A (total: free + JNJ-61178104-bound)",
      units = "pmol/L",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "cynomolgus monkey (Macaca fascicularis)",
    n_subjects = 15L,
    n_studies = 2L,
    weight_range = "nominal 3.0 kg assumed for allometric scaling (Materials and Methods)",
    disease_state = "Healthy biologics-naive cynomolgus monkeys",
    dose_range = "Single IV bolus 0.3, 1, or 10 mg/kg (N = 4/group, main PK/TE study) and 14 weekly IV doses of 100 mg/kg (N = 3, 3-month GLP toxicology study)",
    regions = "Charles River Labs, Reno, NV, USA",
    notes = "PK and total TNF-alpha were fitted first; JNJ-61178104 PK parameters were then held at those estimates and IL-17A kdeg was held at the CNTO 6785 cyno estimate (100 1/day) when fitting total and free IL-17A (Results; Table 2; Supplement 1). Supplement 1 specifies IIV on CL, VC, and baseline IL-17A plus combined residual error, but final OMEGA and SIGMA estimates were not published."
  )

  ini({
    # ---- Structural PK parameters (Table 2, 'JNJ-8104 Cyno, estimated') ----
    lcl <- log(0.0077); label("Linear clearance CL (L/day/kg)") # Table 2: CL = 0.0077 L/day/kg (RSE 4%)
    lvc <- log(0.0375); label("Central volume of distribution V1 (L/kg)") # Table 2: V1 = 0.0375 L/kg (RSE 5%)
    lvp <- log(0.0217); label("Peripheral volume of distribution V2 (L/kg)") # Table 2: V2 = 0.0217 L/kg (RSE 9%)
    lq  <- log(0.0224); label("Inter-compartmental clearance Q (L/day/kg)") # Table 2: Q = 0.0224 L/day/kg (RSE 11%)

    # ---- TNF-alpha QE-TMDD parameters (Table 2, 'JNJ-8104 Cyno, estimated'; Results 'TMDD model for TNF') ----
    lkdeg_tnf <- fixed(log(596)); label("Free TNF-alpha degradation rate constant kdeg (1/day)") # Table 2: kdeg = 596 1/day (derived from ksyn/baseline = 365/0.612)
    lrbase_target_tnf <- fixed(log(0.612 / 51)); label("Baseline free TNF-alpha concentration (pM)") # Table 2: 0.612 pg/mL (Results: 0.012 pM; trimeric TNF-alpha MW = 51 kDa)
    lkint_tnf <- fixed(log(0.365)); label("JNJ-61178104-TNF-alpha complex elimination rate constant kel_complex (1/day)") # Table 2: kel_complex = 0.365 1/day (derived from 365/1000)
    lkd_tnf <- log(1610); label("Apparent in vivo equilibrium dissociation constant KD for TNF-alpha (pM)") # Table 2: KD = 1610 pM (RSE 10%)

    # ---- IL-17A QE-TMDD parameters (Table 2, 'JNJ-8104 Cyno, estimated'; Supplement 1) ----
    lkdeg_il17a <- fixed(log(100)); label("Free IL-17A degradation rate constant kdeg, taken from CNTO 6785 cyno fit (1/day)") # Table 2 & Supplement 1: kdeg = 100 1/day (from CNTO 6785 cyno fit)
    lrbase_target_il17a <- log(0.763 / 35); label("Baseline free IL-17A concentration (pM)") # Table 2: 0.763 pg/mL (RSE 29%); Supplement 1: IL-17A dimer MW = 35 kDa -> 0.0218 pM
    lkint_il17a <- log(0.317); label("JNJ-61178104-IL-17A complex elimination rate constant kel_complex (1/day)") # Table 2: kel_complex = 0.317 1/day (RSE 25%)
    lkd_il17a <- log(254); label("Apparent in vivo equilibrium dissociation constant KD for IL-17A (pM)") # Table 2: KD = 254 pM (RSE 21%)

    # ---- Residual error (Supplement 1 defines combined error; final magnitudes not reported in Table 2) ----
    propSd <- fixed(0); label("Proportional residual error, serum total JNJ-61178104; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctotal_tnf <- fixed(0); label("Proportional residual error, serum total TNF-alpha; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctotal_il17a <- fixed(0); label("Proportional residual error, serum total IL-17A; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Cfree_il17a <- fixed(0); label("Proportional residual error, serum free IL-17A; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
  })

  model({
    # Molecular weights from Supplement 1 ($ERROR: 0.15/1000 ug/mL per pM -> 150 kDa mAb;
    # 35 pg/mL per pM -> 35 kDa IL-17A dimer) and Results (0.612 pg/mL = 0.012 pM -> 51 kDa TNF-alpha trimer)
    pmol_per_mg_mab <- 1e9 / 150000
    mw_tnf_kda <- 51
    mw_il17a_kda <- 35

    # Structural PK parameters
    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q  <- exp(lq)

    # Target turnover and binding parameters
    kdeg_tnf <- exp(lkdeg_tnf)
    rbase_tnf <- exp(lrbase_target_tnf)
    kint_tnf <- exp(lkint_tnf)
    kd_tnf <- exp(lkd_tnf)
    ksyn_tnf <- rbase_tnf * kdeg_tnf

    kdeg_il17a <- exp(lkdeg_il17a)
    rbase_il17a <- exp(lrbase_target_il17a)
    kint_il17a <- exp(lkint_il17a)
    kd_il17a <- exp(lkd_il17a)
    ksyn_il17a <- rbase_il17a * kdeg_il17a

    total_target_tnf(0) <- rbase_tnf
    total_target_il17a(0) <- rbase_il17a

    # Total mAb concentration in pM (monovalent bispecific: 1 binding site per target arm)
    ctot_pM <- central * pmol_per_mg_mab / vc

    # Quasi-equilibrium free drug and complex for TNF-alpha arm (cancellation-safe quadratic)
    a_tnf <- ctot_pM - total_target_tnf - kd_tnf
    sq_tnf <- sqrt(a_tnf * a_tnf + 4 * kd_tnf * ctot_pM)
    if (a_tnf >= 0) {
      cfree_tnf <- 0.5 * (a_tnf + sq_tnf)
    } else {
      cfree_tnf <- 2 * kd_tnf * ctot_pM / (sq_tnf - a_tnf)
    }
    rc_tnf <- total_target_tnf * cfree_tnf / (kd_tnf + cfree_tnf)
    rfree_tnf <- total_target_tnf * kd_tnf / (kd_tnf + cfree_tnf)

    # Quasi-equilibrium free drug and complex for IL-17A arm (Supplement 1 $DES)
    a_il17a <- ctot_pM - total_target_il17a - kd_il17a
    sq_il17a <- sqrt(a_il17a * a_il17a + 4 * kd_il17a * ctot_pM)
    if (a_il17a >= 0) {
      cfree_il17a <- 0.5 * (a_il17a + sq_il17a)
    } else {
      cfree_il17a <- 2 * kd_il17a * ctot_pM / (sq_il17a - a_il17a)
    }
    rc_il17a <- total_target_il17a * cfree_il17a / (kd_il17a + cfree_il17a)
    rfree_il17a <- total_target_il17a * kd_il17a / (kd_il17a + cfree_il17a)

    # ODEs (Supplement 1 $DES, converted to mg/kg for central and peripheral1)
    d/dt(central) <- -(cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1 -
      (kint_tnf * rc_tnf + kint_il17a * rc_il17a) * vc / pmol_per_mg_mab
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    d/dt(total_target_tnf) <- ksyn_tnf - kdeg_tnf * total_target_tnf -
      (kint_tnf - kdeg_tnf) * rc_tnf
    d/dt(total_target_il17a) <- ksyn_il17a - kdeg_il17a * total_target_il17a -
      (kint_il17a - kdeg_il17a) * rc_il17a

    # Observations: total mAb (ug/mL and nM), total and free targets (pg/mL and nM)
    Cc <- central / vc
    Cc_nM <- ctot_pM / 1000
    Ctotal_tnf <- total_target_tnf * mw_tnf_kda
    Ctotal_tnf_nM <- total_target_tnf / 1000
    Cfree_tnf <- rfree_tnf * mw_tnf_kda
    Cfree_tnf_nM <- rfree_tnf / 1000
    Ctotal_il17a <- total_target_il17a * mw_il17a_kda
    Ctotal_il17a_nM <- total_target_il17a / 1000
    Cfree_il17a <- rfree_il17a * mw_il17a_kda
    Cfree_il17a_nM <- rfree_il17a / 1000

    Cc ~ prop(propSd)
    Ctotal_tnf ~ prop(propSd_Ctotal_tnf)
    Ctotal_il17a ~ prop(propSd_Ctotal_il17a)
    Cfree_il17a ~ prop(propSd_Cfree_il17a)
  })
}
