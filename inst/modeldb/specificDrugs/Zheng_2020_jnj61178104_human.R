Zheng_2020_jnj61178104_human <- function() {
  description <- "Two-compartment PK with concurrent quasi-equilibrium target-mediated drug disposition (QE-TMDD) model for JNJ-61178104 (JNJ-8104), a monovalent bispecific anti-TNF-alpha/anti-IL-17A IgG1 antibody, in healthy human subjects (Zheng 2020, observed FIH human PK with cyno-scaled target engagement). PK parameters were estimated from ADA-negative first-in-human (NCT02758392) data, complex elimination rates set equal to drug elimination rate CL/V1 (0.12 1/day), and target degradation rates and KD values carried from cyno allometric scaling (dotted lines in Figures 7 and 8). Structural mean parameters only; final IIV and residual-error magnitudes were not reported."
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
    species = "human",
    n_subjects = 54L,
    n_studies = 1L,
    weight_range = "nominal 70 kg assumed for allometric target-turnover scaling (Materials and Methods)",
    disease_state = "Normal healthy human subjects (FIH study NCT02758392; Akpalu et al. 2019)",
    dose_range = "Single IV infusion 0.1, 0.3, 1, 3, or 10 mg/kg (6 active, 3 placebo per cohort; plus 1 mg/kg SC cohort)",
    notes = "PK parameters estimated from FIH study NCT02758392 after excluding PK data points under apparent impact of ADA (Table 2, 'JNJ-8104 Human, predicted (observed human PK)'); corresponds to the dotted lines in Figures 7a-e and 8a-e. RSEs, IIV, and residual error were not reported for this human model."
  )

  ini({
    # ---- Observed FIH human PK parameters (Table 2, 'JNJ-8104 Human, predicted (observed human PK)') ----
    lcl <- log(0.00549); label("Linear clearance CL from FIH human PK (L/day/kg)") # Table 2: CL = 0.00549 L/day/kg (ADA-impacted points excluded)
    lvc <- log(0.0464);  label("Central volume of distribution V1 from FIH human PK (L/kg)") # Table 2: V1 = 0.0464 L/kg
    lvp <- log(0.0341);  label("Peripheral volume of distribution V2 from FIH human PK (L/kg)") # Table 2: V2 = 0.0341 L/kg
    lq  <- log(0.00598); label("Inter-compartmental clearance Q from FIH human PK (L/day/kg)") # Table 2: Q = 0.00598 L/day/kg

    # ---- TNF-alpha QE-TMDD parameters (Table 2, 'JNJ-8104 Human, predicted (observed human PK)') ----
    lkdeg_tnf <- fixed(log(271.18)); label("Allometrically scaled free TNF-alpha degradation rate kdeg (1/day)") # Table 2: kdeg = 271.18* 1/day (cyno 596 * (70/3)^-0.25)
    lrbase_target_tnf <- fixed(log(0.9 / 51)); label("Baseline free human TNF-alpha concentration, literature value from RA patients (pM)") # Table 2: 0.9^^ pg/mL (Lazarus 2012; 51 kDa trimer -> 0.01765 pM)
    lkint_tnf <- fixed(log(0.12)); label("JNJ-61178104-TNF-alpha complex elimination rate kel_complex, set to human CL/V1 (1/day)") # Table 2: kel_complex = 0.12 1/day (rounded from CL/V1 = 0.00549/0.0464 = 0.1183)
    lkd_tnf <- fixed(log(1610)); label("Apparent in vivo KD for TNF-alpha, taken from cyno model (pM)") # Table 2: KD = 1610 pM (from cyno JNJ-8104 fit)

    # ---- IL-17A QE-TMDD parameters (Table 2, 'JNJ-8104 Human, predicted (observed human PK)') ----
    lkdeg_il17a <- fixed(log(45.50)); label("Allometrically scaled free IL-17A degradation rate kdeg (1/day)") # Table 2: kdeg = 45.50* 1/day (cyno 100 * (70/3)^-0.25)
    lrbase_target_il17a <- fixed(log(1.365 / 35)); label("Baseline free human IL-17A concentration, assumed equal to cyno mean (pM)") # Table 2: 1.365^^^ pg/mL (35 kDa dimer -> 0.039 pM)
    lkint_il17a <- fixed(log(0.12)); label("JNJ-61178104-IL-17A complex elimination rate kel_complex, set to human CL/V1 (1/day)") # Table 2: kel_complex = 0.12 1/day (rounded from CL/V1 = 0.00549/0.0464 = 0.1183)
    lkd_il17a <- fixed(log(254)); label("Apparent in vivo KD for IL-17A, taken from cyno model (pM)") # Table 2: KD = 254 pM (from cyno JNJ-8104 fit)

    # ---- Residual error (not reported in Table 2) ----
    propSd <- fixed(0); label("Proportional residual error, serum total JNJ-61178104; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctotal_tnf <- fixed(0); label("Proportional residual error, serum total TNF-alpha; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
    propSd_Ctotal_il17a <- fixed(0); label("Proportional residual error, serum total IL-17A; not reported (fraction)") # Final SIGMA not reported in Zheng 2020
  })

  model({
    pmol_per_mg_mab <- 1e9 / 150000
    mw_tnf_kda <- 51
    mw_il17a_kda <- 35

    cl <- exp(lcl)
    vc <- exp(lvc)
    vp <- exp(lvp)
    q  <- exp(lq)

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

    ctot_pM <- central * pmol_per_mg_mab / vc

    a_tnf <- ctot_pM - total_target_tnf - kd_tnf
    sq_tnf <- sqrt(a_tnf * a_tnf + 4 * kd_tnf * ctot_pM)
    if (a_tnf >= 0) {
      cfree_tnf <- 0.5 * (a_tnf + sq_tnf)
    } else {
      cfree_tnf <- 2 * kd_tnf * ctot_pM / (sq_tnf - a_tnf)
    }
    rc_tnf <- total_target_tnf * cfree_tnf / (kd_tnf + cfree_tnf)
    rfree_tnf <- total_target_tnf * kd_tnf / (kd_tnf + cfree_tnf)

    a_il17a <- ctot_pM - total_target_il17a - kd_il17a
    sq_il17a <- sqrt(a_il17a * a_il17a + 4 * kd_il17a * ctot_pM)
    if (a_il17a >= 0) {
      cfree_il17a <- 0.5 * (a_il17a + sq_il17a)
    } else {
      cfree_il17a <- 2 * kd_il17a * ctot_pM / (sq_il17a - a_il17a)
    }
    rc_il17a <- total_target_il17a * cfree_il17a / (kd_il17a + cfree_il17a)
    rfree_il17a <- total_target_il17a * kd_il17a / (kd_il17a + cfree_il17a)

    d/dt(central) <- -(cl / vc) * central - (q / vc) * central + (q / vp) * peripheral1 -
      (kint_tnf * rc_tnf + kint_il17a * rc_il17a) * vc / pmol_per_mg_mab
    d/dt(peripheral1) <- (q / vc) * central - (q / vp) * peripheral1
    d/dt(total_target_tnf) <- ksyn_tnf - kdeg_tnf * total_target_tnf -
      (kint_tnf - kdeg_tnf) * rc_tnf
    d/dt(total_target_il17a) <- ksyn_il17a - kdeg_il17a * total_target_il17a -
      (kint_il17a - kdeg_il17a) * rc_il17a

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
  })
}
