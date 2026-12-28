Theodore_2026_10E8iMab_plwh <- function() {
  description <- "Two-compartment population PK/PD model of the bispecific broadly neutralizing anti-HIV-1 antibody 10E8.4/iMab (10E8.4 anti-gp41 MPER arm plus the ibalizumab anti-CD4 arm) in adults living with HIV-1 after a single IV infusion, with linear clearance and stationary Michaelis-Menten (CD4 target-mediated) elimination, body weight on central volume and baseline CD4 percentage on clearance, and a Hill model of CD4 receptor occupancy (Theodore 2026, PLWH covariate-adjusted model)."
  reference <- "Theodore DA, Huang Y, Mayer BT, et al. Bispecific 10E8.4/iMab broadly neutralizing antibody in people with or without HIV-1: a partially randomized phase 1 trial. Nat Med. 2026;32(7):2533-2545. doi:10.1038/s41591-026-04472-w"
  vignette <- "Theodore_2026_10E8iMab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")
  dosing <- c("central")

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on central volume, (WT/70)^0.97, centred on the cohort median of 70 kg (Table 3 footnote). Log-transformed and median-centred per Supplementary Table 4.",
      source_name = "WT"
    ),
    CD4_PCT = list(
      description = "Baseline CD4+ T-lymphocyte percentage of total lymphocytes",
      units = "%",
      type = "continuous",
      reference_category = NULL,
      notes = "Power effect on linear clearance, (CD4_PCT/38.5)^-0.59, centred on the cohort median of 38.5% (Table 3 footnote; Supplementary Fig. 5). Measured by clinical flow cytometry before dosing. The relationship does not extrapolate to people without HIV (Supplementary Fig. 5).",
      source_name = "CD4pct"
    )
  )

  compartmentData <- list(
    central = list(analyte = "10E8.4/iMab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "10E8.4/iMab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 9L,
    n_studies = 1L,
    age_range = "28-58 years (median 47; Table 1)",
    weight_range = "55-107 kg (median 71; Table 1)",
    sex_female_pct = 0,
    race_ethnicity = c(White = 22.2, Asian = 11.1, Black = 33.3, Other = 33.3, HispanicLatino = 44.4),
    disease_state = "Adults living with HIV-1 (PLWH), CD4+ T-cell count > 350 cells/mm^3: group H viremic (HIV-1 RNA 1,000-100,000 copies/mL, off ART or on a stable regimen), group I virally suppressed on triple-combination ART.",
    dose_range = "Single 60-min IV infusion of 10 mg/kg (group H, n = 3) or 30 mg/kg (group I, n = 6).",
    regions = "United States (two centres: New York and Orlando).",
    notes = "Phase 1 trial ABA-0101 (2019-2021). Fitted separately from the PLWoH cohort; 11 post-dose observations per participant (one missing). Baseline CD4 percentage median 38.5% (Table 3 footnote). Stepwise covariate modelling in Monolix (forward/backward, likelihood-ratio test at alpha = 0.10) selected WT on Vc and CD4% on Cl (Supplementary Table 4, row 9, BICc 576). Monolix 2024R1 SAEM; PD parameters estimated sequentially with the PK population parameters fixed."
  )

  ini({
    # Theodore 2026 Table 3, column 'PLWH (covariate adjusted)'.
    lcl <- log(0.28); label("Linear clearance Cl at 38.5% baseline CD4 (L/day)") # Table 3 Cl = 0.28 (RSE 14.39%)
    lvc <- log(2.68); label("Central volume Vc at 70 kg (L)") # Table 3 Vc = 2.68 (RSE 7.73%)
    lq <- log(0.31); label("Intercompartmental clearance Q (L/day)") # Table 3 Q = 0.31 (RSE 37.02%)
    lvp <- log(1.59); label("Peripheral volume Vp (L)") # Table 3 Vp = 1.59 (RSE 20.23%)
    lvmax <- log(10.06); label("Maximal Michaelis-Menten elimination velocity Vm (ug/mL/day)") # Table 3 Vm,inf row, PLWH (covariate adjusted) = 10.06 (RSE 15.21%); stationary model, so Vm is constant
    lkm <- fixed(log(0.2)); label("Michaelis-Menten constant Km, set to the LLoQ (ug/mL)") # Table 3 Km = 0.2 fixed (footnote: fixed at the LLoQ)
    cov_wt_vc <- 0.97; label("Power exponent of body weight on Vc, (WT/70)^e (unitless)") # Table 3 beta_V,log(Wt) = 0.97 (RSE 28.66%)
    cov_cd4_pct_cl <- -0.59; label("Power exponent of baseline CD4 percentage on Cl, (CD4_PCT/38.5)^e (unitless)") # Table 3 beta_Cl,log(CD4pct) = -0.59 (RSE 37.77%)

    lec50 <- log(0.38); label("Concentration producing half-maximal CD4 receptor occupancy EC50 (ug/mL)") # Table 3 EC50 = 0.38 (RSE 11.70%)
    lhill <- log(1.90); label("Hill coefficient h of CD4 receptor occupancy (unitless)") # Table 3 h = 1.90 (RSE 8.67%)

    # Table 3 reports random-effect SDs; only omega_Cl is retained in the covariate model.
    etalcl ~ 0.0225 # Table 3 omega_Cl = 0.15 (SD)

    propSd <- 0.26; label("Proportional residual error on serum concentration (fraction)") # Table 3 sigma_concentration (proportional) = 0.26 (RSE 10.73%)
    propSd_RO <- 0.15; label("Proportional residual error on logit-transformed CD4 receptor occupancy (fraction)") # Table 3 sigma_CD4RO (proportional) = 0.15 (RSE 8.22%)
  })
  model({
    # Supplementary Table 4: covariates log-transformed and centred on their median,
    # i.e. a power model around 70 kg and 38.5% CD4 (Supplementary Fig. 5).
    cl <- exp(lcl + etalcl) * (CD4_PCT / 38.5)^cov_cd4_pct_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq)
    vp <- exp(lvp)
    vmax <- exp(lvmax)
    km <- exp(lkm)
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    # Methods ODEs for amounts; Vm is a concentration rate (ug/mL/day).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1 -
      vmax * vc * Cc / (km + Cc)
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    RO <- 0
    if (Cc > 0) {
      RO <- 100 * Cc^hill / (Cc^hill + ec50^hill)
    }

    Cc ~ prop(propSd)
    RO ~ propT(propSd_RO) + logitNorm(NA, 0, 100)
  })
}
