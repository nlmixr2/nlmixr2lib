Xu_2026_sarilumab_anc <- function() {
  description <- "Landmark linear exposure-response model for the percentage change from baseline in absolute neutrophil count (ANC) at week 12 in children with polyarticular-course juvenile idiopathic arthritis treated with subcutaneous sarilumab (Xu 2026): %change = b0 + b1*baseline ANC + b2*ln(Ctrough) + b3*Weight + b4*baseline ANC*ln(Ctrough). No PK layer: the individual week-12 trough enters as the CTROUGH covariate (mg/L), for example from modellib('Xu_2026_sarilumab'). No between-subject variability; the residual SD is not reported."
  reference <- "Xu C, Zhang M, Liu Y, Baret-Cormel L, De Benedetti F, Abdallah H, Kanamaluru V, Meng Z. Modeling, Simulation, and Extrapolation to Optimize Pediatric Development Plan: Sarilumab Polyarticular-Course Juvenile Arthritis Application. J Pharmacokinet Pharmacodyn. 2026. doi:10.1007/s10928-026-10024-z"
  vignette <- "Xu_2026_sarilumab_pcjia"
  units <- list(
    time = "n/a (static landmark exposure-response regression at week 12; no time dimension)",
    dosing = "n/a (no dose events; exposure enters as the CTROUGH covariate column)",
    concentration = "anccfb (percentage change from baseline in absolute neutrophil count at week 12, %)"
  )

  covariateData <- list(
    CTROUGH = list(
      description = "Individual sarilumab serum trough concentration at week 12 (end of the 12-week core treatment phase).",
      units = "mg/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Observed pre-dose serum sarilumab concentration at week 12; for patients who discontinued, the last Ctrough before discontinuation was carried forward (Methods). Enters the linear predictor on the natural-log scale ('ln(exposure)', Supplemental Table S7). mg/L (equivalently ug/mL), the paper's concentration unit; not the register's default ng/mL.",
      source_name = "Ctrough"
    ),
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline weight, a main effect in every base exposure-response model (Methods), entered linearly and uncentred (Supplemental Table S7).",
      source_name = "Weight"
    ),
    NEUT = list(
      description = "Baseline absolute neutrophil count",
      units = "10^9/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline ANC, a main effect and an interaction with ln(Ctrough) (Supplemental Table S7). The paper does not print the unit; 10^9/L is the unit under which the printed coefficients reproduce Figure 4 (a baseline of about 5 x 10^9/L gives about -79% at Ctrough 69 mg/L, as the pediatric curve shows). Not the register's default cells/mm^3: multiply cells/mm^3 by 0.001.",
      source_name = "Baseline ANC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 36L,
    n_studies = 1L,
    age_range = "2-17 years (42 enrolled pcJIA patients, Supplemental Table S5)",
    age_median = "8.5 years (42 enrolled pcJIA patients)",
    weight_range = "11.5-59.0 kg (42 enrolled pcJIA patients)",
    weight_median = "29.1 kg (42 enrolled pcJIA patients)",
    sex_female_pct = 64.3,
    disease_state = "Polyarticular-course juvenile idiopathic arthritis.",
    dose_range = "Sarilumab SC for 12 weeks: 2 or 2.5 mg/kg Q2W, 3 or 4 mg/kg Q2W, 2 or 2.5 mg/kg QW (lower dose for 30-60 kg, higher for 10-<30 kg).",
    regions = "Multinational.",
    notes = "Patients who completed the 12-week core treatment phase of the phase 2 dose-finding portion of NCT02776735 (N = 36, Table 3); dropouts counted as non-responders. Demographics are for the 42 enrolled patients (Supplemental Tables S5 and S6)."
  )

  paper_specific_compartments <- c("anccfb")

  ini({
    # Supplemental Table S7, 'ANC % change from baseline' block; footnote d:
    # Neutrophils percentage change = b0 + b1*Baseline ANC + b2*ln(exposure) +
    # b3*Weight + b4*Baseline ANC*ln(exposure). Covariates are uncentred.
    e0 <- 72.4026
    label("Intercept of the ANC percentage change at zero covariates and CTROUGH = 1 mg/L (%)") # Supplemental Table S7, ANC 'b0' = 72.4026 (95% CI 24.6912, 120.11), P = 0.0042
    cov_neut_anccfb <- -20.9733
    label("ANC percentage change per 10^9/L of baseline ANC; percentage points (%*L/10^9)") # Supplemental Table S7, ANC 'b1: Baseline ANC' = -20.9733 (95% CI -28.4597, -13.4870), P < .0001
    cov_ctrough_anccfb <- -40.7372
    label("ANC percentage change per unit increase in ln(CTROUGH) (%)") # Supplemental Table S7, ANC 'b2: ln(exposure)' = -40.7372 (95% CI -57.5967, -23.8778), P < .0001
    cov_wt_anccfb <- 0.4846
    label("ANC percentage change per kg of baseline body weight; percentage points (%/kg)") # Supplemental Table S7, ANC 'b3: Weight' = 0.4846 (95% CI -0.3750, 1.3442), P = 0.2591
    cov_neut_ctrough_anccfb <- 5.2146
    label("Interaction of baseline ANC and ln(CTROUGH) on the ANC percentage change, per 10^9/L ANC and unit ln(CTROUGH); percentage points (%*L/10^9)") # Supplemental Table S7, ANC 'b4: Baseline ANC * ln(exposure)' = 5.2146 (95% CI 2.1506, 8.2786), P = 0.0015

    # The residual SD of the linear regression is not reported; this
    # placeholder only lets nlmixr2 accept the model for simulation.
    addSd_anccfb <- fixed(0.001)
    label("Placeholder additive residual SD on anccfb; not from the source (%)")
  })
  model({
    lnc <- log(CTROUGH)
    anccfb <- e0 +
      cov_neut_anccfb * NEUT +
      cov_ctrough_anccfb * lnc +
      cov_wt_anccfb * WT +
      cov_neut_ctrough_anccfb * NEUT * lnc
    anccfb ~ add(addSd_anccfb)
  })
}
