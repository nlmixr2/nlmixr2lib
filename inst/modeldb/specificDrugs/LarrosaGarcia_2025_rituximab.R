LarrosaGarcia_2025_rituximab <- function() {
  description <- paste(
    "One-compartment pharmacokinetic model with first-order elimination for",
    "intravenous rituximab in adults with glomerular disease (membranous",
    "nephropathy, ANCA-associated vasculitis or idiopathic nephrotic",
    "syndrome; Larrosa-Garcia 2025, 35 treatment cases in 30 patients).",
    "Larrosa-Garcia 2025 fitted each case individually with a",
    "one-compartment model in WinNonlin and then regressed the individual",
    "half-lives on baseline covariates. This is therefore a typical-value",
    "model, not a population model: the elimination half-life is the",
    "published multiple linear regression on log10 24-hour proteinuria and",
    "serum albumin (Table 3 and Figure 1), the volume of distribution is the",
    "mean individual estimate of 78.9 mL/kg (Table 2), and there is no",
    "between-subject variability or residual-error model (residual SD fixed",
    "at zero)."
  )
  reference <- paste(
    "Larrosa-Garcia M, Agraz Pamplona I, Sanz Martinez MT,",
    "Bury Macias RP, Martinez Gallo M, Colobran R, Garcia Garcia S,",
    "Soler MJ, Hernandez Gonzalez M, Montoro Ronsano JB (2025).",
    "Pharmacokinetic Characterization of Rituximab in Patients with",
    "Glomerular Diseases. Ther Drug Monit 47(6):e142-e149.",
    "doi:10.1097/FTD.0000000000001353"
  )
  vignette <- "LarrosaGarcia_2025_rituximab"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "rituximab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight at the day of rituximab administration",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Larrosa-Garcia 2025 reports the volume of distribution per kilogram (Table 2: 78.9 mL/kg), so the individual volume is that value times body weight. Weight itself was not associated with the half-life (Supplemental Digital Content 6: standardized coefficient 0.199, p = 0.253). Mean 70.9 kg (SD 13.9) across the 35 cases (Table 1).",
      source_name = "Weight"
    ),
    UPRO_BL = list(
      description = "Baseline 24-hour urinary protein excretion (proteinuria) before the first rituximab dose",
      units = "g/day",
      type = "continuous",
      notes = paste(
        "Time-fixed at the day-1 (pre-rituximab) 24-hour urine collection.",
        "Mean 6.139 g/24 h (SD 8.270); 34 of 35 cases had proteinuria and 14",
        "had nephrotic syndrome (Table 1). Table 3 prints the regression term",
        "as 'Proteinuria (Log, g/24 h)', but the coefficients reproduce the",
        "cohort's mean half-life only for log10 of the excretion in mg/24 h:",
        "an ordinary least-squares fit passes through the means, so",
        "515.0 - 108.6 * mean(log PROT) + 39.5 * 3.30 = 278.4 h (11.6 days)",
        "requires mean(log PROT) = 3.379, i.e. a geometric mean of 2393",
        "mg/24 h, which is also the 2.4 g/24 h cut-off of Table 4. The other",
        "readings (log10 or ln of g/24 h, ln of mg/24 h) require geometric",
        "means of 2393 g, 29 g or 29 mg per 24 h. model() therefore converts",
        "with upro_mg <- UPRO_BL * 1000 before taking log10().",
        "Reference as the source reports it: n/a -- enters as log10 of the excretion in mg/24 h; must be > 0."
      ),
      source_name = "PROTu"
    ),
    ALB = list(
      description = "Baseline serum (plasma) albumin",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "The regression was fitted with albumin in g/dL (Table 3, Figure 1 legend 'ALBp, albumin concentration in plasma (g/dL)'; Table 1 mean 3.30 g/dL, SD 0.96). The canonical column is g/L, so model() converts with alb_gdL <- ALB * 0.1 before applying the published coefficient. Time-fixed at baseline.",
      source_name = "ALBp"
    )
  )

  # Screened by simple linear regression on the individual half-life
  # (Supplemental Digital Content 6) but not retained in the multiple
  # regression of Table 3.
  covariatesDataExcluded <- list(
    UACR = list(
      description = "Urine albumin-to-creatinine ratio",
      units = "mg/g",
      type = "continuous",
      notes = "Screened, not modelled. Standardized coefficient -0.592 (p < 0.001) on half-life in simple regression (Supplemental Digital Content 6; R^2 = 0.345 per the Discussion); 24-hour proteinuria was kept instead as the gold-standard measure with the better fit. Mean 3372 mg/g (SD 3408; Table 1)."
    ),
    SEXF = list(
      description = "Female sex indicator (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      notes = "Screened, not modelled. Standardized coefficient 0.173, p = 0.322 (Supplemental Digital Content 6). 15 of 35 cases female (Table 1)."
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      notes = "Screened, not modelled. Standardized coefficient 0.233, p = 0.178 (Supplemental Digital Content 6). Mean 63.4 years (SD 17.6; Table 1)."
    ),
    CRP = list(
      description = "C-reactive protein",
      units = "mg/dL",
      type = "continuous",
      notes = "Screened, not modelled. Standardized coefficient -0.143, p = 0.413 (Supplemental Digital Content 6). Mean 0.31 mg/dL (SD 0.29; Table 1)."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody positive indicator (1 = ADA detected)",
      units = "(binary)",
      type = "binary",
      notes = "Screened, not modelled. Standardized coefficient -0.024, p = 0.902 (Supplemental Digital Content 6). ADA was detected before the day-1 dose in 3 cases previously exposed to rituximab and was undetectable by day 28 (Results)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 30,
    n_cases = 35,
    n_studies = 1,
    age_mean = "63.4 years (SD 17.6)",
    weight_mean = "70.9 kg (SD 13.9)",
    sex_female_pct = 42.9,
    disease_state = paste(
      "Adults with biopsy-proven glomerular disease requiring rituximab:",
      "membranous nephropathy (14 cases), ANCA-associated vasculitis (12) and",
      "idiopathic nephrotic syndrome (9). Mean 24-hour proteinuria 6.139 g",
      "(SD 8.270), nephrotic syndrome in 14 cases, mean serum albumin 3.30",
      "g/dL (SD 0.96), mean Cockcroft-Gault creatinine clearance 68.0 mL/min",
      "(SD 36.3). 24 cases (68.6%) had prior rituximab exposure (more than 6",
      "months earlier, with undetectable concentrations at baseline)."
    ),
    dose_range = paste(
      "Rituximab (Rixathon) 0.5 g (9 cases) or 1 g (26 cases) IV infusion on",
      "day 1, repeated at the same dose on day 14 in 20 cases; infusion rate",
      "individualised (not reported)."
    ),
    regions = "Spain (single centre, Vall d'Hebron University Hospital, Barcelona)",
    notes = paste(
      "Larrosa-Garcia 2025 Table 1, Methods and Results. NEFRTX open-label",
      "trial (EudraCT 2020-000484-23), recruitment September 2020 - May 2023.",
      "Serum was sampled on day 1 (before and after the infusion), day 7, day",
      "14 (before and after any second infusion), day 28 and day 45; rituximab",
      "was assayed by ELISA (Lisa-Tracker, Theradiag). Some patients",
      "contributed two cases (courses more than 6 months apart), giving 35",
      "cases from 30 patients."
    )
  )

  ini({
    # Larrosa-Garcia 2025 Table 3 / Figure 1: t1/2 = 515.0 - 108.6 * log PROTu
    # + 39.5 * ALBp. t1/2 is in hours and PROTu enters as log10 of mg/24 h
    # (see covariateData$UPRO_BL$notes for how the units are pinned by the
    # cohort means); ALBp is in g/dL. All three are point estimates from an
    # ordinary least-squares regression on 35 individual half-lives and are
    # fixed here because no mixed-effects model was fitted.
    lthalf <- fixed(log(515.0)); label("Intercept of the elimination half-life regression (h)") # Table 3 'Constant' 515.0 (95% CI 128.8-901.3); Figure 1
    cov_upro_bl_thalf <- fixed(-108.6); label("Change in half-life per unit log10 24-hour proteinuria in mg/24 h (h)") # Table 3 'Proteinuria (Log, g/24 h)' -108.6 (95% CI -182.1 to -35.4); Figure 1 '108,6'
    cov_alb_thalf <- fixed(39.5); label("Change in half-life per g/dL serum albumin (h*dL/g)") # Table 3 'Albumin (g/dL)' 39.5 (95% CI -10.9 to 89.9); Figure 1

    # Table 2, '1-Compartment, Linear Regression' column (the method the
    # authors selected), mean (SD) of the 35 individual estimates: Vd 78.9
    # (31.4) mL/kg = 0.0789 L/kg.
    lvc <- fixed(log(0.0789)); label("Volume of distribution per kg body weight (L/kg)") # Table 2 'Vd (mL/kg)' 78.9

    addSd <- fixed(0); label("Additive residual SD on rituximab serum concentration, not reported (mg/L)") # individual WinNonlin fits; no residual-error model reported
  })

  model({
    upro_mg <- UPRO_BL * 1000 # canonical g/day -> mg/24 h used by the regression
    alb_gdL <- ALB * 0.1 # canonical g/L -> g/dL used by the regression

    thalf <- exp(lthalf) + cov_upro_bl_thalf * log10(upro_mg) + cov_alb_thalf * alb_gdL
    kel <- log(2) / thalf
    vc <- exp(lvc) * WT
    cl <- kel * vc

    d/dt(central) <- -kel * central

    Cc <- central / vc

    Cc ~ add(addSd)
  })
}
