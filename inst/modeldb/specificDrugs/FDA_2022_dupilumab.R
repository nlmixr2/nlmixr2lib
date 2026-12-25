FDA_2022_dupilumab <- function() {
  description <- "Two-compartment population PK model for dupilumab in healthy subjects and adult and adolescent patients with eosinophilic esophagitis, asthma, or atopic dermatitis (FDA BLA 761055/S-040, 2022), with first-order SC absorption, parallel linear plus Michaelis-Menten elimination, and power body-weight effects on central volume, Vmax, and linear elimination rate."
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and Research (CDER).",
    "Multi-Disciplinary Review and Evaluation: BLA 761055 / S-040 (761055Orig1s040),",
    "Dupixent (dupilumab) for Eosinophilic Esophagitis (sponsor: Regeneron Pharmaceuticals, Inc.).",
    "Review completion / approval date: May 20, 2022. Reference ID: 4987342.",
    "Section 15.3.1 (Population PK Analysis), Table 45 (Updated Final Model, 22 Studies,",
    "source: Regeneron Population Pharmacokinetic Report R668-PK-21229-SR-01V1, Table 9).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/761055Orig1s040.pdf",
    sep = " "
  )
  vignette <- "FDA_2022_dupilumab"
  units <- list(time = "day", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot       = list(analyte = "dupilumab", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "dupilumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "dupilumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = "Power covariate effects on Vc, Vmax, and Kel centered at the pooled 22-study median of 76 kg (Table 42 and Table 45, review pp. 125 and 127).",
      source_name        = "WT"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Subject age",
      units       = "years",
      type        = "continuous",
      notes       = "Evaluated in the EoE population (range 12-68 years; 12-88 years across all 22 studies). No significant effect on dupilumab clearance after accounting for body weight (Section 6.3.2 Figure 5 and Section 15.3.1, review pp. 43 and 128-129)."
    ),
    ADA_POS = list(
      description = "Anti-drug antibody (ADA) status",
      units       = "(binary)",
      type        = "binary",
      notes       = "Summarized across all 22 studies (Table 41; 86.1% negative overall, 96.0% negative in EoE). Not included in the updated global PopPK model (Table 45); incidence of treatment-emergent ADA in EoE was low (~0.7% on 300 mg QW, ~2.6% on 300 mg Q2W)."
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 4307L,
    n_studies      = 22L,
    age_range      = "12-88 years (EoE subset: 12-68 years)",
    age_median     = "42 years (mean 42.0, SD 15.2; EoE subset median 28, mean 29.8, SD 13.4)",
    weight_range   = "32.0-185.6 kg (EoE subset: 40.0-171.1 kg)",
    weight_median  = "76.0 kg (mean 78.1, SD 18.9; EoE subset median 75.0, mean 76.4, SD 21.3)",
    disease_state  = "Pooled cohort of healthy subjects (N = 202) and adult/adolescent patients with asthma (N = 2015), atopic dermatitis (N = 1839), or eosinophilic esophagitis (EoE, N = 251).",
    dose_range     = "IV 1-12 mg/kg single dose and SC 75-600 mg single or repeated doses (QW, Q2W, or Q4W); EoE studies R668-EE-1324 and R668-EE-1774 evaluated 300 mg SC QW and 300 mg SC Q2W.",
    regions        = "Multi-regional Phase 1-3 clinical development program (22 pooled studies).",
    notes          = paste(
      "Baseline demographics from FDA Multi-Disciplinary Review BLA 761055/S-040 Tables 41-44 (review pp. 124-126,",
      "sourced from Regeneron PopPK Report R668-PK-21229-SR-01V1 Tables 4-7). Total N = 4307 (4170 adults >= 18 yr",
      "[96.8%], 137 adolescents 12 to < 18 yr [3.2%]). EoE subset N = 251 (Study R668-EE-1324 N = 23 adults; Study",
      "R668-EE-1774 N = 228 including 160 adults and 68 adolescents; 151 male [60.2%] and 100 female [39.8%]; sex",
      "breakdown for the full 4307-subject pool is not tabulated in the review). Functional dupilumab serum",
      "concentrations were assayed by validated ELISA with LLOQ 78 ng/mL (0.078 mg/L, Table 46). Model fitted by",
      "the sponsor (Regeneron) and independently reviewed by FDA Clinical Pharmacology / Pharmacometrics."
    )
  )

  ini({
    # Structural PK parameters - FDA BLA 761055/S-040 Review Table 45 (review p. 127,
    # PDF p. 208), column 'Updated Final Model Estimates 22 Studies (95% CI)'.
    # Reference body weight: 76 kg. Derived typical values printed in Table 45:
    # CL = KEL * Vc = 0.117 L/day; V3 = Vp = Vc * Kcp / Kpc = 1.56 L.
    lkel    <- log(0.040);        label("Linear elimination rate constant Kel at 76 kg (1/day)")               # Table 45, row 'KEL (day-1)' = 0.040 (0.038, 0.041)
    lvc     <- log(2.93);         label("Central compartment volume Vc at 76 kg (L)")                          # Table 45, row 'Vc (L)' = 2.93 (2.84, 3.02)
    lk12    <- log(0.080);        label("Central-to-peripheral distribution rate constant Kcp (1/day)")        # Table 45, row 'KCP (day-1)' = 0.080 (0.073, 0.086)
    lk21    <- log(0.15);         label("Peripheral-to-central distribution rate constant Kpc (1/day)")        # Table 45, row 'KPC (day-1)' = 0.15 (0.14, 0.15)
    lvmax   <- log(1.39);         label("Maximum target-mediated elimination rate Vmax at 76 kg (mg/L/day)")   # Table 45, row 'VMAX (mg/L/day)' = 1.39 (1.33, 1.46)
    lkm     <- log(2.41);         label("Michaelis-Menten constant Km (mg/L)")                                 # Table 45, row 'Km (mg/L)' = 2.41 (2.01, 2.82)
    lka     <- log(0.26);         label("First-order SC absorption rate constant Ka (1/day)")                  # Table 45, row 'KA (day-1)' = 0.26 (0.25, 0.27)
    lfdepot <- fixed(log(0.628)); label("Subcutaneous bioavailability F1, from prior 20-study global model (fraction)")  # Table 45, row 'F1' = 0.628 FIX

    # Body-weight covariate effects (power model centered at 76 kg) - Table 45
    e_wt_vc   <- 0.73; label("Power exponent of WT/76 on central volume Vc (unitless)")                        # Table 45, row 'WT on Vc (ref: 76 kg)' = 0.73 (0.70, 0.76)
    e_wt_vmax <- 0.32; label("Power exponent of WT/76 on Vmax (unitless)")                                     # Table 45, row 'WT on VMAX (ref: 76 kg)' = 0.32 (0.25, 0.40)
    e_wt_kel  <- 0.14; label("Power exponent of WT/76 on linear elimination rate Kel (unitless)")              # Table 45, row 'WT on KEL (ref: 76 kg)' = 0.14 (0.08, 0.20)

    # Inter-individual variability - Table 45 reports IIV as CV% [Shrinkage%].
    # Converted to log-normal variance via omega^2 = log(CV^2 + 1).
    # IIV on F1 is reported as '0 FIX' in Table 45 (Updated Final Model) and is omitted.
    etalkel  ~ log(0.229^2 + 1)  # Table 45, IIV 'KEL' = 22.9% CV [40% shrinkage]; omega^2 = 0.0511
    etalvc   ~ log(0.175^2 + 1)  # Table 45, IIV 'Vc' = 17.5% CV [23% shrinkage]; omega^2 = 0.0302
    etalvmax ~ log(0.33^2 + 1)   # Table 45, IIV 'VMAX' = 33% CV [41% shrinkage]; omega^2 = 0.1034
    etalka   ~ log(0.458^2 + 1)  # Table 45, IIV 'KA' = 45.8% CV [60% shrinkage]; omega^2 = 0.1904

    # Residual error - Table 45, Residual Error block (combined proportional + additive).
    # Table 45 labels the proportional row 'Proportional (%)' with value 0.17 (fractional SD = 17%).
    propSd <- 0.17; label("Proportional residual error SD (fraction)")                                         # Table 45, row 'Proportional (%)' = 0.17 (17% CV)
    addSd  <- 2.0;  label("Additive residual error SD (mg/L)")                                                 # Table 45, row 'Additive (mg/L)' = 2.0
  })

  model({
    # Individual PK parameters (reference body weight = 76 kg)
    kel    <- exp(lkel + etalkel) * (WT / 76)^e_wt_kel
    vc     <- exp(lvc + etalvc) * (WT / 76)^e_wt_vc
    k12    <- exp(lk12)
    k21    <- exp(lk21)
    vmax   <- exp(lvmax + etalvmax) * (WT / 76)^e_wt_vmax
    km     <- exp(lkm)
    ka     <- exp(lka + etalka)
    fdepot <- exp(lfdepot)

    # Derived linear clearance (L/day) for diagnostic inspection
    cl <- kel * vc

    # Central concentration (mg/L)
    Cc <- central / vc

    # Two-compartment ODE system with first-order SC absorption and parallel linear (kel)
    # plus Michaelis-Menten (vmax / km) elimination from the central compartment.
    # Because vmax has concentration-rate units (mg/L/day), the amount elimination rate (mg/day)
    # is vc * vmax * Cc / (km + Cc) = vmax * central / (km + Cc).
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot -
                          kel * central -
                          vmax * central / (km + Cc) -
                          k12 * central +
                          k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Subcutaneous bioavailability (IV doses administered into central bypass depot)
    f(depot) <- fdepot

    # Combined proportional and additive residual error
    Cc ~ prop(propSd) + add(addSd)
  })
}
