Pouliquen_2015_mepolizumab_iv <- function() {
  description <- "Two-compartment population PK model for intravenous mepolizumab in adults with eosinophilic asthma (allometric body weight on CL and Vc, micro-constant distribution), coupled to the paper's indirect-response model of blood eosinophil count (inhibition of production, Hill slope fixed to 1, baseline eosinophil count as a power covariate on the predicted baseline). The PD layer was fitted once to the pooled IV and SC data and is shared with Pouliquen_2015_mepolizumab_sc."
  reference <- "Pouliquen IJ, Kornmann O, Barton SV, Price JA, Ortega HG. Characterization of the relationship between dose and blood eosinophil response following subcutaneous administration of mepolizumab. Int J Clin Pharmacol Ther. 2015;53(12):1015-1027. doi:10.5414/CP202446"
  vignette <- "Pouliquen_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "mepolizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "mepolizumab", units = "mg", specimen = "tissue", verified = TRUE),
    blood_eosinophils = list(analyte = "eosinophils", units = "10^9 cells/L", specimen = "whole blood", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling centred on 70 kg, exponent fixed to 0.75 on CL and 1 on Vc (Methods, Pharmacokinetics).",
      source_name = "bodyweight"
    ),
    EOS = list(
      description = "Measured baseline blood eosinophil count (time-fixed per subject)",
      units = "cells/uL",
      type = "continuous",
      reference_category = NULL,
      notes = "Power covariate on the predicted baseline KRO, (EOS / 1000)^0.701, i.e. the baseline count in GI/L with no centring. The paper does not print the covariate equation or a reference value; the 1 GI/L (1000 cells/uL) reference is the maintainers' reading, supported by the Figure 3 population predictions at day 0 (see the vignette).",
      source_name = "BL (baseline blood eosinophils, GI/L)"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 70L,
    n_studies = 1L,
    age_range = "18-63 years (IV arm 20-60 years)",
    age_median = "mean 42.3 years (IV arm 44.8 years)",
    weight_range = "42.0-160.0 kg (IV arm 51.0-120.4 kg)",
    weight_median = "mean 75.5 kg (IV arm 83.9 kg)",
    sex_female_pct = 53,
    race_ethnicity = c(White = 94, Black = 3, Asian = 3),
    disease_state = "Adults with asthma on stable inhaled corticosteroid (+/- LABA), FEV1 45-90% predicted, and blood eosinophils > 300 cells/uL (>= 200 cells/uL in 4 subjects after a protocol amendment)",
    dose_range = "Mepolizumab 75 mg IV (30-60 min infusion) every 4 weeks for 3 doses (IV PK model, n = 11); the PD layer was fitted to all four arms (12.5, 125, 250 mg SC and 75 mg IV q4w)",
    regions = "Estonia, France, Germany, USA (11 centres)",
    notes = "Phase IIa study NCT01366521 (Pouliquen 2015 Table 1). The IV and SC PK data were modelled separately; this file carries the IV PK model (Table 2, IV block). Eosinophil PD estimates from the pooled IV + SC PK/PD analysis (Table 3)."
  )

  ini({
    # ---- IV population PK (Table 2, 'Parameters (IV)'; NONMEM ADVAN3, FOCE-I) ----
    lcl <- log(0.210); label("Plasma clearance CL for a 70 kg subject (L/day)") # Table 2 IV 'CL (L/day)' 0.210 (95% CI 0.189-0.232)
    lvc <- log(3.60); label("Central volume of distribution Vc for a 70 kg subject (L)") # Table 2 IV 'Vc (L)' 3.60 (95% CI 3.19-4.05)
    lk12 <- log(0.280); label("Central-to-peripheral rate constant Kcp (1/day)") # Table 2 IV 'Kcp (/day)' 0.280 (95% CI 0.214-0.367)
    lk21 <- log(0.283); label("Peripheral-to-central rate constant Kpc (1/day)") # Table 2 IV 'Kpc (/day)' 0.283 (95% CI 0.233-0.344)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL (unitless)") # Methods 'Pharmacokinetics': 'regression coefficient fixed to 0.75 for clearance'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc (unitless)") # Methods 'Pharmacokinetics': 'unity for volume of the central compartment'

    # BSV reported as %CV = 100 * sqrt(exp(omega^2) - 1) (Table 2 footnote), so omega^2 = log(1 + CV^2).
    etalcl ~ 0.05287 # Table 2 IV 'CL' BSV 23.3%
    etalvc ~ 0.02915 # Table 2 IV 'Vc' BSV 17.2%
    etalk12 ~ 0.3128 # Table 2 IV 'Kcp' BSV 60.6%

    propSd <- 0.214; label("Proportional residual error on mepolizumab concentration (fraction)") # Table 2 IV 'RESIDUAL' 0.214 (95% CI 0.142-0.286); footnote 'Y = F+F x theta x eps with eps = 1'; WSB 21.6%

    # ---- Blood eosinophil indirect-response PK/PD (Table 3; NONMEM ADVAN6, FOCE-I) ----
    lrbase <- log(0.710); label("Predicted baseline blood eosinophil count KRO at a measured baseline of 1 GI/L (10^9 cells/L)") # Table 3 'KRO (GI/L)' 0.710 (95% CI 0.642-0.784)
    cov_eos_rbase <- 0.701; label("Power exponent of measured baseline eosinophil count on KRO (unitless)") # Table 3 'BL covariate on KRO' 0.701 (95% CI 0.544-0.858)
    lkout <- log(0.414); label("First-order loss rate of blood eosinophils KOUT (1/day)") # Table 3 'KOUT (/day)' 0.414 (95% CI 0.297-0.578)
    lic50 <- log(1261 / 1000); label("Mepolizumab concentration at half-maximal inhibition IC50 (ug/mL)") # Table 3 'IC50 (ng/mL)' 1261 (95% CI 878-1813), converted to ug/mL
    logitimax <- log(0.928 / (1 - 0.928)); label("Logit of the maximal fractional inhibition of eosinophil production Imax (unitless)") # Table 3 'IMAX' 0.928 (95% CI 0.875-0.959; the CI is symmetric on the logit scale)
    lhill <- fixed(log(1)); label("Hill slope r of the inhibition (unitless)") # Methods 'Pharmacokinetics/pharmacodynamics': 'Hill slope fixed to unity'

    etalrbase ~ 0.1382 # Table 3 'KRO' BSV 38.5% (omega^2 = log(1 + 0.385^2))

    expSd_blood_eosinophils <- 0.471; label("Residual SD of log blood eosinophil count (unitless)") # Table 3 'RESIDUAL' 0.471 (95% CI 0.419-0.518); footnote 'Y = F x exp(eps)'; WSB 49.9%
  })

  model({
    # ---- PK ----
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    k12 <- exp(lk12 + etalk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug/mL
    Cc <- central / vc

    # ---- PD: Supplemental equation, dR/dt = kin * (1 - Imax * Cp^r / (IC50^r + Cp^r)) - kout * R ----
    rbase <- exp(lrbase + etalrbase) * (EOS / 1000)^cov_eos_rbase
    kout <- exp(lkout)
    kin <- rbase * kout
    ic50 <- exp(lic50)
    imax <- expit(logitimax)
    hill <- exp(lhill)

    inh <- imax * Cc^hill / (ic50^hill + Cc^hill)
    d/dt(blood_eosinophils) <- kin * (1 - inh) - kout * blood_eosinophils
    blood_eosinophils(0) <- rbase

    Cc ~ prop(propSd)
    blood_eosinophils ~ lnorm(expSd_blood_eosinophils)
  })
}
