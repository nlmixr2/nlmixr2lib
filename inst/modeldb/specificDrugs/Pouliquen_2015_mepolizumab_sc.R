Pouliquen_2015_mepolizumab_sc <- function() {
  description <- "Two-compartment population PK model with first-order absorption for subcutaneous mepolizumab in adults with eosinophilic asthma (apparent parameters CL/F and Vc/F with allometric body weight, distribution rate constants fixed from the IV model), coupled to the paper's indirect-response model of blood eosinophil count (inhibition of production, Hill slope fixed to 1, baseline eosinophil count as a power covariate on the predicted baseline). The PD layer was fitted once to the pooled IV and SC data and is shared with Pouliquen_2015_mepolizumab_iv."
  reference <- "Pouliquen IJ, Kornmann O, Barton SV, Price JA, Ortega HG. Characterization of the relationship between dose and blood eosinophil response following subcutaneous administration of mepolizumab. Int J Clin Pharmacol Ther. 2015;53(12):1015-1027. doi:10.5414/CP202446"
  vignette <- "Pouliquen_2015_mepolizumab"
  units <- list(time = "day", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(analyte = "mepolizumab", units = "mg", specimen = "administration site", verified = TRUE),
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
      notes = "Allometric scaling centred on 70 kg, exponent fixed to 0.75 on CL/F and 1 on Vc/F (Methods, Pharmacokinetics).",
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
    age_range = "18-63 years (SC arms 18-63 years)",
    age_median = "mean 42.3 years",
    weight_range = "42.0-160.0 kg",
    weight_median = "mean 75.5 kg (SC arms 72.8-74.8 kg)",
    sex_female_pct = 53,
    race_ethnicity = c(White = 94, Black = 3, Asian = 3),
    disease_state = "Adults with asthma on stable inhaled corticosteroid (+/- LABA), FEV1 45-90% predicted, and blood eosinophils > 300 cells/uL (>= 200 cells/uL in 4 subjects after a protocol amendment)",
    dose_range = "Mepolizumab 12.5, 125 or 250 mg SC in the upper arm every 4 weeks for 3 doses (SC PK model, n = 59); the PD layer was fitted to all four arms including 75 mg IV q4w",
    regions = "Estonia, France, Germany, USA (11 centres)",
    notes = "Phase IIa study NCT01366521 (Pouliquen 2015 Table 1). The IV and SC PK data were modelled separately; this file carries the SC PK model (Table 2, SC block), in which Kcp and Kpc were fixed to the IV estimates. Eosinophil PD estimates from the pooled IV + SC PK/PD analysis (Table 3). The estimated absolute SC bioavailability was 74% (90% CI 54-102%) from individual post-hoc clearances; it is implicit in the apparent CL/F and Vc/F and is not a model parameter."
  )

  ini({
    # ---- SC population PK (Table 2, 'Parameters (SC)'; NONMEM ADVAN4, FOCE-I) ----
    lka <- log(0.194); label("First-order SC absorption rate constant KA (1/day)") # Table 2 SC 'KA (/day)' 0.194 (95% CI 0.155-0.242)
    lcl <- log(0.310); label("Apparent clearance CL/F for a 70 kg subject (L/day)") # Table 2 SC 'CL/F (L/day)' 0.310 (95% CI 0.275-0.349)
    lvc <- log(4.57); label("Apparent central volume Vc/F for a 70 kg subject (L)") # Table 2 SC 'Vc/F (L)' 4.57 (95% CI 4.02-5.20)
    lk12 <- fixed(log(0.280)); label("Central-to-peripheral rate constant Kcp, from the IV model (1/day)") # Table 2 SC 'Kcp (/day)' 0.280 (fixed); Supplemental 'Population pharmacokinetic model'
    lk21 <- fixed(log(0.283)); label("Peripheral-to-central rate constant Kpc, from the IV model (1/day)") # Table 2 SC 'Kpc (/day)' 0.283 (fixed)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on CL/F (unitless)") # Methods 'Pharmacokinetics': 'regression coefficient fixed to 0.75 for clearance'
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on Vc/F (unitless)") # Methods 'Pharmacokinetics': 'unity for volume of the central compartment'

    # BSV reported as %CV = 100 * sqrt(exp(omega^2) - 1) (Table 2 footnote), so omega^2 = log(1 + CV^2).
    etalka ~ 0.5655 # Table 2 SC 'KA' BSV 87.2%
    etalcl ~ 0.2874 # Table 2 SC 'CL/F' BSV 57.7%
    etalvc ~ 0.3013 # Table 2 SC 'Vc/F' BSV 59.3%

    propSd <- 0.333; label("Proportional residual error on mepolizumab concentration (fraction)") # Table 2 SC 'RESIDUAL' 0.333 (95% CI 0.279-0.387); footnote 'Y = F+F x theta x eps with eps = 1'; WSB 34.2%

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
    ka <- exp(lka + etalka)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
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
