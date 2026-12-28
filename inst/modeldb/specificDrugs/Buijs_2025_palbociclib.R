Buijs_2025_palbociclib <- function() {
  description <- "Population PK model of oral palbociclib in patients with advanced estrogen receptor-positive, HER2-negative breast cancer from the SONIA trial (Buijs 2025, Supplementary Table 1). Two-compartment model with first-order absorption, an absorption lag time and first-order elimination, fitted with the NONMEM $PRIOR subroutine informed by the Courlet 2022 palbociclib PK/PD model (Courlet_2022_palbociclib_anc). Allometric body-weight scaling with fixed exponents (0.75 on CL/F and Q/F, 1 on Vc/F and Vp/F, reference 70 kg). IIV on CL/F, Vc/F and ka (ka fixed to the prior value); proportional residual error."
  reference <- paste(
    "Buijs SM, Mohmaed Ali MI, Oomen-de Hoop E, Braal CL, Wortelboer N, van Ommen-Nijhof A, Sonke GS,",
    "Konings IR, Jager A, Steeghs N, Siebinga H, Mathijssen RHJ, Huitema ADR, Koolen SLW. (2025).",
    "Palbociclib exposure in relation to efficacy and toxicity in patients with advanced breast cancer.",
    "ESMO Open 10(3):104290. doi:10.1016/j.esmoop.2025.104290.",
    sep = " "
  )
  vignette <- "Buijs_2025_palbociclib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  # Unit note. Supplementary Table 1 reports CL/F and Q/F in L/h, V1 and V2 in
  # L, ka in 1/h and ALAG in h; doses are in mg (Study design: 125, 100 or
  # 75 mg/day), so central / vc is in mg/L. The control stream scales with
  # S2 = V2/1000, giving concentrations in ng/mL (ug/L), hence the 1000 factor
  # on Cc.

  compartmentData <- list(
    depot = list(analyte = "palbociclib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "palbociclib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "palbociclib", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling on CL/F and Q/F (exponent 0.75) and on Vc/F and Vp/F (exponent 1), reference 70 kg (Supplementary Table 1 footnote and control stream). Table 1: median 73 [IQR 65-84] kg (first line) and 75 [64-88] kg (second line) at the start of CDK4/6 inhibitor treatment.",
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    FORM_PALBOCICLIB_TAB = list(
      description = "Palbociclib tablet (1) versus capsule (0) formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (capsule)",
      notes = "Tested as a power effect on relative bioavailability (Supplementary Methods, Eq. 1; dOFV 0.098) and not retained. 51 of 652 samples (7.8%) came from tablet users.",
      source_name = "dosage form"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 366L,
    n_studies = 1L,
    age_range = "median 63 years (IQR 54-70) first line; 60 years (IQR 53-71) second line (exposure-response subset, n = 344)",
    weight_range = "median 73 kg (IQR 65-84) first line; 75 kg (IQR 64-88) second line (exposure-response subset, n = 344)",
    sex_female_pct = 100,
    disease_state = "Advanced hormone receptor-positive, HER2-negative breast cancer treated with palbociclib plus an aromatase inhibitor (first line) or fulvestrant (second line) in the SONIA trial (NCT03425838).",
    dose_range = "Oral palbociclib 125 mg once daily, 21 days on / 7 days off; dose reductions to 100 and 75 mg allowed.",
    regions = "The Netherlands (multicentre).",
    observations = "652 plasma concentrations from 366 patients, sampled at random times on day 15 (+/- 5 days) of cycles 1 and 2 (at most two samples per patient).",
    notes = "Baseline characteristics from Table 1 (exposure-response subset of 344 patients). Estimated in NONMEM 7.5.0 with FOCE-I and the $PRIOR NWPRI subroutine (informative priors from the Courlet 2022 PK/PD model: THETAP 67 L/h, 2800 L, 0.8 1/h, 7 L/h, 704 L, 2 h); ADVAN4 TRANS4."
  )

  ini({
    # Supplementary Table 1, 'Final population PK parameter estimates of the
    # prior model generated with inclusion of allometric scaling' (typical
    # 70 kg patient).
    lka <- log(0.941); label("ka: first-order absorption rate constant (1/h)") # Supp. Table 1: Ka = 0.941 1/h (RSE 22.6%)
    ltlag <- log(1.89); label("ALAG: absorption lag time (h)") # Supp. Table 1: ALAG = 1.89 h (RSE 6.3%)
    lcl <- log(62.6); label("CL/F: apparent clearance at 70 kg (L/h)") # Supp. Table 1: CL = 62.6 L/h (RSE 2%)
    lvc <- log(2370); label("Vc/F: apparent central volume of distribution at 70 kg (L)") # Supp. Table 1: V1 = 2370 L (RSE 7%)
    lq <- log(4.99); label("Q/F: apparent intercompartmental clearance at 70 kg (L/h)") # Supp. Table 1: Q = 4.99 L/h (RSE 30.9%)
    lvp <- log(682); label("Vp/F: apparent peripheral volume of distribution at 70 kg (L)") # Supp. Table 1: V2 = 682 L (RSE 8.5%)

    # Control stream: THETA(7) = 0.75 FIXED is shared by CL and Q, THETA(8) = 1
    # FIXED by both volumes.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL/F and Q/F (unitless)") # Control stream THETA(7) '0.75 FIXED ; WT CL and Q'
    cov_wt_vc <- fixed(1); label("Allometric exponent on Vc/F and Vp/F (unitless)") # Control stream THETA(8) '1 FIXED ; WT V'

    # IIV exponential; CV% = sqrt(exp(omega^2) - 1), confirmed by the fixed ka
    # entry ($OMEGA 0.943 FIXED <-> 125.2% CV). The control stream puts ETA(2)
    # on NONMEM V2, which under ADVAN4 TRANS4 is the central volume.
    etalcl ~ 0.058795 # Supp. Table 1: IIV CL = 24.6% CV -> log(0.246^2 + 1) = 0.058795
    etalvc ~ 0.271147 # Supp. Table 1: IIV V2 (NONMEM V2 = central) = 55.8% CV -> log(0.558^2 + 1) = 0.271147
    etalka ~ fixed(0.943) # Supp. Table 1: IIV Ka = 125.2% CV, held at the prior-model value (control stream $OMEGA 0.943)

    propSd <- 0.209; label("Proportional residual error (fraction)") # Supp. Table 1: proportional residual error = 20.9% (RSE 4.4%)
  })

  model({
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    alag(depot) <- tlag

    # central / vc is mg/L; 1 mg/L = 1000 ng/mL (control stream S2 = V2/1000).
    Cc <- 1000 * central / vc
    Cc ~ prop(propSd)
  })
}
