Vugmeyster_2022_avelumab <- function() {
  description <- "Two-compartment population PK model for avelumab (anti-PD-L1 IgG1) with sigmoid time-varying clearance and body-weight allometry in pediatric patients with refractory or relapsed solid tumors (Vugmeyster 2022)"
  reference <- paste(
    "Vugmeyster Y, Grisic AM, Brockhaus B, Rueckert P, Ruisi M, Dai H, Khandelwal A.",
    "Avelumab Dose Selection for Clinical Studies in Pediatric Patients with Solid Tumors.",
    "Clin Pharmacokinet. 2022;61(7):985-995. doi:10.1007/s40262-022-01111-8.",
    "Structural model and frequentist prior adapted from Wilkins et al. (2019)",
    "CPT Pharmacometrics Syst Pharmacol 8(6):415-427; see modellib('Wilkins_2019_avelumab').",
    sep = " "
  )
  vignette <- "Vugmeyster_2022_avelumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "avelumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "avelumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power allometric scaling on CL, V1, V2, and Q normalized to the pediatric cohort median of 37 kg (Table 2 footnote b); exponents estimated for CL (0.892) and V1 (0.631) and fixed to 1 for V2 and Q.",
      source_name = "Weight"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Baseline age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated graphically against observed Ctrough (ESM Fig. 3); no association between age and exposure was observed and age was excluded from the final model (Methods, Results, Discussion). Age (>= 12 vs < 12 years) is used alongside body weight (>= 40 vs < 40 kg) only to define dosing subgroups in simulations.",
      source_name = "Age"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 21L,
    n_studies = 1L,
    n_observations = 153L,
    age_range = "3-17 years",
    age_median = "12 years",
    weight_range = "13.4-78.7 kg",
    weight_median = "37.3 kg",
    disease_state = "Refractory or relapsed malignant solid tumors (including central nervous system tumors) or lymphoma",
    dose_range = "10 mg/kg (n = 6) or 20 mg/kg (n = 15) IV over 1 h every 2 weeks",
    regions = "Multicenter phase I/II trial (NCT03451825)",
    notes = "Phase I dose-escalation cohort of open-label single-arm pediatric trial NCT03451825 (Results 'Patients' and 'Pediatric Population PK Model'; 153 serum PK observations from 21 patients). Sex and race/ethnicity distributions were not tabulated in the publication."
  )

  ini({
    # Structural PK parameters referenced to a 37 kg pediatric patient (Table 2).
    # V2, Q, Imax, T50, and gamma were estimated using the NONMEM frequentist
    # prior approach informed by the adult avelumab popPK model (Wilkins 2019).
    lcl <- log(0.0177); label("Baseline clearance CL for a 37 kg pediatric patient (L/h)") # Table 2: Baseline CL = 0.0177 L/h (RSE 7%)
    lvc <- log(1.96); label("Central volume of distribution V1 for a 37 kg pediatric patient (L)") # Table 2: V1 = 1.96 L (RSE 3%)
    lvp <- log(0.917); label("Peripheral volume of distribution V2 for a 37 kg pediatric patient, prior-informed (L)") # Table 2: V2 = 0.917 L (RSE 0.8%, informed by prior)
    lq <- log(0.0323); label("Intercompartmental clearance Q for a 37 kg pediatric patient, prior-informed (L/h)") # Table 2: Q = 0.0323 L/h (RSE 0.8%, informed by prior)

    # Sigmoid time-varying clearance (inherited from Wilkins 2019, Ref. 10):
    # CL(t) = CL_base * exp(Imax * tday^gamma / (T50^gamma + tday^gamma)).
    # IIV on Imax was not calculated in the final pediatric model (Table 2).
    cl_time_max <- -0.0199; label("Maximal change in log-CL over time, Imax, prior-informed (unitless)") # Table 2: Imax = -0.0199 (RSE 13%, informed by prior)
    lcl_t50 <- log(80); label("Time to half of maximal CL change, T50, prior-informed (day)") # Table 2: T50 = 80 days (RSE 0.3%, informed by prior)
    cl_time_hill <- 2.13; label("Sigmoid shape factor for time-varying CL, gamma, prior-informed (unitless)") # Table 2: Curve shape factor gamma = 2.13 (RSE 0.2%, informed by prior)

    # Body-weight power exponents normalized to 37 kg (Table 2, footnote b)
    cov_wt_cl <- 0.892; label("Power exponent of body weight on CL (unitless)") # Table 2: Weight on CL = 0.892 (RSE 6%; normalized to 37 kg)
    cov_wt_vc <- 0.631; label("Power exponent of body weight on V1 (unitless)") # Table 2: Weight on V1 = 0.631 (RSE 5%; normalized to 37 kg)
    cov_wt_vp <- fixed(1); label("Power exponent of body weight on V2 (unitless)") # Table 2: Weight on V2 = 1 (fixed; normalized to 37 kg)
    cov_wt_q <- fixed(1); label("Power exponent of body weight on Q (unitless)") # Table 2: Weight on Q = 1 (fixed; normalized to 37 kg)

    # Inter-individual variability (Table 2): diagonal log-normal variances
    # converted from reported CV% via omega^2 = log(1 + CV^2).
    etalcl ~ log(1 + 0.28^2) # Table 2: IIV on CL = 28% CV (RSE 25%, shrinkage 9%)
    etalvc ~ log(1 + 0.05^2) # Table 2: IIV on V1 = 5% CV (RSE 48%, shrinkage 18%)
    etalvp ~ log(1 + 1.27^2) # Table 2: IIV on V2 = 127% CV (RSE 36%, shrinkage 44%)

    # Residual unexplained variability (Table 2): combined proportional + additive.
    # Table 2 prints 0.235 under header 'Proportional RUV, CV%' (matching adult
    # 0.162, which is the proportional SD fraction from Wilkins 2019) and
    # 2.68 mg/L (= 2.68 ug/mL) for additive RUV.
    propSd <- 0.235; label("Proportional residual error SD (fraction)") # Table 2: Proportional RUV = 0.235 (RSE 5%)
    addSd <- 2.68; label("Additive residual error SD (ug/mL)") # Table 2: Additive RUV = 2.68 mg/L = 2.68 ug/mL (RSE 2%)
  })

  model({
    # Weight-normalized allometric scaling (pediatric median 37 kg)
    wt_ratio <- WT / 37

    # Individual structural PK parameters
    cl_base <- exp(lcl + etalcl) * wt_ratio^cov_wt_cl
    vc <- exp(lvc + etalvc) * wt_ratio^cov_wt_vc
    vp <- exp(lvp + etalvp) * wt_ratio^cov_wt_vp
    q <- exp(lq) * wt_ratio^cov_wt_q

    # Sigmoid time-varying clearance; model time (h) converted to days after first dose
    tday <- t / 24
    cl_t50 <- exp(lcl_t50)
    td_cl <- exp(cl_time_max * tday^cl_time_hill / (cl_t50^cl_time_hill + tday^cl_time_hill))
    cl <- cl_base * td_cl

    # Two-compartment micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment linear ODEs (IV infusion into central)
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg and V1 in L give concentration in mg/L = ug/mL
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
