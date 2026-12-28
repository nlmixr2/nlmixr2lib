Shukla_2020_busulfan <- function() {
  description <- "One-compartment IV popPK model for busulfan in infants, children and young adults undergoing hematopoietic cell transplantation (the second-generation model of a Bayesian model-informed precision dosing tool), with fat-free-mass allometric scaling (reference 12 kg, exponents 0.75 on CL and 1 on V), an exponential age maturation of CL, a lower CL on the first treatment day and with the Bu/Flu/Clo conditioning regimen, correlated IIV on CL and V, and inter-occasion (between-day) variability on CL and V (Shukla 2020)."
  reference <- "Shukla P, Goswami S, Keizer RJ, Winger BA, Kharbanda S, Dvorak CC, Long-Boyle J. Assessment of a Model-Informed Precision Dosing Platform Use in Routine Clinical Care for Personalized Busulfan Therapy in the Pediatric Hematopoietic Cell Transplantation (HCT) Population. Front Pharmacol. 2020;11:888. doi:10.3389/fphar.2020.00888"
  vignette <- "Shukla_2020_busulfan"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    central = list(analyte = "busulfan", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    FFM = list(
      description = "Fat-free mass (Al-Sallami 2015 paediatric equation, from age, sex, weight and height)",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling (FFM/12)^0.75 on CL and (FFM/12)^1 on V (Supplementary Material, final structural model). FFM was estimated with the Al-Sallami et al. equation for children from age, sex, weight and height (Supplementary Material, Results, CL~weight); it replaced total body weight on both CL and V, and a weighted average of FFM and weight gave no further benefit. The paper does not report the cohort FFM distribution; 12 kg is the reference printed in the equation.",
      source_name = "FFM"
    ),
    AGE = list(
      description = "Postnatal age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the exponential maturation of CL, MAT + (1 - MAT) * (1 - exp(-AGE * HL)) (Supplementary Material, final structural model). CL is MAT = 0.451 of its mature value at birth and approaches the mature value with rate 1.37 per year.",
      source_name = "AGE"
    ),
    DAY2 = list(
      description = "Day-after-first-treatment-day indicator (1 = treatment day 2 or later, 0 = first treatment day)",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (days 2-4, the reference stratum of the published CL)",
      notes = "The paper codes the effect as (1 + THETA_DAY1 * DAY1) with DAY1 = 1 on the first day of busulfan therapy (Supplementary Material, final structural model; 'CL on day one was significantly lower (15%) than on the other days'). DAY1 = 1 - DAY2; the published coefficient is kept unchanged and applied to (1 - DAY2) in model(), so the paper's reference stratum (days 2-4) is DAY2 = 1, the opposite of the register's default 0 reference. Time-varying within subject.",
      source_name = "DAY1"
    ),
    CONMED_CLOFARABINE = list(
      description = "Bu/Flu/Clo (busulfan + fludarabine + clofarabine) conditioning regimen indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (any other conditioning regimen)",
      notes = "The paper's REGIMEN covariate: 1 for patients on the Bu/Flu/Clo conditioning regimen, whose CL was ~19% lower (Supplementary Material, Results; effect -0.2). At the source institution the comparator regimens combined busulfan with fludarabine (with or without thiotepa) or melphalan, so clofarabine is the regimen component that distinguishes the indicator; the paper attributes the effect to the regimen as a whole and notes the regimen change coincided with the institution's switch from q6h to q24h dosing (Supplementary Material, Discussion).",
      source_name = "REGIMEN"
    ),
    OCC = list(
      description = "Treatment-day occasion",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Integer occasion 1-4 multiplexing the inter-occasion variability on CL and V. The paper does not define the occasion; busulfan is given over 2-4 days and the Discussion attributes the IOV to 'considerable between-day variability', so occasion = treatment day (OCC = 1 on day 1, ..., 4 on day 4) is used here. Records with OCC outside 1-4 carry no IOV.",
      source_name = "OCC"
    )
  )

  # Screened during model development and not retained: total body weight (as
  # the size descriptor, replaced by FFM), a hinge function of age (replaced by
  # the maturation function), a weighted FFM/weight average, Michaelis-Menten
  # elimination and a peripheral compartment (Supplementary Material, Results).
  # No estimates are reported for them.

  population <- list(
    species = "human",
    n_subjects = 299,
    n_observations = 3580,
    age_range = "infants to young adults (not tabulated for the model-development data set; the precision-dosing evaluation cohorts spanned 0.1-29 years)",
    weight_range = "not tabulated for the model-development data set (the evaluation cohorts spanned 3-150 kg)",
    disease_state = "Infants, children and young adults undergoing allogeneic hematopoietic cell transplantation with IV busulfan-based conditioning for malignant (AML, ALL, CML, JMML, MDS, neuroblastoma) and non-malignant (primary immune deficiencies, inborn errors of metabolism, hemoglobinopathies, congenital neutropenia) disorders",
    dose_range = "IV busulfan over 2 or 3 h every 6, 12 or 24 h, typically for 4 days, with therapeutic-drug-monitoring dose adjustment; cumulative AUC targets 15-90 mg*h/L",
    regions = "USA (UCSF Benioff Children's Hospital) plus the multicentre infant data of Savic 2013",
    notes = "Re-estimation of the first-generation models of Savic 2013 (patients < 12 kg, 8 centres) and Long-Boyle 2015 (patients > 12 kg, UCSF) on their pooled data plus newly collected UCSF routine-TDM samples: 3,580 samples from 299 patients (Supplementary Material, Data). 15 TDM concentrations and a few samples drawn directly at the end of infusion were excluded. The main paper evaluates this model inside a Bayesian dosing tool in 188 UCSF patients (cohorts A-C, Table 1); the demographics of the model-development data set are not reported."
  )

  ini({
    # Structural parameters at FFM = 12 kg, mature age, days 2-4 and a non
    # Bu/Flu/Clo regimen (Supplementary Material, final structural model and
    # parameter table).
    lcl <- log(3.96); label("Typical clearance at FFM 12 kg, mature, days 2-4 (L/h)") # Supplementary parameter table CL = 3.96 L/hr (RSE 2.4%)
    lvc <- log(10.8); label("Typical volume of distribution at FFM 12 kg (L)") # Supplementary parameter table V = 10.8 L (RSE 1.2%)

    # Allometric exponents printed as constants in the final structural model.
    cov_ffm_cl <- fixed(0.75); label("Allometric exponent of FFM on CL (unitless)") # Supplementary final structural model (FFM/12)^0.75
    cov_ffm_vc <- fixed(1); label("Allometric exponent of FFM on V (unitless)") # Supplementary final structural model (FFM/12)

    # Exponential age maturation of CL, written as the fractional deficit at
    # birth: MAT + (1 - MAT) * (1 - exp(-AGE * HL)) = 1 + (MAT - 1) * exp(-HL * AGE).
    cl_pna_famp <- -0.549; label("Fractional CL deficit at birth relative to the mature value, MAT - 1 (unitless)") # Supplementary parameter table MAT = 0.451 (RSE 8.6%); 0.451 - 1
    lcl_pna_kdes <- log(1.37); label("Maturation rate constant of CL with age, HL (1/year)") # Supplementary parameter table HL = 1.37 (RSE 18.2%)

    # Fractional covariate effects on CL, (1 + theta * indicator).
    cov_conmed_clofarabine_cl <- -0.2; label("Fractional change in CL with the Bu/Flu/Clo regimen (unitless)") # Supplementary parameter table 'Eff. conditioning regimen ~ CL' = -0.2 (RSE 25.8%)
    cov_day1_cl <- -0.135; label("Fractional change in CL on the first treatment day (unitless)") # Supplementary parameter table 'Eff. treatment day ~ CL' = -0.135 (RSE 10%)

    # Correlated IIV on CL and V (variance, covariance, variance).
    etalcl + etalvc ~ c(0.0595, 0.0323, 0.0293) # Supplementary variability table Var. est: CL 0.0595, CL~V 0.0323, V 0.0293

    # Inter-occasion (between-day) variability, one eta per treatment day
    # sharing one variance per parameter.
    etaiov_lcl_1 ~ 0.0166 # Supplementary variability table 'IOV in CL' Var. est 0.0166
    etaiov_lcl_2 ~ fix(0.0166) # same variance as occasion 1
    etaiov_lcl_3 ~ fix(0.0166) # same variance as occasion 1
    etaiov_lcl_4 ~ fix(0.0166) # same variance as occasion 1
    etaiov_lvc_1 ~ 0.0178 # Supplementary variability table 'IOV in V' Var. est 0.0178
    etaiov_lvc_2 ~ fix(0.0178) # same variance as occasion 1
    etaiov_lvc_3 ~ fix(0.0178) # same variance as occasion 1
    etaiov_lvc_4 ~ fix(0.0178) # same variance as occasion 1

    # Combined residual error; additive 22.2 ng/mL = 0.0222 mg/L.
    propSd <- 0.106; label("Proportional residual error (fraction)") # Supplementary error table proportional error = 10.6%
    addSd <- 0.0222; label("Additive residual error (mg/L)") # Supplementary error table additive error = 22.2 ng/mL
  })

  model({
    # Exponential maturation of CL with postnatal age (years).
    fmat_cl <- 1 + cl_pna_famp * exp(-exp(lcl_pna_kdes) * AGE)

    # First-treatment-day and conditioning-regimen effects.
    fday1_cl <- 1 + cov_day1_cl * (1 - DAY2)
    fregimen_cl <- 1 + cov_conmed_clofarabine_cl * CONMED_CLOFARABINE

    # Between-day variability.
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    iov_cl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3 + oc4 * etaiov_lcl_4
    iov_vc <- oc1 * etaiov_lvc_1 + oc2 * etaiov_lvc_2 + oc3 * etaiov_lvc_3 + oc4 * etaiov_lvc_4

    cl <- exp(lcl + etalcl + iov_cl) * fmat_cl * fregimen_cl * fday1_cl * (FFM / 12)^cov_ffm_cl
    vc <- exp(lvc + etalvc + iov_vc) * (FFM / 12)^cov_ffm_vc

    kel <- cl / vc
    d/dt(central) <- -kel * central

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
