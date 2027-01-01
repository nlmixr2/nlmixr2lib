Neves_2027_ceftriaxone <- function() {
  description <- "Two-compartment population PK model for intravenous ceftriaxone (total plasma concentrations) in healthy adults, built for extrapolation to children (Neves 2027). Linear first-order elimination; allometric weight scaling with fixed exponents (0.75 on CL and Q, 1 on V1 and V2, referenced to 70 kg) and a fixed Rhodin 2009 postmenstrual-age renal maturation function on clearance. IIV on CL and V1; combined additive and proportional residual error."
  reference <- "Neves DV, Villani U, D'Agate S, Oosterholt S, de Carvalho Cavalli R, Carmona F, Lanchote VL, Della Pasqua O. Extrapolation and pharmacokinetic protocol design optimization for ceftriaxone as an exemplar for the development of antibiotics for children. Br J Clin Pharmacol. 2027. doi:10.1002/bcp.70709. PMID 42716521; PMCID PMC13897427. Final estimates from Table 2; maturation function from Methods equations 1-2."
  vignette <- "Neves_2027_ceftriaxone"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling referenced to 70 kg (Table 2 equations): exponent 0.75 on CL and Q, 1 on V1 and V2, both fixed a priori (Methods, 'allometric principles with fixed exponents'). Methods equation 1 writes the reference as WT_median; Table 2 prints 70 kg, which is used. Adult cohort median 73 kg (range 64-82; Table 1).",
      source_name = "WT"
    ),
    PAGE = list(
      description = "Postmenstrual age",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = "Drives the fixed Rhodin 2009 sigmoidal renal maturation of clearance, MF = PMA^3.4 / (47.7^3.4 + PMA^3.4) (Methods equations 1-2; Table 2 CL row). MF is not normalised to an adult, so a mature subject has a factor just below 1 (0.9999 at 18 years). Supply postnatal age plus gestational age at birth (40 weeks for term); for adults, 40 + 52.18 * age in years.",
      source_name = "PMA"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "ceftriaxone",
      units = "mg",
      specimen = "plasma",
      verified = TRUE,
      notes = "Total (bound + unbound) ceftriaxone amount; Cc = central / vc is the measured total plasma concentration. Protein binding is not modelled (Methods: unbound concentrations were measured in one sample per subject, so saturable binding could not be parameterised)."
    ),
    peripheral1 = list(
      analyte = "ceftriaxone",
      units = "mg",
      specimen = "tissue",
      verified = TRUE,
      notes = "Total ceftriaxone amount in the peripheral compartment (V2)."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 12,
    n_studies = 1,
    age_range = "18-46 years",
    age_median = "31 years",
    weight_range = "64-82 kg",
    weight_median = "73 kg",
    sex_female_pct = 50,
    race_ethnicity = "Not reported (Brazilian healthy volunteers)",
    disease_state = "Healthy adult volunteers with normal renal function (creatinine clearance median 115.8 mL/min/1.73 m^2, range 73.76-157.56)",
    dose_range = "1 g ceftriaxone single intravenous dose (bolus; Results: infused over 3 min); total plasma sampled to 48 h",
    regions = "Brazil (Hospital das Clinicas, Medical School of Ribeirao Preto, University of Sao Paulo; August 2014 - September 2015)",
    albumin = "Serum albumin median 4.3 g/dL (range 4.1-4.5)",
    notes = "Neves 2027 Table 1. Data from the healthy-volunteer study of Neves 2018 (J Pharm Pharm Sci 21:236; paper ref 23). Samples pre-dose and at 0.5, 1, 2, 4, 8, 12, 18, 24, 32, 40 and 48 h; LLOQ 1 mg/L. NONMEM 7.5 FOCE-I. The model was used to extrapolate ceftriaxone PK to children from birth to 12 years by allometry and maturation alone; the paper shows this underpredicts observed paediatric clearance and volume by about 3-fold (Schaad 1982 data)."
  )

  ini({
    # Typical values for a 70-kg, fully mature individual (Table 2)
    lcl <- log(0.969); label("Clearance CL, 70 kg (L/h)") # Table 2 theta1 = 0.969 L/h (RSE 8%); abstract '0.97 L/h'
    lvc <- log(5.76); label("Central volume of distribution V1, 70 kg (L)") # Table 2 theta2 = 5.76 L (RSE 9%)
    lq <- log(1.35); label("Intercompartmental clearance Q, 70 kg (L/h)") # Table 2 theta3 = 1.35 L/h (RSE 35%)
    lvp <- log(3.07); label("Peripheral volume of distribution V2, 70 kg (L)") # Table 2 theta4 = 3.07 L (RSE 12%); abstract Vss 8.83 L = 5.76 + 3.07

    # Fixed allometric exponents (Methods 'allometric principles with fixed exponents'; Table 2 equations)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT on CL and Q (unitless)") # Table 2 'CL = theta1*(WT/70)^0.75*MF', 'Q = theta3*(WT/70)^0.75'
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT on V1 and V2 (unitless)") # Table 2 'V1 = theta2*(WT/70)', 'V2 = theta4*(WT/70)'

    # Fixed Rhodin 2009 renal maturation (Methods equation 2; paper ref 26)
    tmat50_cl <- fixed(47.7); label("Postmenstrual age at half-maximal renal maturation of CL (week)") # Methods 'MT50 = 47.7 weeks ... fixed based on a previous work'; Table 2 'MF = PMA^3.4/(47.7^3.4 + PMA^3.4)'
    h_pma_cl <- fixed(3.4); label("Hill coefficient of renal maturation of CL (unitless)") # Methods 'gamma = 3.4'

    # IIV (Table 2, printed as variances)
    etalcl ~ 0.0768 # Table 2 'etaCL variance' omega1^2 = 0.0768 (RSE 43%)
    etalvc ~ 0.0664 # Table 2 'etaV1 variance' omega2^2 = 0.0664 (RSE 49%)

    # Residual error (Table 2; read as SDs, see vignette Assumptions)
    propSd <- 0.180; label("Proportional residual SD (fraction)") # Table 2 'Proportional error' sigma1 = 0.180 (RSE 18%)
    addSd <- 0.614; label("Additive residual SD (mg/L)") # Table 2 'Additive error (mg/L)' sigma2 = 0.614 (RSE 59%)
  })

  model({
    # Rhodin renal maturation function (Methods equation 2)
    fmat_cl <- PAGE^h_pma_cl / (tmat50_cl^h_pma_cl + PAGE^h_pma_cl)

    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl * fmat_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_cl
    vp <- exp(lvp) * (WT / 70)^cov_wt_vc

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
