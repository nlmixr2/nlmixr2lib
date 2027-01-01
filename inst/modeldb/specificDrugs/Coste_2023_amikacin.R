Coste_2023_amikacin <- function() {
  description <- "Two-compartment IV population PK model for the first dose of amikacin in critically ill adults with septic shock, with central volume proportional to total body weight and clearance a power function of CKD-EPI eGFR. Estimated with the Pmetrics non-parametric adaptive grid (NPAG); the between-subject variability is a log-normal approximation of the published non-parametric distribution (Coste 2023, n = 138 patients, 407 samples)."
  reference <- "Coste A, Bellouard R, Deslandes G, Jalin L, Roger C, Ansart S, Dailly E, Bretonniere C, Gregoire M, Guilhaumou R, Marsot A, Monchi M. Development of a Predictive Dosing Nomogram to Achieve PK/PD Targets of Amikacin Initial Dose in Critically Ill Patients: A Non-Parametric Approach. Antibiotics (Basel). 2023;12(1):123. doi:10.3390/antibiotics12010123"
  vignette <- "Coste_2023_amikacin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Source name TBW (total body weight). Recorded on every day of amikacin infusion (Coste 2023 Section 4.1). Enters the central volume as the through-origin linear ratio V = V1 * (TBW / 76.5) (Table 2 footnote, Figure 1), 76.5 kg being the cohort median (Table 1, IQR 62.0-88.5). Total body weight was retained over adjusted body weight for its better predictive performance, including in the 30% of patients with BMI >= 30 kg/m^2 (Discussion). The nomogram spans 52-125 kg, the 10th-90th percentiles.",
      source_name = "TBW"
    ),
    CRCL = list(
      description = "Estimated glomerular filtration rate by the creatinine CKD-EPI (2009) equation, BSA-indexed (mL/min/1.73 m^2)",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Source name eGFR. Creatinine CKD-EPI equation (Levey 2009), 'indexed by BSA' in mL/min/1.73 m^2 (Coste 2023 Section 4.1 and Table 1); the Table 2 footnote labels the same quantity 'milliliters per minute', but Table 1, Methods 4.1 and the Figure 4 axis all give mL/min/1.73 m^2, which is carried here. Enters clearance as the power term CL = CL1 * (eGFR / 70)^CL2 (Table 2 footnote, Figure 1), 70 being the cohort median (Table 1, IQR 41.9-111.5). Selected over Cockcroft-Gault and MDRD estimates. The nomogram spans 20-135 mL/min/1.73 m^2, the 10th-90th percentiles; 9 of 138 patients (6.5%) were on renal replacement therapy.",
      source_name = "eGFR"
    )
  )

  compartmentData <- list(
    central = list(analyte = "amikacin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "amikacin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 138L,
    n_studies = 2L,
    n_samples = 407L,
    age_range = "adults over 18 years",
    age_median = "62 years (IQR 49-72)",
    weight_range = "10th-90th percentile 52-125 kg",
    weight_median = "76.5 kg (IQR 62.0-88.5)",
    sex_female_pct = 34.8,
    race_ethnicity = "Not reported (French ICU patients)",
    disease_state = "Critically ill adults in septic shock treated in the ICU with amikacin as part of combination antibiotic therapy. SAPS II median 41 (IQR 31-56); vasopressors 57.3%; invasive mechanical ventilation 68.1%; BMI >= 30 kg/m^2 in 29.7%; albumin median 26.0 g/L.",
    renal_function = "CKD-EPI eGFR median 70.0 mL/min/1.73 m^2 (IQR 41.9-111.5; 10th-90th percentile 20-135); 15.2% below 30 mL/min and 11.6% with augmented renal clearance; serum creatinine median 91 umol/L (IQR 61-171); renal replacement therapy in 9 patients (6.5%).",
    dose_range = "First dose median 2000 mg (IQR 1660-2400), 27.7 mg/kg of total body weight (IQR 22.6-29.9), as a 30 min IV infusion in 50 mL of 0.9% NaCl.",
    regions = "France (Nantes and Nimes University Hospitals)",
    notes = "Pooled from two prospective French ICU cohorts: PICAMI (Nantes, July 2014 - November 2016, 91 patients) and AMINO2 (Nimes, October 2014 - February 2015, 47 patients) (Coste 2023 Section 4.1, Table 1). Most samples are the peak drawn 30 (+/- 15) min after the end of the 30 min infusion (C1h). Amikacin was assayed by fluorescence polarization immunoassay (Roche Cobas), with limits of quantification of 0.8 mg/L (AMINO2) and 2.5 mg/L (PICAMI)."
  )

  ini({
    # Structural parameters: Coste 2023 Table 2, 'Median' column of the
    # Pmetrics NPAG non-parametric population distribution (the paper
    # reports no mean). Table 2 footnote and Figure 1 give the covariate
    # model CL = CL1 * (eGFR / 70)^CL2 and V = V1 * (TBW / 76.5).
    #
    # Units: the Table 2 footnote calls CL 'the elimination rate constant
    # from the central compartment (per hour)' and gives Q 'h-1'. Read
    # literally (kel = 4.41 /h), C1h would be near zero, whereas the
    # cohort's median C1h after a median 2000 mg dose was 67.5 mg/L
    # (Section 2.1). With CL and Q as clearances in L/h, the typical
    # patient's C1h after 2000 mg is 70.2 mg/L; with Q read as a k12 rate
    # constant, it is 49 mg/L and the 90%-PTA dose would be about 50 mg/kg,
    # far above Figure 4. CL and Q are therefore clearances in L/h, as
    # Figure 1 draws them.
    lcl <- log(4.41)
    label("Clearance CL1 at eGFR = 70 mL/min/1.73 m^2 (L/h)") # Table 2: CL1 median 4.41 (95% CI 3.84-5.27), MAWD 1.24
    lvc <- log(20.40)
    label("Central volume V1 at TBW = 76.5 kg (L)") # Table 2: V1 median 20.40 (95% CI 16.58-26.49), MAWD 5.45
    lvp <- log(16.32)
    label("Peripheral volume Vp (L)") # Table 2: Vp median 16.32 (95% CI 13.71-23.99), MAWD 7.20
    lq <- fixed(log(5.43))
    label("Intercompartmental clearance Q (L/h)") # Section 2.2 and Table 2 footnote: 'Q was fixed to 5.43' (its mean)
    cov_crcl_cl <- 0.72
    label("Power exponent CL2 of eGFR on clearance (unitless)") # Table 2: CL2 median 0.72 (95% CI 0.57-0.92), MAWD 0.29

    # Between-subject variability. NPAG estimates a discrete joint density
    # of support points, which is not published. Table 2 summarises each
    # marginal by its median and MAWD; the 95% CI columns are the precision
    # of those two statistics, not between-subject spread. In Pmetrics'
    # summary.PMfinal, MAWD is the UNSCALED median absolute deviation from
    # the median, median(abs(x - median(x))), on the parameter's own scale.
    # Each marginal is carried as a log-normal with the Table 2 median and
    # omega chosen so that its median absolute deviation equals the MAWD:
    #   P(|m * exp(omega * Z) - m| <= MAWD) = 0.5,
    # i.e. pnorm(log(1 + a/m)/omega) - pnorm(log(1 - a/m)/omega) = 0.5.
    # This is a parametric APPROXIMATION of the non-parametric distribution.
    # CL2 is a random parameter in NPAG (it has a MAWD), so the exponent
    # carries its own log-normal effect. Correlations of the joint density
    # are not reported, so the etas are independent.
    etalcl ~ 0.181837 # Table 2 CL1: median 4.41, MAWD 1.24 -> omega 0.4264
    etalvc ~ 0.163408 # Table 2 V1: median 20.40, MAWD 5.45 -> omega 0.4042
    etalvp ~ 0.481383 # Table 2 Vp: median 16.32, MAWD 7.20 -> omega 0.6938
    etacov_crcl_cl ~ 0.392805 # Table 2 CL2: median 0.72, MAWD 0.29 -> omega 0.6267

    # Residual error. Section 2.2: gamma error model, assay SD polynomial
    # C0 = 1.25, C1 = 0.05, C2 = C3 = 0, final gamma = 1.5. Pmetrics'
    # gamma model multiplies the assay SD: SD = gamma * (C0 + C1 * C)
    # (Section 4.3.1), a LINEAR sum of additive and proportional parts,
    # which is nlmixr2's combined1() form.
    addSd <- 1.875
    label("Additive residual SD, gamma * C0 (mg/L)") # Section 2.2: C0 = 1.25, gamma = 1.5
    propSd <- 0.075
    label("Proportional residual SD, gamma * C1 (fraction)") # Section 2.2: C1 = 0.05, gamma = 1.5
  })

  model({
    # Covariate reference values, the cohort medians printed in the Table 2
    # footnote and Figure 1.
    crcl_ref <- 70
    wt_ref <- 76.5

    # Individual parameters (Table 2 footnote, Figure 1). The eGFR exponent
    # is drawn from its own NPAG marginal.
    cov_crcl_cl_i <- cov_crcl_cl * exp(etacov_crcl_cl)
    cl <- exp(lcl + etalcl) * (CRCL / crcl_ref)^cov_crcl_cl_i
    vc <- exp(lvc + etalvc) * (WT / wt_ref)
    vp <- exp(lvp + etalvp)
    q <- exp(lq)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment model with first-order elimination from the central
    # compartment; amikacin is given as a 30 min IV infusion into central
    # (Section 2.2, Figure 1, Section 4.1).
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # Dose in mg, volume in L -> Cc in mg/L.
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
