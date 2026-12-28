Schmitz_2021_cefazolin <- function() {
  description <- "Two-compartment population PK model for intravenous cefazolin (zero-order infusion into the central compartment) in healthy adults and pediatric surgical-prophylaxis patients aged 10-17 years (Schmitz 2021, n = 62 from 3 studies, 1074 plasma concentrations). Total clearance is a fixed non-renal plus an estimated renal component; the sum and the distributional clearance scale allometrically with body weight (exponent 0.75, fixed) and both volumes linearly (exponent 1, fixed), all referenced to 70 kg. Correlated log-normal between-subject variability on CL and Vc; combined additive (fixed 0.5 mg/L) and proportional residual error."
  reference <- "Schmitz ML, Rubino CM, Onufrak NJ, Martinez DV, Licursi D, Karpf A, Cetnarowski W. Pharmacokinetics and Optimal Dose Selection of Cefazolin for Surgical Prophylaxis of Pediatric Patients. J Clin Pharmacol. 2021;61(5):666. doi:10.1002/jcph.1785. PMCID PMC8049034. Parameter estimates from Table 2 (final model); covariate equations from the Table 2 footnotes; additive residual error from the Results text."
  vignette <- "Schmitz_2021_cefazolin"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")
  dosing <- "central"

  # Schmitz 2021 Drug Assay: total plasma cefazolin by liquid-liquid extraction
  # and HPLC (LLOQ 0.78-2.00 ug/mL across the three studies). No protein-binding
  # sub-model, so both states hold total cefazolin.
  compartmentData <- list(
    central = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "cefazolin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Baseline weight, time-fixed per subject. Table 2 footnotes: total CL = [CLNR + CLR] * (WTKG/70)^0.75 * exp(IIV); Vc and Vp multiplied by (WTKG/70)^1; CLD multiplied by (WTKG/70)^0.75. All four exponents fixed (Discussion: 'CL terms have a fixed exponent of 0.75, whereas the volume terms have a fixed exponent of 1.0'). Analysis range 27.4-115 kg (Table 1).",
      source_name = "WTKG"
    )
  )

  covariatesDataExcluded <- list(
    CRCL = list(
      description = "Creatinine clearance normalized to body surface area",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "The previous model (Schmitz 2015, Antimicrob Agents Chemother 59:4173, the base for this analysis) related renal clearance to normalized creatinine clearance (CLCRN). Removed from the final model: its removal increased the minimum objective function by only 3.9 units (Results). Table 1 range 68.3-248 mL/min/1.73 m^2. The same refinement also removed the previous model's proportional shift in CL for pediatric surgery patients (Results; Discussion), so no population indicator is used either."
    )
  )

  population <- list(
    species = "human",
    n_subjects = 62L,
    n_studies = 3L,
    age_range = "10-53 years (healthy adults 24-53, pediatric 10-17; Table 1)",
    weight_range = "27.4-115 kg (median 66.2; Table 1)",
    sex_female_pct = 30.6,
    race_ethnicity = "White 58.1%, Black 35.5%, Asian 1.6%, other/unspecified 4.8% (Table 1)",
    disease_state = "Healthy adults (study HC-G-H-0906, n = 24) and generally healthy pediatric patients aged 10-17 years receiving single-dose cefazolin as surgical prophylaxis for general surgical procedures planned to last < 3 h (studies HC-G-H-1202, n = 12, and HC-G-H-1601, n = 26 with PK). No cardiopulmonary bypass; approximately normal renal function.",
    dose_range = "Study 0906: 2 g (DUPLEX) or 1.5 g IV as 0.25 h infusions, once on days 1 and 11 and 3-4 times daily on days 2-10 (only first-24 h data retained in the final model). Study 1202: 1 g (25 to < 50 kg) or 2 g (>= 50 kg) as a 0.5 h infusion. Study 1601: 1 g (25 to < 60 kg) or 2 g (>= 60 kg) as a 0.5 h infusion.",
    regions = "Not stated; studies registered as NCT01121354 (0906), NCT01904357 (1202) and NCT03231228 (1601)",
    renal_function = "Normalized creatinine clearance (CLCRN) 68.3-248 mL/min/1.73 m^2 (median 102; Table 1).",
    notes = "1102 plasma samples from 62 subjects; 28 BLQ samples (all study 0906) excluded, and concentrations after the first 24 h of study 0906 removed, leaving 1074 samples (Results). Estimated with NONMEM; parameter precision by sampling-importance-resampling (SIR, n = 1000)."
  )

  ini({
    # Structural parameters -- Schmitz 2021 Table 2, 'Final Estimate' column,
    # typical values for a 70 kg subject.
    lcl_renal <- log(3.43); label("Renal clearance at 70 kg (L/h)") # Table 2: CLR = 3.43 L/h (RSE 3.7%)
    lcl_nonrenal <- fixed(log(0.153)); label("Non-renal clearance at 70 kg (L/h)") # Table 2: CLNR = 0.153 L/h FIXED
    lvc <- log(5.38); label("Central volume of distribution at 70 kg (L)") # Table 2: VC = 5.38 L (RSE 6.0%)
    lq <- log(8.04); label("Distributional (intercompartmental) clearance at 70 kg (L/h)") # Table 2: CLD = 8.04 L/h (RSE 9.6%)
    lvp <- log(3.84); label("Peripheral volume of distribution at 70 kg (L)") # Table 2: VP = 3.84 L (RSE 3.2%)

    # Allometric exponents -- Table 2 footnotes a-c; fixed (Discussion).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of body weight on total clearance (unitless)") # Table 2 footnote a: (WTKG/70)^0.75
    cov_wt_q <- fixed(0.75); label("Allometric exponent of body weight on distributional clearance (unitless)") # Table 2 footnote c: (WTKG/70)^0.75
    cov_wt_vc <- fixed(1); label("Allometric exponent of body weight on central volume (unitless)") # Table 2 footnote b: (WTKG/70)^1
    cov_wt_vp <- fixed(1); label("Allometric exponent of body weight on peripheral volume (unitless)") # Table 2 footnote b: (WTKG/70)^1

    # Between-subject variability -- Table 2 prints NONMEM OMEGA variances.
    etalcl + etalvc ~ c(0.0734, 0.0741, 0.132) # Table 2: IIV-CL 0.0734 (RSE 27.9%), IIV-CL-VC covariance 0.0741 (RSE 30.0%), IIV-VC 0.132 (RSE 21.0%)

    # Residual error. Table 2 prints the proportional SIGMA as a variance
    # (0.0123); propSd = sqrt(0.0123). The additive component is stated in
    # the Results text in concentration units.
    propSd <- 0.1109054; label("Proportional residual error (fraction)") # Table 2: RV proportional = 0.0123 (variance, RSE 32.0%); sqrt(0.0123) = 0.1109
    addSd <- fixed(0.5); label("Additive residual error (mg/L)") # Results: additive residual variability 'fixed to 0.5 ug/mL, a plausible value below the lower limit of quantification'
  })

  model({
    # Table 2 footnote a: CL = [0.153 + 3.43] * (WTKG/70)^0.75 * exp(IIV);
    # the bracket puts both clearance arms under the allometric term and the
    # random effect.
    cl_renal <- exp(lcl_renal)
    cl_nonrenal <- exp(lcl_nonrenal)
    cl <- (cl_nonrenal + cl_renal) * (WT / 70)^cov_wt_cl * exp(etalcl)
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q <- exp(lq) * (WT / 70)^cov_wt_q
    vp <- exp(lvp) * (WT / 70)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
