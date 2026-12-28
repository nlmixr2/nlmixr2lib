Boonsathorn_2019_posaconazole <- function() {
  description <- "One-compartment population PK model with first-order absorption for oral posaconazole (delayed-release tablet and oral suspension) in immunocompromised infants and children from routine therapeutic drug monitoring (Boonsathorn 2019). Allometric weight scaling fixed a priori (exponent 0.75 on CL/F, 1 on V/F, -0.25 on ka) centred on 70 kg; formulation-specific ka fixed to adult literature values. Tablet bioavailability is the reference (fixed to 1); suspension bioavailability relative to the tablet falls with the dose per body surface area, F = 1 - D/(D + 99 mg/m^2), and is further reduced by 33 percent with concurrent diarrhoea and by 42 percent with a concomitant proton pump inhibitor. Exponential IIV on CL/F only; combined additive plus proportional residual error."
  reference <- paste(
    "Boonsathorn S, Cheng I, Kloprogge F, Alonso C, Lee C, Doncheva B,",
    "Booth J, Chiesa R, Irwin A, Standing JF. (2019).",
    "Clinical Pharmacokinetics and Dose Recommendations for Posaconazole",
    "in Infants and Children.",
    "Clin Pharmacokinet 58(1):53-61.",
    "doi:10.1007/s40262-018-0658-1.",
    "Correction (Open Access licence wording only, no model change):",
    "Clin Pharmacokinet 58(1):141, doi:10.1007/s40262-018-0722-x."
  )
  vignette <- "Boonsathorn_2019_posaconazole"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  compartmentData <- list(
    depot = list(analyte = "posaconazole", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "posaconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling fixed a priori, centred on 70 kg: exponent 0.75 on CL/F, 1 on V/F and -0.25 on ka (Boonsathorn 2019 Methods, Population-Pharmacokinetic Modelling; ESM NONMEM $PK). Cohort median 17.8 kg (range 6.05-74.8; Table 1).",
      source_name = "WT"
    ),
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Divides the administered amount to give the dose per body surface area that drives the saturable suspension bioavailability (ESM NONMEM $PK 'DOSEM2 = DOSE / BSA'). The BSA formula used to build the source dataset is not stated in the paper or supplement (unspecified).",
      source_name = "BSA"
    ),
    FORM_TABLET = list(
      description = "Posaconazole formulation of the dose (1 = gastro-resistant delayed-release tablet, 0 = oral suspension)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral suspension; 326 of 338 samples followed a suspension dose, Boonsathorn 2019 Results)",
      notes = "Per-dose-record indicator. Selects the fixed ka (tablet 0.588 1/h, suspension 0.197 1/h) and switches off the suspension-only dose, diarrhoea and PPI effects on bioavailability, so a tablet dose has F = 1. Source column FORM with FORM = 1 the suspension and FORM = 2 the tablet (ESM NONMEM $PK, where THETA(3) 'Ka susp' applies when FORM == 1 and D50 is set only when FORM == 1); FORM_TABLET = FORM - 1.",
      source_name = "FORM"
    ),
    DOSE_POSACONAZOLE_MG = list(
      description = "Posaconazole amount of the current administration (mg)",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = "Per-administration amount (not the daily total), divided by BSA inside the model to give the dose in mg/m^2 that enters the suspension bioavailability F = 1 - D/(D + fdepot_dose50) (Boonsathorn 2019 Methods equation; ESM NONMEM 'IF(AMT>0) DOSE = AMT'). Only read on suspension dose records. Place this column AFTER the event columns (id, time, evid, amt, cmt) in a data frame passed to rxSolve().",
      source_name = "AMT"
    ),
    AE_DIARRHEA = list(
      description = "Diarrhoea present on the day of sampling (1 = diarrhoea, 0 = no diarrhoea)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no diarrhoea)",
      notes = "Time-varying per sampling occasion, recorded from electronic records and case notes irrespective of cause (Boonsathorn 2019 Methods, Patients and Data Collection); present at 20 percent of samples in the PK dataset (Table 1). Acts on suspension bioavailability only: F * (1 + cov_ae_diarrhea_fdepot * AE_DIARRHEA) with cov_ae_diarrhea_fdepot = -0.333. Source column DIARRHOEA coded 1 = no diarrhoea, 2 = diarrhoea (ESM NONMEM $PK comment '; No diarrhoea'); AE_DIARRHEA = DIARRHOEA - 1.",
      source_name = "DIARRHOEA"
    ),
    CONMED_PPI = list(
      description = "Concomitant proton pump inhibitor (1 = on a PPI, 0 = not on a PPI)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (not on a PPI)",
      notes = "Time-varying per sampling occasion (68 percent of samples in the PK dataset were taken while on a PPI, Table 1). Acts on suspension bioavailability only: F * (1 + cov_conmed_ppi_fdepot * CONMED_PPI) with cov_conmed_ppi_fdepot = -0.417. Source column PPI coded 1 = on a PPI, 2 = not on a PPI (ESM NONMEM $PK comment '; Not on PPI'); CONMED_PPI = 2 - PPI.",
      source_name = "PPI"
    )
  )

  covariatesDataExcluded <- list(
    AGE = list(
      description = "Age (as postmenstrual age in a sigmoidal maturation function on CL/F)",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "A sigmoidal postmenstrual-age maturation function on CL/F was tested and gave no improvement in fit (Boonsathorn 2019 Results); the youngest patient was 6 months old. Cohort median 5.7 years (range 0.5-18.5; Table 1).",
      source_name = "AGE"
    ),
    CONMED_H2RA = list(
      description = "Concomitant histamine H2-receptor antagonist",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no H2-receptor antagonist)",
      notes = "Tested on suspension bioavailability in the stepwise covariate search and not retained (Boonsathorn 2019 Methods and Discussion); 32 percent of PK samples (Table 1). The search also tested treatment versus prophylaxis, macrolides, echinocandins, terbinafine, ciclosporin, tacrolimus, mycophenolate, rifamycins, carbamazepine, phenytoin and valaciclovir on bioavailability, and the same comedications on CL/F; none were retained.",
      source_name = "H2"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 117L,
    n_observations = 338L,
    n_studies = 1L,
    age_range = "0.5-18.5 years",
    age_median = "5.7 years",
    weight_range = "6.05-74.8 kg",
    weight_median = "17.8 kg",
    sex_female_pct = 63.2,
    disease_state = "Immunocompromised children receiving posaconazole for prophylaxis or treatment of invasive fungal disease (87 bone marrow transplant, 6 haematology, 17 immunology, 7 other incl. solid organ transplant, gastroenterology and surgical patients)",
    dose_range = "Oral suspension or delayed-release tablet, 32-630 mg per dose (median 200 mg; 84-921 mg/m^2, median 326 mg/m^2), 1-4 doses per day (median 3)",
    regions = "United Kingdom (single tertiary paediatric hospital, Great Ormond Street Hospital, London)",
    co_medication = "Proton pump inhibitor at 68 percent of samples, H2-receptor antagonist at 32 percent; diarrhoea at 20 percent of samples (Table 1)",
    notes = "Retrospective therapeutic drug monitoring data, January 2010 to December 2016; mostly pre-dose troughs, median sample time 6.52 h after dose (range 0.02-24.78). 326 of 338 samples followed a suspension dose. 22 samples below the LLOQ (0.07-0.2 mg/L) were set to LLOQ/2. 43 male / 74 female. Demographics from Boonsathorn 2019 Table 1 (PK patients column)."
  )

  ini({
    # Structural parameters -- final estimates from the ESM NONMEM control
    # stream ('values set to final estimates'), matching Boonsathorn 2019
    # Table 2. Typical values for a 70 kg patient taking a tablet.
    lcl <- log(14.9512); label("Apparent clearance CL/F for a 70 kg patient, tablet reference (L/h)") # ESM $THETA(1) 14.9512; Table 2 'CL/F, L/h' 14.95 (RSE 34.5%)
    lvc <- log(201.68); label("Apparent volume of distribution V/F for a 70 kg patient, tablet reference (L)") # ESM $THETA(2) 201.68; Table 2 'V/F, L' 201.7 (RSE 38.8%)
    lka_susp <- fixed(log(0.197)); label("Absorption rate constant for the oral suspension at 70 kg (1/h)") # ESM $THETA(3) 0.197 FIX 'Ka susp from Ezzet et al'; Table 2 'Ka suspension/h' 0.197 (fixed)
    lka_tablet <- fixed(log(0.588)); label("Absorption rate constant for the tablet at 70 kg (1/h)") # ESM $THETA(4) 0.588 FIX 'Ka tab from Petitcollin et al'; Table 2 'Ka tablet/h' 0.588 (fixed)

    # Allometric exponents fixed a priori (Methods; ESM $PK hard-codes them).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent of WT/70 on CL/F (unitless)") # Methods 'exponents of 0.75, 1 and -0.25 on clearance (CL), central volume and absorption rate constant (Ka) were added a priori'
    cov_wt_vc <- fixed(1); label("Allometric exponent of WT/70 on V/F (unitless)") # Methods, allometric exponent 1 on central volume
    cov_wt_ka <- fixed(-0.25); label("Allometric exponent of WT/70 on ka (unitless)") # Methods, allometric exponent -0.25 on Ka

    # Bioavailability. Tablet is the reference (Ftab fixed to 1, Methods);
    # suspension F = Ftab - D/(D + beta_dose) with D the dose in mg/m^2.
    lfdepot <- fixed(log(1)); label("Apparent tablet bioavailability Ftab, reference (unitless)") # Methods 'F_tab is the apparent tablet bioavailability that was fixed to 1'
    lfdepot_dose50 <- log(99.0449); label("Suspension dose per BSA giving half the tablet bioavailability, beta_dose (mg/m^2)") # ESM $THETA(5) 99.0449 'D50'; Table 2 'beta_dose, mg/m2' 99 (RSE 44.4%)
    cov_ae_diarrhea_fdepot <- -0.332839; label("Fractional change in suspension bioavailability with diarrhoea (unitless)") # ESM $THETA(6) -0.332839 'F1DIARRHOEA1'; Table 2 'theta_D' -0.33 (RSE 28%)
    cov_conmed_ppi_fdepot <- -0.416551; label("Fractional change in suspension bioavailability with a proton pump inhibitor (unitless)") # ESM $THETA(7) -0.416551 'F1PPI1'; Table 2 'theta_P' -0.42 (RSE 14.9%)

    # IIV -- ESM $OMEGA 0.400179 (variance); Table 2 reports 63 %CV = 100*sqrt(0.400179).
    etalcl ~ 0.400179 # ESM $OMEGA 0.400179 'CL'; Table 2 'IIV %CV' 63 (RSE 23.9%)

    # Residual error -- Y = IPRED*(1 + EPS(1)) + EPS(2); ESM $SIGMA entries
    # are variances. Table 2 prints the proportional term as an SD in percent
    # (47.29 = 100*sqrt(0.223604)) but the additive term as the variance
    # rounded to 2 dp (0.02 ~ 0.0162301); the control stream is used.
    propSd <- 0.47287; label("Proportional residual error SD (fraction)") # sqrt(ESM $SIGMA 0.223604); Table 2 'Proportional error, %CV' 47.29
    addSd <- 0.12740; label("Additive residual error SD (mg/L)") # sqrt(ESM $SIGMA 0.0162301); Table 2 'Additive error, mg/L' 0.02 is the rounded variance
  })

  model({
    # Individual PK parameters (ESM NONMEM $PK), allometry centred on 70 kg.
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka_tablet * FORM_TABLET + lka_susp * (1 - FORM_TABLET)) * (WT / 70)^cov_wt_ka
    kel <- cl / vc

    # Bioavailability of the current dose (Methods equation; ESM $PK
    # TVF1 = (1 - DOSF) * F1DIARRHOEA * F1PPI). The dose-per-BSA,
    # diarrhoea and PPI terms apply to the suspension only; a tablet dose
    # has F = Ftab = 1.
    fdepot <- exp(lfdepot)
    fdepot_dose50 <- exp(lfdepot_dose50)
    dose_bsa <- DOSE_POSACONAZOLE_MG / BSA
    f_susp <- (fdepot - dose_bsa / (dose_bsa + fdepot_dose50)) *
      (1 + cov_ae_diarrhea_fdepot * AE_DIARRHEA) *
      (1 + cov_conmed_ppi_fdepot * CONMED_PPI)
    f_dose <- fdepot * FORM_TABLET + f_susp * (1 - FORM_TABLET)

    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central
    f(depot) <- f_dose

    # mg / L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
