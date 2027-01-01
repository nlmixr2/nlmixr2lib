Xiong_2021_tepotinib <- function() {
  description <- paste(
    "Two-compartment population PK model for oral tepotinib with sequential",
    "zero- then first-order absorption (formulation-specific ka and relative",
    "bioavailability, linear dose effect on bioavailability), linked to a",
    "two-compartment model for the metabolite MSC2571109A formed from parent",
    "clearance, and an indirect-response (inhibition of production) model for",
    "tumour phospho-MET driven by unbound tepotinib concentration, in patients",
    "with advanced solid tumours from the first-in-human trial."
  )
  reference <- paste(
    "Xiong W, Friese-Hamim M, Johne A, Stroh C, Klevesath M, Falchook GS,",
    "Hong DS, Girard P, El Bawab S. Translational pharmacokinetic-",
    "pharmacodynamic modeling of preclinical and clinical data of the oral MET",
    "inhibitor tepotinib to determine the recommended phase II dose.",
    "CPT Pharmacometrics Syst Pharmacol. 2021;10(5):428-440.",
    "doi:10.1002/psp4.12602. PMCID PMC8129711.",
    "PK values from Supplementary Table S3; PD values from Supplementary",
    "Table S1; PD model structure from the Supplementary NONMEM control stream",
    "(turnover model, run010)."
  )
  vignette <- "Xiong_2021_tepotinib"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  covariateData <- list(
    DOSE = list(
      description = "Labelled oral tepotinib dose level at the dose record",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-varying: the dose level of the current dose. Drives only the",
        "linear dose effect on relative bioavailability,",
        "(1 + cov_dose_fdepot / 100 * (DOSE - 500)) (Table S3 footnote: centred",
        "at 500 mg and expressed per 100 mg). The paper does not apply a",
        "salt-to-base correction, so amt is the labelled dose in mg as well.",
        "Studied range 30-1400 mg once daily."
      ),
      source_name = "DOSE"
    ),
    FORM_TEPOTINIB_CF1 = list(
      description = "Tepotinib non-micronised capsule (capsule formulation 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet)",
      notes = paste(
        "Time-varying per dose record. Selects the non-micronised-capsule ka",
        "(0.0878 1/h), relative bioavailability (0.268) and IIV variance on F",
        "(Table S3). Mutually exclusive with FORM_TEPOTINIB_CF2."
      ),
      source_name = "non-micronized capsule"
    ),
    FORM_TEPOTINIB_CF2 = list(
      description = "Tepotinib micronised capsule (capsule formulation 2)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (tablet)",
      notes = paste(
        "Time-varying per dose record. Selects the micronised-capsule ka",
        "(0.235 1/h); relative bioavailability and its IIV are shared with the",
        "tablet (Table S3). Mutually exclusive with FORM_TEPOTINIB_CF1."
      ),
      source_name = "micronized capsule"
    )
  )

  compartmentData <- list(
    depot = list(analyte = "tepotinib", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "tepotinib", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "tepotinib", units = "mg", specimen = "tissue", verified = TRUE),
    central_msc2571109a = list(analyte = "MSC2571109A", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_msc2571109a = list(analyte = "MSC2571109A", units = "mg", specimen = "tissue", verified = TRUE),
    phospho_met = list(
      analyte = "phospho-MET (Y1234-1235) normalised to total MET",
      units = "% of baseline",
      specimen = "tumor",
      verified = TRUE
    )
  )

  paper_specific_compartments <- c("phospho_met")

  population <- list(
    species = "human",
    n_subjects = 149L,
    n_studies = 1L,
    disease_state = "Patients with advanced solid tumours (first-in-human trial NCT01014936).",
    dose_range = paste(
      "Tepotinib 30-1400 mg once daily orally on 21-day cycles (three",
      "dose-escalation regimens R1-R3), given as non-micronised capsules,",
      "micronised capsules or tablets."
    ),
    regions = "United States (first-in-human trial sponsored by Merck KGaA).",
    notes = paste(
      "PK: 2914 tepotinib concentrations from 149 patients (Methods). PD: 13",
      "patients with evaluable paired (pre-treatment and on-treatment) tumour",
      "biopsies with phospho-MET measured by Luminex assay (Supplementary",
      "Methods). Demographics are not tabulated in this paper; they are",
      "reported in the first-in-human trial publication (Falchook 2020, Clin",
      "Cancer Res 26:1237)."
    )
  )

  ini({
    # ---- Tepotinib PK (Supplementary Table S3) ----
    lcl <- log(18.1); label("Apparent clearance CL/F (L/h)") # Table S3 'CL P' = 18.1 L/h (RSE 6.7%)
    lvc <- log(1050); label("Apparent central volume Vc/F (L)") # Table S3 'VC P' = 1050 L (RSE 5.2%)
    lq <- log(2.54); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table S3 'Q P' = 2.54 L/h (RSE 9.4%)
    lvp <- log(767); label("Apparent peripheral volume Vp/F (L)") # Table S3 'VP P' = 767 L (RSE 8.4%)
    lka <- log(0.409); label("First-order absorption rate constant ka, tablet (1/h)") # Table S3 'ka for tablet' = 0.409 1/h (RSE 30.1%)
    lka_cf1 <- log(0.0878); label("First-order absorption rate constant ka, non-micronised capsule (1/h)") # Table S3 'ka for non-micronized capsule' = 0.0878 1/h (RSE 16.1%)
    lka_cf2 <- log(0.235); label("First-order absorption rate constant ka, micronised capsule (1/h)") # Table S3 'ka for micronized capsule' = 0.235 1/h (RSE 16.6%)
    ld1 <- log(3.43); label("Zero-order absorption duration D1 (h)") # Table S3 'D1' = 3.43 h (RSE 11.6%)
    lfdepot <- fixed(log(1)); label("Relative bioavailability F, tablet and micronised capsule (fraction)") # Table S3 'F P for tablet and micronized capsule' = 1.00 (FIX)
    lfdepot_cf1 <- log(0.268); label("Relative bioavailability F, non-micronised capsule (fraction)") # Table S3 'F P for non-micronized capsule' = 0.268 (RSE 16.9%)
    cov_dose_fdepot <- -0.054; label("Linear dose effect on F; fractional change per 100 mg above 500 mg (unitless)") # Table S3 'DOSE covariate on F P' printed 0.054 (centred at 500 mg, per 100 mg); sign negative per Figure 5b dose-exposure (see vignette)

    # ---- MSC2571109A PK (Supplementary Table S3) ----
    lcl_msc2571109a <- log(51.8); label("MSC2571109A apparent clearance (L/h)") # Table S3 'CL M' = 51.8 L/h (RSE 11%)
    lvc_msc2571109a <- log(255); label("MSC2571109A apparent central volume (L)") # Table S3 'VC M' = 255 L (RSE 11%)
    lq_msc2571109a <- log(8.83); label("MSC2571109A apparent inter-compartmental clearance (L/h)") # Table S3 'Q M' = 8.83 L/h (RSE 17%)
    lvp_msc2571109a <- log(7970); label("MSC2571109A apparent peripheral volume (L)") # Table S3 'VP M' = 7970 L (RSE 54%)
    lfm <- fixed(log(1)); label("Fraction of tepotinib clearance forming MSC2571109A (fraction)") # Table S3 'F M' = 1.00 (FIX)

    # ---- Phospho-MET turnover PD (Supplementary Table S1; control stream run010) ----
    lkout <- fixed(log(2.43)); label("Phospho-MET loss rate constant kout (1/h)") # Table S1 'Kout' = 2.43 1/h; control stream THETA(1) 2.43 FIX (preclinical KP-4 estimate)
    hill <- fixed(0.984); label("Hill coefficient of the inhibition function (unitless)") # Table S1 'lambda' = 0.984; control stream THETA(4) 0.984 FIX
    lic50 <- log(0.590); label("Unbound tepotinib concentration at half-maximal inhibition of phospho-MET production IC50 (ng/mL)") # Table S1 'IC50' = 0.590 ng/mL (CV 23.7%); Results: function of the unbound systemic concentration
    imax <- fixed(1); label("Maximum fractional inhibition of phospho-MET production Imax (fraction)") # Results: maximum inhibition fixed to 100%; control stream THETA(2) 1 FIX
    rbase <- fixed(100); label("Baseline phospho-MET level R0; % of baseline (%)") # Table S1 'R0' = 100 (Fixed); control stream KIN = KOUT*100
    fu <- fixed(0.016); label("Fraction of tepotinib unbound in human plasma (fraction)") # Results: protein binding 1.6% unbound in humans (2.9% in mice)

    # ---- IIV. Table S3 '(CV)' column read as omega (SD of the log-normal
    #      random effect), so variance = value^2. ----
    etalcl ~ 0.1849 # Table S3 'IIV CL P' = 0.43 -> 0.43^2
    etald1 ~ 0.497025 # Table S3 'IIV D1' = 0.705 -> 0.705^2
    etalka ~ 0.538756 # Table S3 'IIV ka' = 0.734 -> 0.734^2
    etalfdepot ~ 0.142129 # Table S3 'IIV F P for tablet and micronized capsule' = 0.377 -> 0.377^2
    etalfdepot_cf1 ~ 0.589824 # Table S3 'IIV F P for non-micronized capsule' = 0.768 -> 0.768^2
    etalcl_msc2571109a ~ 0.301401 # Table S3 'IIV CL M' = 0.549 -> 0.549^2
    etalvc_msc2571109a ~ 0.253009 # Table S3 'IIV VC M' = 0.503 -> 0.503^2
    etalfm ~ 0.079524 # Table S3 'IIV F M' = 0.282 -> 0.282^2

    # ---- Residual error ----
    # Table S3 prints 'Proportional residual error' for the joint model and does
    # not state the scale of the concentrations. The supplement's PK-only control
    # streams fit IPRED = LOG(...), but none is given for the joint fit.
    propSd <- 0.411; label("Proportional residual error, tepotinib (fraction)") # Table S3 'Proportional residual error' = 0.411 (single row for the joint model)
    propSd_msc2571109a <- 0.411; label("Proportional residual error, MSC2571109A (fraction)") # Table S3 'Proportional residual error' = 0.411 (single row; applied to both analytes)
    addSd_phospho_met <- fixed(0); label("Additive residual error, phospho-MET; % of baseline; ZERO -- not reported in the source (%)") # control stream run010 estimates a combined error; final value not reported
    propSd_phospho_met <- fixed(0); label("Proportional residual error, phospho-MET; ZERO -- not reported in the source (fraction)") # control stream run010 estimates a combined error; final value not reported
  })

  model({
    # 1. Tepotinib individual parameters. The non-micronised capsule (CF1)
    #    has its own ka, F and IIV variance on F; the micronised capsule (CF2)
    #    has its own ka but shares F and its IIV with the tablet (Table S3).
    cl <- exp(lcl + etalcl)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    ka_form <- exp(lka) * (1 - FORM_TEPOTINIB_CF1 - FORM_TEPOTINIB_CF2) +
      exp(lka_cf1) * FORM_TEPOTINIB_CF1 +
      exp(lka_cf2) * FORM_TEPOTINIB_CF2
    ka <- ka_form * exp(etalka)
    d1 <- exp(ld1 + etald1)
    f_tab <- exp(lfdepot + etalfdepot)
    f_cf1 <- exp(lfdepot_cf1 + etalfdepot_cf1)
    f_form <- f_tab * (1 - FORM_TEPOTINIB_CF1) + f_cf1 * FORM_TEPOTINIB_CF1
    fdepot <- f_form * (1 + cov_dose_fdepot / 100 * (DOSE - 500))

    # 2. MSC2571109A individual parameters
    cl_msc2571109a <- exp(lcl_msc2571109a + etalcl_msc2571109a)
    vc_msc2571109a <- exp(lvc_msc2571109a + etalvc_msc2571109a)
    q_msc2571109a <- exp(lq_msc2571109a)
    vp_msc2571109a <- exp(lvp_msc2571109a)
    fm <- exp(lfm + etalfm)

    # 3. PD parameters
    kout <- exp(lkout)
    ic50 <- exp(lic50)
    kin <- kout * rbase

    # 4. Tepotinib ODEs: the dose enters depot as a zero-order input of
    #    duration d1 (rate = -2), which empties first-order into central.
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. MSC2571109A is formed from parent clearance scaled by fm (amounts in
    #    parent mg, no molecular-weight conversion, as in the control stream).
    d/dt(central_msc2571109a) <- fm * kel * central -
      (cl_msc2571109a / vc_msc2571109a) * central_msc2571109a -
      (q_msc2571109a / vc_msc2571109a) * central_msc2571109a +
      (q_msc2571109a / vp_msc2571109a) * peripheral1_msc2571109a
    d/dt(peripheral1_msc2571109a) <- (q_msc2571109a / vc_msc2571109a) * central_msc2571109a -
      (q_msc2571109a / vp_msc2571109a) * peripheral1_msc2571109a

    dur(depot) <- d1
    f(depot) <- fdepot

    # 6. Concentrations: mg / L x 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_msc2571109a <- 1000 * central_msc2571109a / vc_msc2571109a

    # 7. Tumour phospho-MET turnover: zero-order production inhibited by a
    #    sigmoid Imax function of the unbound concentration, first-order loss.
    Cc_unbound <- fu * Cc
    # Cc_unbound can dip just below zero in the solve, and a fractional hill then gives NaN.
    inhib <- imax * max(Cc_unbound, 0)^hill / (ic50^hill + max(Cc_unbound, 0)^hill)
    phospho_met(0) <- rbase
    d/dt(phospho_met) <- kin * (1 - inhib) - kout * phospho_met

    Cc ~ prop(propSd)
    Cc_msc2571109a ~ prop(propSd_msc2571109a)
    phospho_met ~ add(addSd_phospho_met) + prop(propSd_phospho_met)
  })
}
