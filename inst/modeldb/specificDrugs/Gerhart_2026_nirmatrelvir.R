Gerhart_2026_nirmatrelvir <- function() {
  description <- "Two-compartment population PK model with first-order absorption for nirmatrelvir coadministered with ritonavir 100 mg (PAXLOVID) across the full range of renal function, including adults with COVID-19 and severe renal impairment on intermittent hemodialysis (Gerhart 2026; the Chan 2023 integrated model updated with four further phase I-III studies and the phase I EPIC-SRI study). Allometric baseline body weight on clearances (fixed 0.75) and volumes (fixed 1) referenced to 70 kg; a breakpoint power model for BSA-normalized creatinine clearance on CL (CL scales with nCLCR below the estimated 70.1 mL/min/1.73 m2 breakpoint and is independent of nCLCR above it); fractional carbamazepine, itraconazole and COVID-19 effects on CL; an additive hemodialysis clearance switched on while a dialysis session is running; a power effect of age on central volume referenced to 45 years; and a relative-bioavailability model combining a dose power function (referenced to 300 mg) with a fractional 150-mg-tablet formulation effect. Combined additive plus proportional residual error with separate proportional magnitudes for the phase I and phase II/III data."
  reference <- paste(
    "Gerhart J, Bramson CR, Goulding M, Shi H, Oladoyinbo O, Chan PLS,",
    "Chime S, Hammond J.",
    "Safety, Pharmacokinetics, and Dose Recommendations for",
    "Nirmatrelvir/Ritonavir in Individuals with Mild to Moderate COVID-19",
    "and Severe Renal Impairment.",
    "Clin Pharmacol Ther. 2026;119:1604-1613. doi:10.1002/cpt.70252",
    sep = " "
  )
  vignette <- "Gerhart_2026_nirmatrelvir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "nirmatrelvir", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "nirmatrelvir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "nirmatrelvir", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling with fixed exponents of 0.75 for clearances and 1",
        "for volumes (Gerhart 2026 Appendix S1, 'Population PK Simulation for",
        "Dosing Recommendations: Methods'). The 70 kg reference is not printed",
        "in Gerhart 2026; it is the reference of the Chan 2023 model the",
        "analysis updates (Chan 2023 Data S1 CLWT = (BBWT/70)**0.75)."
      ),
      source_name = "BBWT"
    ),
    AGE = list(
      description = "Age at baseline",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on central volume V2. The 45-year normalization is not",
        "printed in Gerhart 2026; it is carried from the Chan 2023 model the",
        "analysis updates (Chan 2023 Table 3 and Data S1)."
      ),
      source_name = "AGE"
    ),
    CRCL = list(
      description = paste(
        "Baseline body surface area-normalized creatinine clearance (nCLCR),",
        "a creatinine clearance rescaled to 1.73 m2 of body surface area"
      ),
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL through a breakpoint power model: CL increases with nCLCR",
        "up to the estimated breakpoint of 70.1 mL/min/1.73 m2 and is",
        "independent of nCLCR above it (Appendix S1 Methods; Table S1).",
        "Renal-function categories in the source: normal >= 90, mild 60 to",
        "< 90, moderate 30 to < 60, severe < 30 mL/min/1.73 m2; the",
        "simulated hemodialysis population was assigned 8-15",
        "mL/min/1.73 m2 (Table 4 footnote c)."
      ),
      source_name = "NCLCR"
    ),
    DOSE_NMV_MG = list(
      description = "Nirmatrelvir dose amount associated with the current record",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Drives relative bioavailability as a power function normalized to",
        "300 mg, F1 = (DOSE / 300)^F1power (Table S1 footnote: 'F1power,",
        "exponent of power function for dose effect on F1 with F1 fixed to 1",
        "and dose normalized to 300 mg'). Set to the nirmatrelvir amount in",
        "mg of the dose that opened the current dosing interval, on every",
        "record. The drug-qualified name is used because rxode2 consumes a",
        "data column literally named DOSE."
      ),
      source_name = "DOSE"
    ),
    CONMED_CBZ = list(
      description = "Concomitant carbamazepine (strong CYP3A inducer) coadministration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no carbamazepine)",
      notes = "Fractional increase in CL (Table S1 'Effect of carbamazepine on CL').",
      source_name = "DRUG == 3"
    ),
    CONMED_ITRACONAZOLE = list(
      description = "Concomitant itraconazole (strong CYP3A / P-gp inhibitor) coadministration",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no itraconazole)",
      notes = "Fractional decrease in CL (Table S1 'Effect of itraconazole on CL').",
      source_name = "DRUG == 4"
    ),
    DIS_COVID19 = list(
      description = "Adult with COVID-19 vs phase I participant without COVID-19",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (participant without COVID-19)",
      notes = paste(
        "Fractional decrease in CL (Table S1 'Effect of COVID-19 on CL').",
        "Set to 1 for EPIC-SRI participants, who all had confirmed",
        "SARS-CoV-2 infection, as for the phase II/III patients."
      ),
      source_name = "PTST"
    ),
    FORM_NMV_TAB150 = list(
      description = "Nirmatrelvir 150-mg tablet formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (oral suspension or 100-mg tablet; both carry the F1 = 1 anchor)",
      notes = paste(
        "Fractional change in F1 (Table S1 'Effect of 150-mg tablet on F1').",
        "The marketed 150-mg tablet; set to 1 to reproduce the published",
        "dose-recommendation simulations."
      ),
      source_name = "FFORM == 2"
    ),
    RRT_HEMODIAL_ACTIVE = list(
      description = "Intermittent-hemodialysis session running (time-varying per-session gate)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no dialysis session running; also 0 for every subject not on dialysis)",
      notes = paste(
        "Switches on the additive dialysis clearance CLd (Table S1 'CLd,",
        "L/h'; footnote 'CLd, CL during dialysis'). 1 from the start to the",
        "end of each session, 0 otherwise. The published simulations assume",
        "sessions on Days 1, 3 and 5 starting 4 h after the dose (Table 4",
        "footnote c)."
      ),
      source_name = "HD"
    ),
    STUDY_NMV_PHASE23 = list(
      description = "Observation originates from a phase II/III (sparse-sampling) study",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (phase I, serial-sampling study observation; includes EPIC-SRI)",
      notes = paste(
        "Selects the phase II/III proportional residual magnitude in place of",
        "the phase I magnitude (Appendix S1: 'separate proportional errors for",
        "phase 1 (serial sampling) and phase 2/3 (sparse sampling) data').",
        "EPIC-SRI is a phase I study."
      ),
      source_name = "PROT"
    )
  )

  population <- list(
    species = "human",
    n_subjects = "Not reported for the pooled set; 15 EPIC-SRI participants added to a 12-study pooled analysis",
    n_studies = 13L,
    age_range = "EPIC-SRI 29-84 years",
    age_median = "EPIC-SRI 54.0 years",
    weight_range = "EPIC-SRI 48.2-114.1 kg",
    weight_median = "EPIC-SRI 79.8 kg",
    sex_female_pct = 53.3,
    race_ethnicity = c(White = 73.3, Black = 26.7, HispanicLatino = 40.0),
    disease_state = paste(
      "Pooled phase I healthy, renal- and hepatic-impairment participants and",
      "adults with COVID-19 (EPIC-HR, EPIC-SR, EPIC-PEP); EPIC-SRI enrolled",
      "nonhospitalized adults with mild to moderate COVID-19 and severe renal",
      "impairment (eGFR < 30 mL/min/1.73 m2), 12 on stable intermittent",
      "hemodialysis 3 times weekly and 3 not on hemodialysis"
    ),
    renal_function = paste(
      "Normal renal function through severe renal impairment requiring",
      "intermittent hemodialysis; one EPIC-SRI participant had normal eGFR"
    ),
    co_medication = "All nirmatrelvir doses coadministered with ritonavir 100 mg",
    dose_range = paste(
      "Pooled studies: nirmatrelvir 75-750 mg; EPIC-SRI: 300 mg on Day 1 then",
      "150 mg once daily on Days 2-5, taken after hemodialysis"
    ),
    regions = "EPIC-SRI: 7 sites in the United States; pooled studies multinational",
    notes = paste(
      "Demographics are those of EPIC-SRI (Gerhart 2026 Table 1). The pooled",
      "8-study base is described in Chan 2023; the four further studies are",
      "cited in Appendix S1 references 2-6. Capillary and arterial-port",
      "samples were excluded from the population PK analysis."
    )
  )

  ini({
    # ---- Structural parameters (Table S1, 'Updated Model' Estimate column) ----
    # Reference subject: 70 kg, 45 years, nCLCR >= 70.1 mL/min/1.73 m^2,
    # no carbamazepine or itraconazole, no COVID-19, 300 mg dose, suspension or
    # 100-mg tablet, no dialysis session running.
    lcl <- log(7.08); label("Clearance CL (L/h)")                                       # Table S1: CL = 7.08 L/h (%RSE 3.94)
    lvc <- log(73.6); label("Central volume V2 (L)")                                    # Table S1: V2 = 73.6 L (%RSE 4.14)
    lq <- log(0.547); label("Intercompartmental clearance Q (L/h)")                     # Table S1: Q = 0.547 L/h (%RSE 19.7)
    lvp <- log(9.94); label("Peripheral volume V3 (L)")                                 # Table S1: V3 = 9.94 L (%RSE 20.6)
    lka <- log(1.94); label("First-order absorption rate constant ka (1/h)")            # Table S1: ka = 1.94 1/h (%RSE 14.1)
    lfdepot <- fixed(log(1)); label("Relative bioavailability F1 at 300 mg (fraction)")  # Table S1 Note: 'fixed parameters F1 = 1'
    lcl_hemodialysis <- log(3.08); label("Additive clearance during a hemodialysis session CLd (L/h)") # Table S1: CLd = 3.08 L/h (%RSE 32.7)

    # ---- Allometric scaling on baseline body weight, reference 70 kg ----
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of body weight shared by CL and Q (unitless)") # Appendix S1 Methods: 'fixed exponents (0.75 for clearance and 1 for volumes)'
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight shared by V2 and V3 (unitless)")  # Appendix S1 Methods: 'fixed exponents (0.75 for clearance and 1 for volumes)'

    # ---- Covariate effects (Table S1) ----
    cov_crcl_bp_cl <- 70.1; label("Breakpoint of nCLCR on CL (mL/min/1.73 m^2)")                       # Table S1: nCLCR breakpoint = 70.1 (%RSE 0.0778)
    cov_crcl_cl <- 0.905; label("Power of nCLCR on CL below the breakpoint (unitless)")                # Table S1: nCLCR power < nCLCR breakpoint = 0.905 (%RSE 12.0)
    cov_dose_fdepot <- -0.468; label("Power of dose on relative bioavailability F1, dose normalized to 300 mg (unitless)") # Table S1: F1power = -0.468 (%RSE 8.99)
    cov_cbz_cl <- 0.734; label("Fractional change in CL with concomitant carbamazepine (unitless)")    # Table S1: Effect of carbamazepine on CL = 0.734 (%RSE 29.9)
    cov_itraconazole_cl <- -0.307; label("Fractional change in CL with concomitant itraconazole (unitless)") # Table S1: Effect of itraconazole on CL = -0.307 (%RSE 7.66)
    cov_dis_covid19_cl <- -0.257; label("Fractional change in CL in adults with COVID-19 (unitless)")  # Table S1: Effect of COVID-19 on CL = -0.257 (%RSE 12.2)
    cov_form_nmv_tab150_fdepot <- -0.440; label("Fractional change in F1 for the 150-mg tablet (unitless)") # Table S1: Effect of 150-mg tablet on F1 = -0.440 (%RSE 5.62)
    cov_age_vc <- -0.329; label("Power of age on V2, age normalized to 45 years (unitless)")           # Table S1: Power of age effect on V2 = -0.329 (%RSE 17.7)

    # ---- Interindividual variability ----
    # Table S1 footnote: '%CV ... (computed as sqrt(omega2) x 100%)', so
    # omega^2 = (CV/100)^2 directly.
    etalcl ~ 0.651249 # Table S1: IIV CL = 80.7 %CV -> 0.807^2 (%RSE 6.86; shrinkage 35.3%)
    etalvc ~ 0.139129 # Table S1: IIV V2 = 37.3 %CV -> 0.373^2 (%RSE 19.2; shrinkage 65.6%)
    etalka ~ 3.0625 # Table S1: IIV ka = 175 %CV -> 1.75^2 (%RSE 14.5; shrinkage 43.6%)
    etalvp ~ 0.917764 # Table S1: IIV V3 = 95.8 %CV -> 0.958^2 (%RSE 40.6; shrinkage 88.3%)

    # ---- Residual error ----
    propSd_Cc_phase1 <- 0.343; label("Proportional residual SD for phase I observations (fraction)")      # Table S1: Proportional error phase 1 plasma = 34.3% (%RSE 6.14)
    propSd_Cc_phase23 <- 0.778; label("Proportional residual SD for phase II/III observations (fraction)") # Table S1: Proportional error phase 2/3 plasma = 77.8% (%RSE 4.12)
    addSd <- fixed(10); label("Additive residual SD (ng/mL)")                                         # Table S1 Note: 'additive error = 10 ng/mL for plasma' (fixed)
  })

  model({
    # 1. Derived covariate terms
    wtCl <- (WT / 70)^cov_wt_cl_q
    wtV <- (WT / 70)^cov_wt_vc_vp

    clCov <-
      (1 + cov_cbz_cl * CONMED_CBZ) *
      (1 + cov_itraconazole_cl * CONMED_ITRACONAZOLE) *
      (1 + cov_dis_covid19_cl * DIS_COVID19)

    # Breakpoint model: CL scales as a power of nCLCR below the breakpoint and
    # is flat above it, i.e. the effective nCLCR is capped at the breakpoint.
    crclCl <- (min(CRCL, cov_crcl_bp_cl) / cov_crcl_bp_cl)^cov_crcl_cl

    # 2. Individual parameters
    # Dialysis clearance is added to the body clearance only while a session
    # is running; it carries no IIV and no covariate effect (Table S1).
    cl_hemodialysis <- exp(lcl_hemodialysis)
    cl <- exp(lcl + etalcl) * clCov * crclCl * wtCl + RRT_HEMODIAL_ACTIVE * cl_hemodialysis
    vc <- exp(lvc + etalvc) * (AGE / 45)^cov_age_vc * wtV
    q <- exp(lq) * wtCl
    vp <- exp(lvp + etalvp) * wtV
    ka <- exp(lka + etalka)

    fdepot <-
      exp(lfdepot) *
      (1 + cov_form_nmv_tab150_fdepot * FORM_NMV_TAB150) *
      (DOSE_NMV_MG / 300)^cov_dose_fdepot

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. ODE system
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Bioavailability
    f(depot) <- fdepot

    # 6. Observation and error
    # mg / L * 1000 = ng/mL
    Cc <- central / vc * 1000

    propSd <- propSd_Cc_phase1 * (1 - STUDY_NMV_PHASE23) + propSd_Cc_phase23 * STUDY_NMV_PHASE23
    Cc ~ add(addSd) + prop(propSd)
  })
}
