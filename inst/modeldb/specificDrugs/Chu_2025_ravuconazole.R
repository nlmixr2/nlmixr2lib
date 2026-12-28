Chu_2025_ravuconazole <- function() {
  description <- paste(
    "Two-compartment population pharmacokinetic model for ravuconazole after",
    "oral fosravuconazole (prodrug) in Sudanese adults with eumycetoma",
    "(Chu 2025, NCT03086226): first-order absorption, Michaelis-Menten",
    "elimination from the central compartment (Km fixed to 4 mg/L), a",
    "1.63-fold increase in relative bioavailability for the three daily",
    "loading doses on study days 1-3, allometric weight scaling of Vmax, Q,",
    "Vc and Vp (exponents fixed to 0.75 and 1, 70 kg reference),",
    "between-subject variability on Vc and Km, between-occasion variability",
    "on bioavailability, and proportional residual error."
  )
  reference <- paste(
    "Chu WY, Fahal AH, Ahmed ES, Bakhiet SM, Bakhiet OE, Fahal LA, Mohamed AA,",
    "Mohamedelamin ESW, Bahar MEN, Attalla HY, Siddig EE, Mhmoud NA, Musa AM,",
    "Oyieko P, Egondi T, Bruggemann RJ, Hata K, Strub-Wourgaft N, Alves F,",
    "Nyaoke BA, Zijlstra EE, Dorlo TPC.",
    "Pharmacokinetics and Pharmacodynamics of Fosravuconazole, Itraconazole,",
    "and Hydroxyitraconazole in Sudanese Patients With Eumycetoma.",
    "J Infect Dis. 2025;232(3):e518-e528.",
    "doi:10.1093/infdis/jiaf279",
    sep = " "
  )
  vignette <- "Chu_2025_eumycetoma"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of Vmax and Q (exponent 0.75) and of Vc and Vp (exponent 1), normalised to 70 kg (Chu 2025 Methods, Population Pharmacokinetic Analysis; Table 2 footnote b).",
      source_name = "body weight"
    ),
    TRTPH_LOADING = list(
      description = "Loading-dose-phase indicator: 1 for the fosravuconazole loading doses on study days 1, 2 and 3; 0 for the day-8 dose and every weekly maintenance dose.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (maintenance dosing, from the day-8 dose onward)",
      notes = "Protocol: NCT03086226 fosravuconazole arms, 200 or 300 mg once daily on days 1-3, then on day 8, then weekly for 12 months (Chu 2025 Methods, Study Design and Medication). Only the value on the dose record matters, because it enters f(depot). The day-8 dose is a maintenance dose: Table 2 footnote c names only days 1, 2 and 3 as loading doses.",
      source_name = "loading dose phase"
    ),
    OCC = list(
      description = "Integer occasion index for between-occasion variability on bioavailability.",
      units = "(count)",
      type = "categorical",
      reference_category = "n/a -- nesting level of the between-occasion random effect",
      notes = "Chu 2025 Methods: 'each sampling day considered as a separate occasion'. Consumed by the ini() nesting 'etaiov_lfdepot ~ ... | OCC', not by a model() expression. rxode2 draws one occasion effect per subject and occasion only when at least one subject carries two or more OCC levels.",
      source_name = "occasion (sampling day)"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "fosravuconazole (oral dose, converted to ravuconazole)",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(analyte = "ravuconazole", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "ravuconazole", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 39L,
    n_studies = 1L,
    age_median = "24.0 years (IQR 20.0-29.0) in the 200 mg arm; 30.0 years (IQR 25.5-37.5) in the 300 mg arm",
    weight_median = "56.3 kg (IQR 51.8-65.6) in the 200 mg arm; 60.0 kg (IQR 55.0-67.0) in the 300 mg arm",
    sex_female_pct = 12.8,
    race_ethnicity = "Sudanese (single-centre trial in Sudan; race not tabulated)",
    disease_state = "Eumycetoma (small-to-medium lesions requiring surgery, mostly Madurella mycetomatis)",
    dose_range = "Oral fosravuconazole 200 mg (n = 20) or 300 mg (n = 19) once daily on days 1-3, then on day 8, then weekly for 12 months, with a full meal; surgery at month 6",
    regions = "Sudan (Mycetoma Research Centre, Soba University Hospital, Khartoum)",
    notes = "Per-protocol population of the randomised double-blind NCT03086226 trial (Chu 2025 Table 1). 544 ravuconazole concentrations; 2 below the LLOQ (0.02 mg/L) were excluded. The sex percentage pools both fosravuconazole arms (16/20 and 18/19 male)."
  )

  ini({
    # Structural parameters, 70 kg reference (Chu 2025 Table 2, 'Fosravuconazole'
    # block; all clearance and volume terms are relative to F, assumed 1).
    lka <- log(0.0796); label("First-order absorption rate constant (1/h)") # Table 2: ka 0.0796 1/h (95% CI .0526-.118)
    lvmax <- log(4.55); label("Maximum Michaelis-Menten elimination rate at 70 kg (mg/h)") # Table 2: Vmax 4.55 mg/h (95% CI 4.21-4.9)
    lkm <- fixed(log(4)); label("Michaelis-Menten constant (mg/L)") # Table 2: Km 4 (fixed) mg/L; Results: fixed after a 2.5-6 mg/L sensitivity analysis
    lvc <- log(20.8); label("Central volume of distribution at 70 kg (L)") # Table 2: Vc 20.8 L (95% CI 12.2-33.3)
    lq <- log(9.03); label("Intercompartmental clearance at 70 kg (L/h)") # Table 2: Q 9.03 L/h (95% CI 6.32-12.8)
    lvp <- log(262); label("Peripheral volume of distribution at 70 kg (L)") # Table 2: Vp 262 L (95% CI 207-332)
    lfdepot <- fixed(log(1)); label("Relative bioavailability of maintenance doses (fraction)") # Methods: 'Relative bioavailability (F) ... were assumed to be 1'

    # Empirical increase in F for the loading doses (study days 1-3).
    cov_trtph_loading_fdepot <- 1.63; label("Fold change in relative bioavailability for the loading doses on days 1-3 (unitless)") # Table 2: 'Fold increase in F during the loading dose phase' 1.63 (95% CI 1.38-1.9); footnote c

    # Allometric exponents, fixed a priori (Methods; Table 2 footnote b).
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on Vmax and Q (unitless)") # Methods: 'Fixed power exponents of 0.75 and 1 were applied to CL and Vd parameters'; Table 2 footnote b applies 0.75 to Vmax
    cov_wt_vc <- fixed(1); label("Allometric exponent on Vc and Vp (unitless)") # Methods: 'Fixed power exponents of 0.75 and 1 were applied to CL and Vd parameters'

    # IIV / IOV: Table 2 reports CV% = sqrt(exp(omega^2) - 1), so
    # omega^2 = log(1 + CV^2).
    etalvc ~ log(1 + 1.90^2) # Table 2: BSV in Vc 190 CV% (95% CI 119-381)
    etalkm ~ log(1 + 0.36^2) # Table 2: BSV in Km 36 CV% (95% CI 26.2-47)
    # A nested variance must be a literal: rxode2 drops a function call such as
    # log() from a `| OCC` variance (log(1 + 0.116^2) would be stored as 1 + 0.116^2).
    etaiov_lfdepot ~ 0.013366 | OCC # = log(1 + 0.116^2); Table 2: BOV in F 11.6 CV% (95% CI 6.29-15.6); one occasion per sampling day

    propSd <- 0.417; label("Proportional residual error (fraction)") # Table 2: Residual proportional error 41.7 CV% (95% CI 38.2-45.7)
  })

  model({
    ref_wt <- 70
    wt_cl <- (WT / ref_wt)^cov_wt_cl
    wt_v <- (WT / ref_wt)^cov_wt_vc

    ka <- exp(lka)
    vmax <- exp(lvmax) * wt_cl
    km <- exp(lkm + etalkm)
    vc <- exp(lvc + etalvc) * wt_v
    q <- exp(lq) * wt_cl
    vp <- exp(lvp) * wt_v

    k12 <- q / vc
    k21 <- q / vp

    Cc <- central / vc

    # Michaelis-Menten elimination, Vmax * C / (Km + C). Figure 2A prints
    # 'CL = Vmax / (Km * Ccentral)'; the Results text and the reported
    # steady-state clearances (0.71 and 0.57 L/h at 60 kg for 200 and 300 mg)
    # follow the standard Km + C form.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - vmax * Cc / (km + Cc) - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    f(depot) <- exp(lfdepot + etaiov_lfdepot) * cov_trtph_loading_fdepot^TRTPH_LOADING

    Cc ~ prop(propSd)
  })
}
