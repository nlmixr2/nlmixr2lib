FDA_2019_entrectinib <- function() {
  description <- paste0(
    "One-compartment population PK model for entrectinib in adult and ",
    "pediatric patients with advanced or metastatic solid tumors (pooled ",
    "Studies RXDX-101-01/STARTRK-1, RXDX-101-02/STARTRK-2, and ",
    "RXDX-101-03/STARTRK-NG; N = 276), fitted by the FDA pharmacometrics ",
    "reviewer using a full-covariate modeling approach and reported in the ",
    "FDA NDA 212726 Multi-disciplinary Review (ROZLYTREK, decision date ",
    "2019-08-15, Section 19.4.2, Table 78). Sequential zero-order (D1 = ",
    "1.83 h; requires rate = -2 on oral dose records) and first-order ",
    "(ka = 1.08 1/h) absorption without lag time, first-order elimination ",
    "(CL/F = 20.5 L/h, V/F = 549 L for a reference 70 kg, 55-year-old, ",
    "male, white, non-Hispanic patient with hemoglobin 12.3 g/dL, normal ",
    "hepatic and renal function, and no CYP3A moderate inhibitor or ",
    "gastric acid-reducing agent), power covariate effects of weight on ",
    "CL/F and V/F and of age and hemoglobin on CL/F, exponential ",
    "categorical covariate effects on CL/F (hepatic impairment, renal ",
    "impairment, sex, moderate CYP3A inhibitor, gastric pH modifier, ",
    "Asian/Black race, Hispanic ethnicity), pediatric F1 relative ",
    "bioavailability factor (0.912), log-normal IIV on CL/F, V/F, ka, F1, ",
    "D1, and additive residual error, and combined additive (167 nM) plus ",
    "proportional (26.8%) residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and",
    "Research. ROZLYTREK (entrectinib) NDA 212726 (ORIG-1),",
    "Multi-disciplinary Review and Evaluation (Section 19.4.2",
    "Pharmacometrics, Table 78, pp. 264-275; FDA reviewer full-covariate",
    "PopPK analysis of 'poppk.xpt'), review completion 2019-08-13,",
    "decision date 2019-08-15.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/451_212726_entrectinib_multidisciplinary_BPCA.pdf",
    sep = " "
  )
  vignette <- "FDA_2019_entrectinib"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "nM"
  )

  compartmentData <- list(
    depot = list(
      analyte = "entrectinib",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "entrectinib",
      units = "mg",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort median 68.2 kg (range 13.3-130.2 kg, Table 77 p. 265;",
        "5th-95th percentiles 42.4-104.8 kg, Figure 32 p. 270). Enters CL/F",
        "and V/F as power functions centered at 70 kg ('for a typical",
        "patient of 70 kg', p. 114; verified against Figure 32)."
      ),
      source_name = "WT"
    ),
    HGB = list(
      description = "Baseline blood hemoglobin concentration",
      units = "g/dL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Enters CL/F as power function (HGB / 12.3)^cov_hgb_cl. Baseline",
        "hemoglobin is omitted from Table 77 and its centering value is",
        "not printed in the review; 12.3 g/dL is back-solved from Figure 32",
        "(p. 270: 5th percentile 9.4 g/dL and 95th percentile 15.2 g/dL)."
      ),
      source_name = "HEMO"
    ),
    AGE = list(
      description = "Age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Cohort median 55 years (range 4-86 years, Table 77 p. 265;",
        "5th-95th percentiles 23-75 years, Figure 32 p. 270). Enters CL/F",
        "as power function (AGE / 55)^cov_age_cl (verified against Figure 32)."
      ),
      source_name = "AGE"
    ),
    SEXF = list(
      description = "Sex indicator; 1 = female, 0 = male",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = paste(
        "Enters CL/F exponentially as exp(cov_sexf_cl * SEXF). Direction",
        "(female vs male) confirmed by Figure 32 (p. 270: 'Female vs Male'",
        "ratio ~0.92, matching exp(-0.0815) = 0.922)."
      ),
      source_name = "CLSEX"
    ),
    HEPIMP_MILD = list(
      description = "Mild hepatic impairment indicator; 1 = mild hepatic impairment, 0 = normal or non-mild",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = paste(
        "Total bilirubin <= 1.5x ULN / NCI ODWG mild hepatic impairment",
        "(N = 41 vs N = 234 normal, Table 77 p. 265 and Section 6.3.1",
        "p. 121). Enters CL/F exponentially as exp(cov_hepimp_mild_cl *",
        "HEPIMP_MILD); confirmed by Figure 32 ('Mild HI vs Normal')."
      ),
      source_name = "CLHEP1"
    ),
    HEPIMP_SEV = list(
      description = "Severe hepatic impairment indicator; 1 = severe hepatic impairment, 0 = normal or non-severe",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal hepatic function)",
      notes = paste(
        "Estimated from the single severe hepatic impairment subject in",
        "the popPK dataset (Table 77 p. 265: Normal N = 234, Mild N = 41,",
        "Moderate N = 0, Severe N = 1). Omitted from Figure 32; FDA",
        "concluded data are insufficient to support dosing recommendations",
        "in moderate or severe hepatic impairment (p. 110, p. 121)."
      ),
      source_name = "CLHEP2"
    ),
    RENALIMP_MILD = list(
      description = "Mild renal impairment indicator; 1 = mild renal impairment (CrCL 60-89 mL/min), 0 = normal or non-mild",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function, CrCL >= 90 mL/min)",
      notes = paste(
        "Cockcroft-Gault CrCL 60-89 mL/min (N = 93 vs N = 156 normal,",
        "Table 77 p. 265 and p. 121). Enters CL/F exponentially as",
        "exp(cov_renalimp_mild_cl * RENALIMP_MILD); confirmed by Figure 32",
        "('Mild RI vs Normal')."
      ),
      source_name = "CLREN1"
    ),
    RENALIMP_MOD = list(
      description = "Moderate renal impairment indicator; 1 = moderate renal impairment (CrCL 30-59 mL/min), 0 = normal or non-moderate",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal renal function, CrCL >= 90 mL/min)",
      notes = paste(
        "Cockcroft-Gault CrCL 30-59 mL/min (N = 26 vs N = 156 normal,",
        "Table 77 p. 265 and p. 121). Enters CL/F exponentially as",
        "exp(cov_renalimp_mod_cl * RENALIMP_MOD); confirmed by Figure 32",
        "('Moderate RI vs Normal')."
      ),
      source_name = "CLREN2"
    ),
    CONMED_CYP3A4_INH_MOD = list(
      description = "Concomitant moderate CYP3A inhibitor indicator; 1 = co-administered, 0 = none",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant moderate CYP3A inhibitor)",
      notes = paste(
        "Enters CL/F exponentially as exp(cov_conmed_cyp3a4_inh_mod_cl *",
        "CONMED_CYP3A4_INH_MOD); confirmed by Figure 32 ('CYP3A moderate",
        "inhibitor administered')."
      ),
      source_name = "CLINHIBIT"
    ),
    CONMED_ARA = list(
      description = "Concomitant gastric acid-reducing / pH-modifying agent indicator; 1 = co-administered, 0 = none",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no concomitant gastric pH-modifying agent)",
      notes = paste(
        "Pooled gastric pH modifiers (acid-reducing agents such as PPIs,",
        "H2RAs, and/or antacids; Figure 32 p. 270 'PH modifier",
        "administered', p. 269 'pH modifiers'). Enters CL/F exponentially",
        "as exp(cov_conmed_ara_cl * CONMED_ARA)."
      ),
      source_name = "CLPH"
    ),
    RACE_ASIAN = list(
      description = "Asian race indicator; 1 = Asian, 0 = non-Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / non-Asian reference)",
      notes = paste(
        "N = 78 Asian vs N = 166 White (Table 77 p. 265). Enters CL/F",
        "exponentially as exp(cov_race_asian_cl * RACE_ASIAN); confirmed by",
        "Figure 32 ('Aisan [sic] vs White')."
      ),
      source_name = "CLASIA"
    ),
    RACE_BLACK = list(
      description = "Black or African American race indicator; 1 = Black, 0 = non-Black",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (White / non-Black reference)",
      notes = paste(
        "N = 14 Black vs N = 166 White (Table 77 p. 265). Enters CL/F",
        "exponentially as exp(cov_race_black_cl * RACE_BLACK); confirmed by",
        "p. 269 prose ('28% (90% CI: 10%, 42%) lower than the white",
        "patients', matching 1 - exp(-0.329) = 28.0%) and Figure 32."
      ),
      source_name = "CLBLACK"
    ),
    RACE_HISPANIC = list(
      description = "Hispanic or Latino ethnicity indicator; 1 = Hispanic or Latino, 0 = non-Hispanic",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (Not Hispanic or Latino)",
      notes = paste(
        "Reported as ethnicity in Table 77 (p. 265: Hispanic or Latino",
        "N = 9, Not Hispanic or Latino N = 245, Missing N = 22). Enters",
        "CL/F exponentially as exp(cov_race_hispanic_cl * RACE_HISPANIC);",
        "confirmed by Figure 32 ('Hispanic vs Non Hispanic')."
      ),
      source_name = "CLHISPANIC"
    ),
    FORM_ENTRECTINIB_F1_PED = list(
      description = "Pediatric entrectinib F1 capsule formulation indicator; 1 = pediatric patient in Study RXDX-101-03 receiving F1 formulation, 0 = adult (any formulation) or F2A/F2B/F06 formulation",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (F2A/F2B/F06 formulation, or adult on F1 where relative F1 = 1)",
      notes = paste(
        "Relative bioavailability of F1 vs F2A was fixed to 1 in adults and",
        "estimated at 0.912 in pediatric patients in Study RXDX-101-03",
        "(p. 266 prose and Table 78). Set to 0 for adult simulations and",
        "for commercial F06 capsules."
      ),
      source_name = "F1 formulation on F1 in pediatrics"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 276L,
    n_studies = 3L,
    age_range = "4-86 years (pediatrics: <6 y N=1, 6-<12 y N=9, 12-<18 y N=7)",
    age_median = "55 years",
    weight_range = "13.3-130.2 kg",
    weight_median = "68.2 kg",
    bsa_range = "0.59-2.58 m^2",
    bsa_median = "1.78 m^2",
    race_ethnicity = c(
      White = 60.1,
      Asian = 28.3,
      Black = 5.1,
      Other = 0.7,
      Missing = 5.8
    ),
    ethnicity = c(
      Hispanic_Latino = 3.3,
      Not_Hispanic_Latino = 88.8,
      Missing = 8.0
    ),
    hepatic_function = "Normal N=234, Mild N=41, Moderate N=0, Severe N=1",
    renal_function = "Normal (CrCL > 90 mL/min) N=156, Mild (60 < CrCL < 90 mL/min) N=93, Moderate (30 < CrCL < 60 mL/min) N=26",
    disease_state = "Adult and pediatric patients with advanced or metastatic solid tumors",
    dose_range = paste(
      "Adults: 600 mg oral QD (studied 200-800 mg QD); pediatrics",
      "(RXDX-101-03): 400-750 mg/m^2 oral QD; formulations F1 (N=68),",
      "F2A or F2B (N=207), F1 and F2A (N=1)"
    ),
    notes = paste(
      "Pooled PopPK dataset ('poppk.xpt') from Studies RXDX-101-01 /",
      "STARTRK-1 (N = 57), RXDX-101-02 / STARTRK-2 (N = 203), and",
      "RXDX-101-03 / STARTRK-NG (N = 16); FDA NDA 212726 Review Section",
      "19.4.2, Table 77 (p. 265) and Table 78 (pp. 266-267). Overall sex",
      "distribution is not printed in Table 77 (the overlapping N = 263",
      "exposure-safety dataset in Table 81 is 54.8% female). Molecular",
      "weight of entrectinib = 560.64 g/mol (pp. 29, 41; 560.65 g/mol in",
      "Table 82 p. 293)."
    )
  )

  ini({
    # ------------------------------------------------------------------
    # Structural PK parameters. FDA NDA 212726 Review, Section 19.4.2,
    # Table 78 (pp. 266-267; Reviewer's Analysis based on 'poppk.xpt').
    # One-compartment model with sequential zero-order (D1) and
    # first-order (KA) absorption without lag time.
    # ------------------------------------------------------------------
    lcl     <- log(20.5);     label("Typical apparent clearance CL/F for a 70 kg reference patient (L/h)")                    # Table 78 (p. 266) 'CL (L/h)' = 20.5 (bootstrap median 20.4, CV 5.3%, CI 18.4-22.2)
    lvc     <- log(549);      label("Typical apparent volume of distribution V/F for a 70 kg reference patient (L)")          # Table 78 (p. 266) 'V (L)' = 549 (bootstrap median 549, CV 3.6%, CI 519-583)
    lka     <- log(1.08);     label("First-order oral absorption rate constant KA (1/h)")                                     # Table 78 (p. 266) 'KA' = 1.08 (bootstrap median 1.2, CV 18.2%, CI 0.917-1.65)
    lfdepot <- fixed(log(1)); label("Reference oral bioavailability F1 for F2A/F2B/F06 or adult F1 formulation (fraction)")   # Table 78 (p. 266) 'F1' = 1* (structural reference anchor)
    ld1     <- log(1.83);     label("Zero-order absorption duration D1 into depot (h)")                                       # Table 78 (p. 266) 'D1' = 1.83 (bootstrap median 2.05, CV 11.6%, CI 1.69-2.45)

    # Pediatric F1 formulation relative bioavailability multiplier
    cov_form_entrectinib_f1_ped_fdepot <- 0.912; label("Relative bioavailability multiplier for F1 formulation in pediatric patients (fraction)") # Table 78 (p. 266) 'F1 formulation on F1 in pediatrics' = 0.912 (bootstrap median 0.912, CV 4.7%, CI 0.844-0.983)

    # ------------------------------------------------------------------
    # Continuous covariate power exponents (Table 78, pp. 266-267).
    # Verified against Figure 32 forest plot (p. 270).
    # ------------------------------------------------------------------
    cov_wt_cl  <- 0.348;   label("Power exponent of body weight (WT/70 kg) on CL/F (unitless)")          # Table 78 (p. 266) 'M his' (typographical label for CLWEIGHT; p. 266 prose states 'estimated power coefficient of weight on CL were 0.348') = 0.348 (bootstrap median 0.349, CV 32.0%, CI 0.167-0.538)
    cov_hgb_cl <- 0.162;   label("Power exponent of hemoglobin (HGB/12.3 g/dL) on CL/F (unitless)")      # Table 78 (p. 266) 'CLHEMO' = 0.162 (bootstrap median 0.186, CV 87.6%, CI -0.0642 to 0.471); centering 12.3 g/dL back-solved from Figure 32 (p. 270)
    cov_age_cl <- -0.0867; label("Power exponent of age (AGE/55 years) on CL/F (unitless)")              # Table 78 (p. 267) 'CLAGE' = -0.0867 (bootstrap median -0.0885, CV -72.9%, CI -0.195 to 0.0165)
    cov_wt_vc  <- 0.714;   label("Power exponent of body weight (WT/70 kg) on V/F (unitless)")           # Table 78 (p. 267) 'VWEIGHT' = 0.714 (bootstrap median 0.721, CV 12.4%, CI 0.56-0.859)

    # ------------------------------------------------------------------
    # Categorical covariate log-multipliers on CL/F (Table 78, p. 267).
    # Exponential form exp(e * IND) confirmed by p. 269 prose and
    # Figure 32 (p. 270).
    # ------------------------------------------------------------------
    cov_hepimp_mild_cl           <- 0.0181;  label("Log-multiplier of mild hepatic impairment on CL/F (unitless)")                  # Table 78 (p. 267) 'CLHEP1' = 0.0181 (bootstrap median 0.0221, CV 308.4%, CI -0.0921 to 0.146)
    cov_hepimp_sev_cl            <- 0.61;    label("Log-multiplier of severe hepatic impairment on CL/F (unitless)")                # Table 78 (p. 267) 'CLHEP2' = 0.61 (bootstrap median 0.61, CV 14.0%, CI 0.483-0.785; N = 1 severe HI, N = 0 moderate HI in Table 77)
    cov_renalimp_mild_cl         <- -0.0255; label("Log-multiplier of mild renal impairment on CL/F (unitless)")                    # Table 78 (p. 267) 'CLREN1' = -0.0255 (bootstrap median -0.026, CV -201.7%, CI -0.114 to 0.0634)
    cov_sexf_cl                  <- -0.0917; label("Log-multiplier of female sex vs male on CL/F (unitless)")                       # Table 78 (p. 267) 'CLSEX' = -0.0917 (bootstrap median -0.0815, CV -61.2%, CI -0.164 to 0.00122)
    cov_conmed_cyp3a4_inh_mod_cl <- -0.168;  label("Log-multiplier of concomitant moderate CYP3A inhibitor on CL/F (unitless)")     # Table 78 (p. 267) 'CLINHIBIT' = -0.168 (bootstrap median -0.167, CV -41.7%, CI -0.248 to -0.0431)
    cov_conmed_ara_cl            <- -0.0365; label("Log-multiplier of concomitant gastric acid-reducing agent on CL/F (unitless)")  # Table 78 (p. 267) 'CLPH' = -0.0365 (bootstrap median -0.0352, CV -111.6%, CI -0.101 to 0.0275)
    cov_race_asian_cl            <- 0.0206;  label("Log-multiplier of Asian race vs White on CL/F (unitless)")                      # Table 78 (p. 267) 'CLASIA' = 0.0206 (bootstrap median 0.0155, CV 341.8%, CI -0.0698 to 0.0991)
    cov_race_black_cl            <- -0.323;  label("Log-multiplier of Black race vs White on CL/F (unitless)")                      # Table 78 (p. 267) 'CLBLACK' = -0.323 (bootstrap median -0.329, CV -38.6%, CI -0.544 to -0.105)
    cov_race_hispanic_cl         <- 0.177;   label("Log-multiplier of Hispanic ethnicity vs non-Hispanic on CL/F (unitless)")       # Table 78 (p. 267) 'CLHISPANIC' = 0.177 (bootstrap median 0.186, CV 96.9%, CI -0.0866 to 0.454)
    cov_renalimp_mod_cl          <- 0.0329;  label("Log-multiplier of moderate renal impairment on CL/F (unitless)")                # Table 78 (p. 267) 'CLREN2' = 0.0329 (bootstrap median 0.0277, CV 297.6%, CI -0.114 to 0.175)

    # ------------------------------------------------------------------
    # Inter-individual variability variances (omega^2; Table 78, p. 267).
    # ------------------------------------------------------------------
    etalcl     ~ 0.0492 # Table 78 (p. 267) 'IIV CL' = 0.0492 (bootstrap median 0.0434, CV 26.7%, CI 0.0245-0.062)
    etalvc     ~ 0.0686 # Table 78 (p. 267) 'IIV V' = 0.0686 (bootstrap median 0.0698, CV 28.7%, CI 0.0393-0.105)
    etalka     ~ 0.494  # Table 78 (p. 267) 'IIV KA' = 0.494 (bootstrap median 0.531, CV 30.5%, CI 0.298-0.815)
    etalfdepot ~ 0.0938 # Table 78 (p. 267) 'IIV F1' = 0.0938 (bootstrap median 0.0903, CV 15.5%, CI 0.0705-0.115)
    etald1     ~ 0.551  # Table 78 (p. 267) 'IIV D1' = 0.551 (bootstrap median 0.504, CV 23.4%, CI 0.346-0.748)
    etaaddSd   ~ 0.687  # Table 78 (p. 267) 'IIV RV additive' = 0.687 (bootstrap median 0.687, CV 17.1%, CI 0.517-0.913)

    # ------------------------------------------------------------------
    # Combined additive and proportional residual error (Table 78, p. 266).
    # ------------------------------------------------------------------
    addSd  <- 167;   label("Additive residual error SD on entrectinib plasma concentration (nM)")           # Table 78 (p. 266) 'ADD' = 167 (bootstrap median 169, CV 10.0%, CI 145-201)
    propSd <- 0.268; label("Proportional residual error SD on entrectinib plasma concentration (fraction)") # Table 78 (p. 266) 'PROP' = 0.268 (bootstrap median 0.264, CV 4.5%, CI 0.244-0.283)
  })

  model({
    # 1. Derived covariate multipliers on CL/F
    cl_cov_cont <- (WT / 70)^cov_wt_cl *
      (HGB / 12.3)^cov_hgb_cl *
      (AGE / 55)^cov_age_cl

    cl_cov_cat <- exp(
      cov_hepimp_mild_cl * HEPIMP_MILD +
        cov_hepimp_sev_cl * HEPIMP_SEV +
        cov_renalimp_mild_cl * RENALIMP_MILD +
        cov_renalimp_mod_cl * RENALIMP_MOD +
        cov_sexf_cl * SEXF +
        cov_conmed_cyp3a4_inh_mod_cl * CONMED_CYP3A4_INH_MOD +
        cov_conmed_ara_cl * CONMED_ARA +
        cov_race_asian_cl * RACE_ASIAN +
        cov_race_black_cl * RACE_BLACK +
        cov_race_hispanic_cl * RACE_HISPANIC
    )

    # 2. Individual PK parameters
    cl     <- exp(lcl + etalcl) * cl_cov_cont * cl_cov_cat
    vc     <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    ka     <- exp(lka + etalka)
    d1     <- exp(ld1 + etald1)
    fdepot <- exp(lfdepot + etalfdepot) * cov_form_entrectinib_f1_ped_fdepot^FORM_ENTRECTINIB_F1_PED

    # 3. Micro-constant
    kel <- cl / vc

    # 4. One-compartment ODE with sequential zero-order (D1) and first-order (ka) absorption
    # Oral dose records must carry rate = -2 so rxode2 uses dur(depot) = d1.
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Bioavailability and zero-order input duration on depot
    f(depot)   <- fdepot
    dur(depot) <- d1

    # 6. Plasma concentration in nM (dose in mg, vc in L, MW = 560.64 g/mol:
    #    1 mg/L = (1e6 / 560.64) nmol/L = 1783.676 nM)
    Cc <- (central / vc) * (1e6 / 560.64)
    addSd_i <- addSd * exp(etaaddSd)
    Cc ~ add(addSd_i) + prop(propSd)
  })
}
