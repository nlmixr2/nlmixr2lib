Wu_2026_somatropin <- function() {
  description <- "One-compartment population PK model with parallel first-order (lagged) and zero-order subcutaneous absorption, linked through a three-stage concentration transit chain to an indirect-response IGF-1 model with an additive Emax stimulation of IGF-1 production, for daily subcutaneous somatropin (rhGH) in healthy adult males and children with growth hormone deficiency (Wu 2026)"
  reference <- "Wu W, Gong CX, Mei J, Hou L, Liang Y, Ying YQ, Ye F, Ju GH, Tian HX, Yang N, Qin Y, Ouyang D, Luo X. Precision Dosing for Pediatric Growth Hormone Deficiency With Daily and Weekly Growth Hormone. MedComm (2020). 2026;7:e70945. doi:10.1002/mco2.70945"
  vignette <- "Wu_2026_somatropin"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  # What each ODE state holds. Structure from Figure 1C (Depot -Ka-> Central,
  # zero-order input into Central, CL out of Central) and Figure 2B (Central
  # -> T_N transit chain -> Emax*Cp/(EC50+Cp) -> Kin -> [IGF-1] -> Kout).
  compartmentData <- list(
    depot = list(analyte = "somatropin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "somatropin", units = "mg", specimen = "serum", verified = TRUE),
    effect1 = list(
      analyte = "somatropin (delayed concentration signal)",
      units = "ug/L",
      specimen = "not applicable",
      verified = FALSE
    ),
    effect2 = list(
      analyte = "somatropin (delayed concentration signal)",
      units = "ug/L",
      specimen = "not applicable",
      verified = FALSE
    ),
    effect3 = list(
      analyte = "somatropin (delayed concentration signal)",
      units = "ug/L",
      specimen = "not applicable",
      verified = FALSE
    ),
    igf1 = list(analyte = "insulin-like growth factor 1", units = "ng/mL", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling factor on CL and V (Supplementary Methods 4.1:",
        "'Baseline body weight was incorporated as an allometric scaling",
        "factor for clearance and apparent volume of distribution'). The",
        "exponents and reference weight are not printed (Table S3 carries no",
        "exponent row, so they were not estimated); encoded with the standard",
        "fixed exponents 0.75 (CL) and 1 (V) and a 70 kg reference."
      ),
      source_name = "BW"
    ),
    CHILD = list(
      description = "Child (pediatric GHD) versus adult cohort indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "1 (child with GHD) is the reference of the F1 estimate",
      notes = paste(
        "Table S3 'AGE group on F1' = 0.181. The two PK cohorts are Study 1",
        "(healthy adult males, single dose) and Study 2 (prepubertal children",
        "with GHD, 7 daily doses), so the age group also separates healthy",
        "adults from GHD children. Encoded as F1 = 0.891 * 0.181^(1 - CHILD)",
        "(the NONMEM categorical power form with the adults as the",
        "non-reference group): 0.891 in children, 0.161 in adults."
      ),
      source_name = "AGE group"
    ),
    IGF1_BL = list(
      description = "Baseline (pre-dose) serum IGF-1 concentration",
      units = "ng/mL",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on the IGF-1 baseline EBSL (Table S5",
        "'BIGF1_EBSL' = 0.96), centred at the median (Supplementary Methods",
        "4.3, 'Continuous covariates were modeled using a power function",
        "centered at the median'). The median is not printed; 32.3 ng/mL is",
        "the median of the twelve Study 2 time-zero IGF-1 values digitised by",
        "the maintainers from Figure S4. Only used by the IGF1 output."
      ),
      source_name = "BIGF1"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 21,
    n_studies = 2,
    n_observations = "504 rhGH concentrations (PK); IGF-1 concentrations from the 12 Study 2 children (PK/PD)",
    age_range = "Adults about 20-30 years; children about 5-10 years (Figure 1A; no table of ranges is printed)",
    weight_range = "Adults about 55-65 kg; children about 15-25 kg (Figure 1A)",
    sex_female_pct = NA,
    race_ethnicity = "Chinese (all studies conducted in China)",
    disease_state = "Healthy adult males (Study 1) and prepubertal children with growth hormone deficiency (Study 2)",
    dose_range = paste(
      "Study 1: single subcutaneous 0.067 mg/kg; Study 2: 0.0286 mg/kg",
      "subcutaneously once daily for 7 days (Table S1)."
    ),
    regions = "China",
    notes = paste(
      "PK model: Study 1 (2005L02779; 9 healthy adult males) and Study 2",
      "(NCT01613573; 12 GHD children) with dense sampling (Table S1). The PD",
      "model used the 12 Study 2 children. External PD evaluation used the",
      "rhGH comparator arms of the Phase II (NCT01342146, n = 33) and Phase",
      "III (NCT01495468, n = 110) trials, 0.25 mg/kg/week as 7 daily doses",
      "for 6 months (Tables S1 and S6). Sex split of Studies 1-2 beyond",
      "'adult male' is not reported."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # PK -- Table S3 'Model with full dataset' (final PopPK model).
    # Typical values are for a 70 kg subject (see covariateData$WT).
    # ---------------------------------------------------------------------
    lcl <- log(14.3); label("Apparent clearance CL/F at 70 kg (L/h)")                        # Table S3 'CL, L/h' = 14.3 (RSE 6%)
    lvc <- log(8.4); label("Apparent volume of distribution V/F at 70 kg (L)")              # Table S3 'V1, L' = 8.4 (RSE 28%)
    lka <- log(0.258); label("First-order absorption rate constant (1/h)")                  # Table S3 'KA, 1/h' = 0.258 (RSE 4%)
    ltlag <- log(2.4); label("Lag time of the first-order absorption arm (h)")              # Table S3 'ALAG1, h' = 2.4 (RSE 8%)
    ld2 <- log(14.4); label("Duration of the zero-order absorption arm into central (h)")   # Table S3 'D2, h' = 14.4 (RSE 3%)
    lf_first_order <- log(0.891); label("Fraction of the dose absorbed by the first-order arm, children (fraction)") # Table S3 'F1' = 0.891 (RSE 1%), footnote 1 'Fraction of First-order absorption'
    cov_child_f_first_order <- 0.181; label("Multiplier on the first-order fraction for adults, applied as cov_child_ffo^(1 - CHILD) (unitless)") # Table S3 'AGE group on F1' = 0.181 (RSE 22%)

    cov_wt_cl <- fixed(0.75); label("Allometric exponent of (WT/70) on CL (unitless)")          # Supplementary Methods 4.1 allometric scaling; exponent not printed, standard fixed value
    cov_wt_vc <- fixed(1); label("Allometric exponent of (WT/70) on V (unitless)")              # Supplementary Methods 4.1 allometric scaling; exponent not printed, standard fixed value

    # ---------------------------------------------------------------------
    # PD -- Table S5 'Final model': indirect response with an additive
    # Emax stimulation of the IGF-1 production rate, driven by the rhGH
    # concentration after a three-stage transit chain (Figure 2B).
    # ---------------------------------------------------------------------
    lrbase <- log(30.3); label("Typical baseline IGF-1 concentration EBSL at the median baseline IGF-1 (ng/mL)") # Table S5 'EBSL, ug/L' = 30.3 (RSE 3%)
    cov_igf1_bl_rbase <- 0.96; label("Power exponent of (IGF1_BL/32.3) on EBSL (unitless)")       # Table S5 'BIGF1_EBSL' = 0.96 (RSE 5%)
    lemax <- log(10.2); label("Maximum additive increase in IGF-1 production rate (ng/mL/h)") # Table S5 'EMAX' = 10.2 (RSE 13%; units not printed)
    lec50 <- log(3.4); label("Delayed rhGH concentration giving half of Emax (ug/L)")        # Table S5 'EC50, ug/L' = 3.4 (RSE 53%)
    lkout <- log(0.0365); label("First-order IGF-1 elimination rate constant (1/h)")        # Table S5 'KOUT, 1/h' = 0.0365 (RSE 28%)
    lktr <- log(0.623); label("Transit rate constant of the rhGH-to-IGF-1 delay chain (1/h)") # Table S5 'KTR' = 0.623 (RSE 7%)

    # ---------------------------------------------------------------------
    # IIV (Tables S3 and S5, reported as %). Converted to log-normal
    # variances with omega^2 = log(CV^2 + 1).
    # ---------------------------------------------------------------------
    etalcl ~ log(1 + 0.139^2)   # Table S3 IIV 'CL, %' = 13.9
    etalka ~ log(1 + 0.133^2)   # Table S3 IIV 'KA, %' = 13.3
    etalec50 ~ log(1 + 0.944^2) # Table S5 IIV 'EC50, %' = 94.4
    etalkout ~ log(1 + 0.348^2) # Table S5 IIV 'KOUT, %' = 34.8

    # ---------------------------------------------------------------------
    # Residual error
    # ---------------------------------------------------------------------
    propSd <- 0.5449; label("Proportional residual SD of rhGH (fraction)")           # Table S3 'Prop.error' = 54.49% (RSE 5%)
    addSd <- 0.214; label("Additive residual SD of rhGH (ug/L)")                     # Table S3 'Add.error' = 0.214 (RSE 5%)
    propSd_IGF1 <- 0.132; label("Proportional residual SD of IGF-1 (fraction)")      # Table S5 'Prop.error' = 0.132 (RSE 3%)
  })

  model({
    # Individual PK parameters (allometric scaling on CL and V; Supplementary
    # Methods 4.1).
    cl <- exp(lcl + etalcl) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc) * (WT / 70)^cov_wt_vc
    ka <- exp(lka + etalka)
    tlag <- exp(ltlag)
    d2 <- exp(ld2)

    # Fraction of the dose given to the first-order arm: 0.891 in children,
    # 0.891 * 0.181 in adults (Table S3 'AGE group on F1').
    f_first_order <- exp(lf_first_order) * cov_child_f_first_order^(1 - CHILD)

    kel <- cl / vc

    # Parallel absorption (Figure 1C): every dose is given into BOTH depot
    # and central; f() splits it, alag() delays the first-order arm and
    # dur() turns the central dose into a zero-order input over d2.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - kel * central

    f(depot) <- f_first_order
    alag(depot) <- tlag
    f(central) <- 1 - f_first_order
    dur(central) <- d2

    # mg / L * 1000 = ug/L
    Cc <- central / vc * 1000

    # PD (Table S5 final model; Figure 2B).
    rbase <- exp(lrbase) * (IGF1_BL / 32.3)^cov_igf1_bl_rbase
    emax <- exp(lemax)
    ec50 <- exp(lec50 + etalec50)
    kout <- exp(lkout + etalkout)
    ktr <- exp(lktr)
    kin <- rbase * kout

    # Three-stage transit chain delaying the serum rhGH concentration
    # (Figure 2B, T_N with three stacked boxes).
    d/dt(effect1) <- ktr * (Cc - effect1)
    d/dt(effect2) <- ktr * (effect1 - effect2)
    d/dt(effect3) <- ktr * (effect2 - effect3)

    # Indirect response with an additive Emax stimulation of IGF-1
    # production; IGF-1 starts at its drug-free steady state EBSL.
    d/dt(igf1) <- kin + emax * effect3 / (ec50 + effect3) - kout * igf1
    igf1(0) <- rbase

    IGF1 <- igf1

    Cc ~ add(addSd) + prop(propSd)
    IGF1 ~ prop(propSd_IGF1)
  })
}
