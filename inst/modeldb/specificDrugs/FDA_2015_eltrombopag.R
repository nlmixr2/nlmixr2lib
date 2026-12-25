FDA_2015_eltrombopag <- function() {
  description <- paste(
    "Two-compartment oral population PK model for eltrombopag in pediatric",
    "patients (ages 1-17 years) with chronic immune thrombocytopenia (ITP)",
    "from the pooled PETIT and PETIT2 trials (N = 168), developed by the",
    "sponsor (Novartis) and reviewed by FDA in NDA 022291 SUPPL-15 (2015).",
    "First-order absorption and linear elimination; power body-weight scaling",
    "(70 kg reference) on CL/F, Q/F, Vc/F, and Vp/F; lower CL/F in females",
    "(20% lower) and East/Southeast Asian patients (30% lower); 29% lower",
    "relative bioavailability for the powder for oral suspension (PfOS)",
    "formulation versus tablets; diagonal IIV on CL/F, Vc/F, and Q/F;",
    "three-occasion IOV on CL/F; and combined proportional plus additive",
    "residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER). Clinical Pharmacology Review, Promacta (eltrombopag",
    "olamine), NDA 022291 SUPPL-15 (Reference ID 3765397; primary reviewer",
    "Jee Eun Lee, Ph.D.; signed 2015-05-26; decision date 2015-06-11).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/22291s015%20eltrombopag%20clinpharm%20bpca.pdf",
    sep = " "
  )
  vignette <- "FDA_2015_eltrombopag"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot       = list(analyte = "eltrombopag", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "eltrombopag", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "eltrombopag", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "FDA NDA 022291 SUPPL-15 Table 9 (p. 18): mean 42.1 kg (SD 22.3,",
        "range 11.0-135 kg). Power scaling normalized to 70 kg with estimated",
        "exponents 0.691 on CL/F and Q/F and 0.791 on Vc/F and Vp/F",
        "(Table 10, p. 20)."
      ),
      source_name        = "BWT"
    ),
    SEXF = list(
      description        = "Female sex indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (male)",
      notes              = paste(
        "FDA NDA 022291 SUPPL-15 Table 9 (p. 18): 86 female (51%), 82 male",
        "(49%). Multiplicative factor on CL/F: 0.796^SEXF (~20% lower CL/F in",
        "females; Table 10, p. 20)."
      ),
      source_name        = "FEM"
    ),
    RACE_ASIAN_EAST_SE = list(
      description        = "East/Southeast Asian ancestry indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (non-East/Southeast Asian; Other)",
      notes              = paste(
        "FDA NDA 022291 SUPPL-15 Table 9 (p. 18): 33 East/Southeast Asian",
        "(20%), 135 Other (80%). Multiplicative factor on CL/F:",
        "0.696^RACE_ASIAN_EAST_SE (~30% lower CL/F in East/Southeast Asian",
        "subjects; Table 10, p. 20)."
      ),
      source_name        = "RACE"
    ),
    FORM_POWDER = list(
      description        = "Powder for oral suspension (PfOS) formulation indicator",
      units              = "(binary)",
      type               = "binary",
      reference_category = "0 (tablet)",
      notes              = paste(
        "FDA NDA 022291 SUPPL-15 Table 10 (p. 20) and Reviewer's comments",
        "(p. 24): PfOS relative bioavailability multiplier is 0.707 (29% lower",
        "relative bioavailability than tablets). In PETIT and PETIT2, PfOS was",
        "administered only to subjects aged 1-5 years and tablets only to",
        "subjects aged 6-17 years, so formulation is confounded with age."
      ),
      source_name        = "PfOS"
    ),
    OCC = list(
      description        = "Occasion index for inter-occasion variability on CL/F (1-3)",
      units              = "(count)",
      type               = "categorical",
      reference_category = NULL,
      notes              = paste(
        "FDA NDA 022291 SUPPL-15 Table 10 (p. 20) reports omega^2_IOV-CL/F =",
        "0.0584 (24.2% CV, 14.1% RSE) with notation Omega4,5,6 indicating 3",
        "occasions sharing one variance. Occasion boundaries are not defined",
        "in the FDA review. Supply an integer 1, 2, or 3 per record (use",
        "OCC = 1 throughout for single-occasion simulation; values outside",
        "1-3 switch IOV off)."
      ),
      source_name        = "OCC"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 168L,
    n_studies      = 2L,
    n_observations = 2607L,
    age_range      = "1.0-17.0 years (mean 9.5, SD 4.3); cohorts: 12-17 y n = 62 (37%), 6-11 y n = 68 (40%), 1-5 y n = 38 (23%)",
    weight_range   = "11.0-135 kg (mean 42.1, SD 22.3)",
    sex_female_pct = 51,
    race_ethnicity = c(EastSoutheastAsian = 20, Other = 80),
    disease_state  = paste(
      "Previously treated pediatric patients (ages 1-17 years) with chronic",
      "immune (idiopathic) thrombocytopenia (ITP); baseline platelet count",
      "mean 14 Gi/L (SD 8, range 1-38 Gi/L); 10/168 (6%) splenectomized;",
      "164/168 (98%) with prior ITP medication."
    ),
    dose_range     = paste(
      "Oral once-daily eltrombopag (tablets 12.5-75 mg for ages 6-17 years;",
      "PfOS oral suspension for ages 1-5 years) titrated to target platelets",
      ">= 50 and < 200 Gi/L (cap 75 mg/day); final dose mean 56.8 mg (SD",
      "20.8, range 7.0-75.0 mg) at median 29 weeks (range 10-69 weeks)."
    ),
    notes          = paste(
      "Pooled PETIT (TRA108062, Phase 2) and PETIT2 (TRA115450, Phase 3)",
      "pediatric chronic ITP trials (Table 9, p. 18). Serial PK at Week 6 in",
      "PETIT (52/168 subjects, 31%) plus sparse visit PK across both trials",
      "(2,607 plasma samples; HPLC-MS/MS, LLOQ 100 ng/mL = 0.1 ug/mL).",
      "Model fitted by the sponsor (Novartis) and confirmed by the FDA",
      "reviewer in NONMEM 7.3 (Section 4.1-4.2, pp. 17-26)."
    )
  )

  ini({
    # Structural PK parameters (Table 10, p. 20; reference: 70 kg non-East/Southeast Asian male on tablet)
    lcl     <- log(0.612);    label("Apparent clearance CL/F at 70 kg reference (L/h)")                   # Table 10, p. 20: Theta1 = 0.612 L/hr (5.54% RSE)
    lvc     <- log(2.74);     label("Apparent central volume V2/F at 70 kg reference (L)")                # Table 10, p. 20: Theta2 = 2.74 L (19.9% RSE)
    lq      <- log(0.716);    label("Apparent intercompartmental clearance Q/F at 70 kg reference (L/h)") # Table 10, p. 20: Theta3 = 0.716 (Table 10 prints '(L)' typo; Section 1.3.1 p. 4 confirms L/hr; 9.76% RSE)
    lvp     <- log(21.5);     label("Apparent peripheral volume V3/F at 70 kg reference (L)")             # Table 10, p. 20: Theta4 = 21.5 (Table 10 prints '(L/hr)' typo; Section 1.3.1 p. 4 confirms L; 7.81% RSE)
    lka     <- log(0.189);    label("First-order absorption rate constant Ka (1/h)")                      # Table 10, p. 20: Theta5 = 0.189 1/hr (9.74% RSE)
    lfdepot <- fixed(log(1)); label("Reference oral bioavailability F1 for tablet formulation (fraction)") # Table 10, p. 20: tablet reference F1 = 1 anchor

    # Covariate effects (Table 10, p. 20)
    e_wt_cl_q               <- 0.691; label("Body-weight power exponent on CL/F and Q/F (unitless)")                           # Table 10, p. 20: Theta6 (BWT~CL/F,Q/F) = 0.691 (11.3% RSE)
    e_wt_vc_vp              <- 0.791; label("Body-weight power exponent on V2/F and V3/F (unitless)")                          # Table 10, p. 20: Theta7 (BWT~V2/F,V3/F) = 0.791 (12.5% RSE)
    e_sexf_cl               <- 0.796; label("Multiplicative factor on CL/F for female sex (unitless)")                         # Table 10, p. 20: Theta8 (FEM~CL/F) = 0.796 (6.54% RSE)
    e_race_asian_east_se_cl <- 0.696; label("Multiplicative factor on CL/F for East/Southeast Asian ancestry (unitless)")      # Table 10, p. 20: Theta9 (RACE~CL/F) = 0.696 (8.22% RSE)
    e_form_powder_fdepot    <- 0.707; label("Relative bioavailability multiplier on F1 for PfOS oral suspension vs tablet (fraction)") # Table 10, p. 20: Theta10 (PfOS~F1) = 0.707 (9.68% RSE)

    # Inter-individual variability (Table 10, p. 20; diagonal omega^2 variances)
    etalcl ~ 0.0920  # Table 10, p. 20: omega^2_CL/F (Omega1) = 0.0920 (30.3% CV, 17.5% RSE)
    etalvc ~ 0.521   # Table 10, p. 20: omega^2_V2/F (Omega2) = 0.521 (72.2% CV, 40.1% RSE)
    etalq  ~ 0.316   # Table 10, p. 20: omega^2_Q/F (Omega3) = 0.316 (56.2% CV, 31.1% RSE)

    # Inter-occasion variability on CL/F across 3 occasions (Table 10, p. 20: Omega4,5,6; SAME shared variance)
    etaiov_lcl_1 ~ 0.0584         # Table 10, p. 20: omega^2_IOV-CL/F (Omega4,5,6) = 0.0584 (24.2% CV, 14.1% RSE)
    etaiov_lcl_2 ~ fixed(0.0584)  # Table 10, p. 20: shared IOV variance on CL/F, occasion 2 (Omega5)
    etaiov_lcl_3 ~ fixed(0.0584)  # Table 10, p. 20: shared IOV variance on CL/F, occasion 3 (Omega6)

    # Combined proportional + additive residual variability (Table 10, p. 20)
    propSd <- 0.321; label("Proportional residual error SD on plasma concentration (fraction)") # Table 10, p. 20: sigma^2_prop = 0.103 (printed CV 32.1%, 2.18% RSE)
    addSd  <- 0.099; label("Additive residual error SD on plasma concentration (ug/mL)")        # Table 10, p. 20: sigma^2_add = 0.0097 (printed SD 0.099 ug/mL, 80.1% RSE)
  })

  model({
    # 1. Occasion indicators for inter-occasion variability on CL/F (3 occasions; Table 10 Omega4,5,6)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_lcl <- oc1 * etaiov_lcl_1 + oc2 * etaiov_lcl_2 + oc3 * etaiov_lcl_3

    # 2. Individual PK parameters (Table 10, p. 20)
    ka     <- exp(lka)
    cl     <- exp(lcl + etalcl + iov_lcl) * (WT / 70)^e_wt_cl_q *
              (e_sexf_cl^SEXF) * (e_race_asian_east_se_cl^RACE_ASIAN_EAST_SE)
    vc     <- exp(lvc + etalvc) * (WT / 70)^e_wt_vc_vp
    q      <- exp(lq  + etalq)  * (WT / 70)^e_wt_cl_q
    vp     <- exp(lvp)          * (WT / 70)^e_wt_vc_vp
    fdepot <- exp(lfdepot) * (e_form_powder_fdepot^FORM_POWDER)

    # 3. Micro-constants for two-compartment disposition
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # 4. ODE system (Figure 6, p. 19: Gut -> central <-> peripheral1)
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # 5. Relative bioavailability applied to oral depot compartment
    f(depot) <- fdepot

    # 6. Plasma eltrombopag concentration (mg / L = ug/mL) and combined residual error
    Cc <- central / vc
    Cc ~ prop(propSd) + add(addSd)
  })
}
