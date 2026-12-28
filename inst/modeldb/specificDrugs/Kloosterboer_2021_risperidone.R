Kloosterboer_2021_risperidone <- function() {
  description <- paste(
    "Joint parent-metabolite population pharmacokinetic model for oral",
    "risperidone and 9-hydroxyrisperidone in children and adolescents",
    "(6-18 years) with autism spectrum disorder (Kloosterboer 2021).",
    "Two-compartment disposition for risperidone with absorption lag time",
    "and first-order absorption, combined with a one-compartment model for",
    "9-hydroxyrisperidone (corrected to risperidone molecular-weight",
    "equivalents); all parent clearance enters the metabolite compartment",
    "with the unidentifiable fraction metabolized absorbed into apparent",
    "metabolite volume and clearance. All clearances and volumes scale",
    "allometrically with body weight referenced to 70 kg at fixed exponents",
    "0.75 and 1. Inter-patient variability on parent CL/F (80% CV) and",
    "metabolite CLm/F (28% CV). Proportional residual error for risperidone",
    "and combined additive plus proportional residual error for",
    "9-hydroxyrisperidone, each with an extra variance component for",
    "dried-blood-spot samples pre-converted to estimated plasma concentrations."
  )
  reference <- paste(
    "Kloosterboer SM, de Winter BCM, Reichart CG, Kouijzer MEJ, de Kroon MMJ,",
    "van Daalen E, Ester WA, Rieken R, Dieleman GC, van Altena D, Bartelds B,",
    "van Schaik RHN, Nasserinejad K, Hillegers MHJ, van Gelder T, Dierckx B,",
    "Koch BCP (2021). Risperidone plasma concentrations are associated with",
    "side effects and effectiveness in children and adolescents with autism",
    "spectrum disorder. Br J Clin Pharmacol 87(3):1069-1081.",
    "doi:10.1111/bcp.14465"
  )
  vignette <- "Kloosterboer_2021_risperidone"
  units <- list(time = "h", dosing = "mg", concentration = "ug/L")

  compartmentData <- list(
    depot = list(analyte = "risperidone", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "risperidone", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "risperidone", units = "mg", specimen = "tissue", verified = TRUE),
    central_9oh = list(analyte = "9-hydroxyrisperidone", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight; allometric scaling of CL/F, Q/F, and CLm/F (exponent 0.75) and Vc/F, Vp/F, and Vcm/F (exponent 1), referenced to 70 kg",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Kloosterboer 2021 Table 2 footnote a and Covariate analysis: fixed",
        "allometric exponents 0.75 for CL and Q and 1 for V, with typical",
        "parameters reported per 70 kg. Baseline cohort median 32.4 kg",
        "(IQR 18.3; Table 1). Body weight was measured at each study visit",
        "(time-varying allowed)."
      ),
      source_name = "bodyweight"
    ),
    SAMPLE_DBS = list(
      description = "Dried-blood-spot sample indicator: 1 = DBS (pre-converted to estimated plasma concentration), 0 = venous plasma",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (venous plasma)",
      notes = paste(
        "Per-sample. DBS concentrations were converted to hematocrit-corrected",
        "estimated plasma concentrations prior to NONMEM modelling using",
        "EPC_risp = DBS / (1 - ht) / 1.120 and EPC_9oh = DBS / (1 - ht) / 0.996",
        "(Methods 'Drug concentration measurement'). Affects residual error",
        "only: adds extra proportional error (0.27) for risperidone and extra",
        "additive error (0.26 ug/L) for 9-hydroxyrisperidone in variance",
        "(Supporting Information Table S1)."
      ),
      source_name = "sampling method (DBS vs venipuncture)"
    )
  )

  covariatesDataExcluded <- list(
    SEXF = list(
      description = "Biological sex (1 = female, 0 = male)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Screened in covariate analysis; not retained after backward elimination (p < 0.001; Covariate analysis). Cohort was 76.2% male (Table 1).",
      source_name = "sex"
    ),
    AGE = list(
      description = "Subject age",
      units = "years",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis; not retained after backward elimination. Cohort inclusion 6-18 years, median 9.7 years (IQR 5.3; Table 1).",
      source_name = "age"
    ),
    HT = list(
      description = "Body height",
      units = "m",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis; not retained. Baseline median 1.42 m (IQR 0.34; Table 1).",
      source_name = "height"
    ),
    BMI = list(
      description = "Body mass index",
      units = "kg/m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis; not retained. Baseline median 16.18 kg/m^2 (IQR 4.06; Table 1).",
      source_name = "BMI"
    ),
    HCT = list(
      description = "Hematocrit",
      units = "L/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Used to pre-convert DBS concentrations to estimated plasma concentrations (median 0.40 L/L, IQR 0.08); screened as a PK covariate and not retained.",
      source_name = "haematocrit"
    ),
    CREAT = list(
      description = "Serum creatinine",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as renal-function covariate; not retained after backward elimination.",
      source_name = "creatinine"
    ),
    BUN = list(
      description = "Blood urea / urea nitrogen",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as renal-function covariate ('ureum'); not retained after backward elimination.",
      source_name = "ureum"
    ),
    ALB = list(
      description = "Serum albumin",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened in covariate analysis; not retained.",
      source_name = "albumin"
    ),
    AST = list(
      description = "Aspartate aminotransferase",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as liver-function covariate ('ASAT'); not retained.",
      source_name = "ASAT"
    ),
    ALT = list(
      description = "Alanine aminotransferase",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as liver-function covariate ('ALAT'); not retained.",
      source_name = "ALAT"
    ),
    GGT = list(
      description = "Gamma-glutamyltransferase",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as liver-function covariate ('GGT'); not retained.",
      source_name = "GGT"
    ),
    ALP = list(
      description = "Alkaline phosphatase",
      units = "not stated",
      type = "continuous",
      reference_category = NULL,
      notes = "Screened as liver-function covariate ('AF'); not retained.",
      source_name = "AF"
    ),
    SMOKE = list(
      description = "Smoking status indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-smoker)",
      notes = "Screened in covariate analysis; not retained.",
      source_name = "smoking"
    ),
    CYP2D6_IM = list(
      description = "CYP2D6 intermediate-metabolizer phenotype indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (normal metabolizer)",
      notes = "Screened in covariate analysis; not retained (Discussion notes absence of CYP2D6 poor metabolizers in the sample: 0 PM, 27 IM, 14 NM, 1 unknown; Table 1).",
      source_name = "CYP2D6 genotype"
    ),
    SNP_CYP3A4_RS35599367 = list(
      description = "CYP3A4*22 (rs35599367) reduced-function allele carrier indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (*1/*1 normal metabolizer)",
      notes = "Screened in covariate analysis; not retained (1 *22/*22, 6 *1/*22, 34 *1/*1, 1 unknown; Table 1).",
      source_name = "CYP3A4 genotype"
    ),
    CYP3A5_EXPR = list(
      description = "CYP3A5 expressor status (at least one *1 allele)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-expressor, *3/*3 or *3/*6)",
      notes = "Screened in covariate analysis; not retained (8 expressors, 33 non-expressors, 1 unknown; Table 1).",
      source_name = "CYP3A5 genotype"
    ),
    SNP_ABCB1_RS1045642_HOM = list(
      description = "ABCB1 3435C>T (rs1045642) homozygous 3435TT indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (3435CT or 3435CC)",
      notes = "Screened in covariate analysis; not retained (14 3435TT, 27 3435CT/CC, 1 unknown; Table 1).",
      source_name = "P-glycoprotein (ABCB1) 3435C>T genotype"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 42L,
    n_studies = 1L,
    n_observations = paste(
      "205 risperidone and 205 9-hydroxyrisperidone concentrations",
      "(133 dried blood spot and 72 venous plasma samples; 21 additional",
      "DBS samples were excluded for insufficient quality)"
    ),
    age_range = "6-18 years (inclusion criteria; median 9.7, IQR 5.3; Table 1)",
    age_median = "9.7 years (IQR 5.3; Table 1)",
    weight_range = "median 32.4 kg, IQR 18.3 (range not reported; Table 1)",
    weight_median = "32.4 kg (IQR 18.3; Table 1)",
    sex_female_pct = 23.8,
    race_ethnicity = c(
      `Both parents Dutch origin` = 78.6,
      Other = 19.0,
      Unknown = 2.3
    ),
    disease_state = paste(
      "Children and adolescents (6-18 years) with autism spectrum disorder",
      "(DSM-IV or DSM-5) receiving risperidone for irritability; 64.3% had",
      "comorbid psychiatric disorders (ADHD 52.4%, oppositional defiant",
      "disorder 11.9%, mood disorder 7.1%, PTSD 4.8%, anxiety disorder 2.4%)."
    ),
    dose_range = paste(
      "Oral risperidone tablet (73.8%) or oral solution (26.2%) in flexible",
      "clinician-prescribed dosing schemes; median (IQR) daily dose at end",
      "of follow-up 1.0 (0.5) mg and 0.02 (0.02) mg/kg"
    ),
    regions = paste(
      "Netherlands (seven centres in the south-west Netherlands: two",
      "academic tertiary care centres and five psychiatric secondary care",
      "centres; Netherlands Trial Register 6050)"
    ),
    pharmacogenetics = paste(
      "CYP2D6: 0% PM, 64.3% IM (n = 27), 33.3% NM (n = 14), 2.4% unknown;",
      "CYP3A4: 2.4% PM (n = 1), 14.3% IM (n = 6), 81.0% NM (n = 34);",
      "CYP3A5: 19.0% expressor (n = 8), 78.6% non-expressor (n = 33);",
      "ABCB1 3435C>T: 33.3% TT (n = 14), 64.3% CT/CC (n = 27) (Table 1)"
    ),
    notes = paste(
      "Prospective 24-week multicenter observational cohort (31 initiating",
      "risperidone at study start, 11 already on risperidone; median",
      "follow-up since initiation 5.7 months, IQR 4.8). Three random samples",
      "collected on two separate days (>= 1 h apart) via venipuncture or DBS",
      "(pre-converted to hematocrit-corrected estimated plasma concentrations;",
      "median hematocrit 0.40 L/L, IQR 0.08). 9-hydroxyrisperidone",
      "concentrations were corrected for the molecular weight of risperidone",
      "prior to NONMEM modelling. Table 1 lists baseline demographics."
    )
  )

  ini({
    # Structural PK parameters referenced to 70 kg body weight (Table 2)
    ltlag <- log(0.42); label("Absorption lag time (h)") # Table 2, 't lag (h)' = 0.42; bootstrap median 0.42 (90th percentile 0.40-0.50)
    lka <- log(18.6); label("First-order absorption rate constant (1/h)") # Table 2, 'K a' = 18.6 (printed as L/h, typo for 1/h); bootstrap median 34.2 (90th percentile 4.0-2587.1)
    lvc <- log(107); label("Apparent central volume of risperidone Vc/F at 70 kg (L)") # Table 2, 'V c/F (L/70 kg)' = 107; bootstrap median 107.2 (90th percentile 85.5-142.1)
    lvp <- log(46.2); label("Apparent peripheral volume of risperidone Vp/F at 70 kg (L)") # Table 2, 'V p/F (L/70 kg)' = 46.2; bootstrap median 426.3 (90th percentile 39.1-9671.2)
    lq <- log(3.31); label("Apparent intercompartmental clearance of risperidone Q/F at 70 kg (L/h)") # Table 2, 'Q/F (L/h/70 kg)' = 3.31; bootstrap median 4.4 (90th percentile 1.6-14.7)
    lcl <- log(23.9); label("Apparent clearance of risperidone CL/F at 70 kg (L/h)") # Table 2, 'CL/F (L/h/70 kg)' = 23.9; bootstrap median 24.2 (90th percentile 19.5-32.1)
    lvc_9oh <- log(111); label("Apparent central volume of 9-hydroxyrisperidone Vcm/F at 70 kg (L)") # Table 2, 'V CM/F (L/70 kg)' = 111; bootstrap median 101.4 (90th percentile 75.2-181.9)
    lcl_9oh <- log(5.19); label("Apparent clearance of 9-hydroxyrisperidone CLm/F at 70 kg (L/h)") # Table 2, 'CLM/F (L/h/70 kg)' = 5.19; bootstrap median 5.2 (90th percentile 4.6-5.7)

    # Allometric body-weight exponents (Table 2 footnote a; Covariate analysis)
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent of body weight on CL/F, Q/F, and CLm/F (unitless)") # Table 2 footnote a, 'exponent ... 0.75 for CL and Q'; Covariate analysis 'fixed exponents'
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent of body weight on Vc/F, Vp/F, and Vcm/F (unitless)") # Table 2 footnote a, 'exponent 1 for V'; Covariate analysis 'fixed exponents'

    # Inter-patient variability (Table 2; omega^2 = log(1 + CV^2))
    etalcl ~ log(1 + 0.80^2)     # Table 2, 'IPV CL' = 80% (shrinkage 6%); bootstrap median 82% (66-103)
    etalcl_9oh ~ log(1 + 0.28^2) # Table 2, 'IPV CLM' = 28% (shrinkage 12%); bootstrap median 25% (17-34)

    # Residual variability for quantified samples (Supporting Information Table S1)
    # Estimation-time censoring errors (<LOD and <LLOQ >LOD) are documented in
    # the vignette and omitted from the forward-simulation error model.
    propSd <- 0.27; label("Proportional residual error for risperidone (fraction)") # Table S1, 'Risperidone' eps_prop = 0.27; bootstrap median 0.26 (0.19-0.32)
    propSd_Cc_dbs <- 0.27; label("Extra proportional residual error for risperidone DBS samples (fraction)") # Table S1, 'Risperidone DBS' eps_prop = 0.27; bootstrap median 0.26 (0.12-0.38)
    propSd_9oh <- 0.31; label("Proportional residual error for 9-hydroxyrisperidone (fraction)") # Table S1, '9-hydroxyrisperidone' eps_prop = 0.31 (58%); bootstrap median 0.32 (0.29-0.35)
    addSd_9oh <- 0.94; label("Additive residual error for 9-hydroxyrisperidone (ug/L)") # Table S1, '9-hydroxyrisperidone' eps_add = 0.94 ug/L; bootstrap median 0.80 (0.33-1.08)
    addSd_9oh_dbs <- 0.26; label("Extra additive residual error for 9-hydroxyrisperidone DBS samples (ug/L)") # Table S1, '9-hydroxyrisperidone DBS' eps_add = 0.26 ug/L; bootstrap median 0.30 (0.05-0.54)
  })

  model({
    # 1. Derived covariate terms: allometric size scaling referenced to 70 kg
    wt_cl <- (WT / 70)^cov_wt_cl_q
    wt_v <- (WT / 70)^cov_wt_vc_vp

    # 2. Individual PK parameters
    tlag <- exp(ltlag)
    ka <- exp(lka)
    vc <- exp(lvc) * wt_v
    vp <- exp(lvp) * wt_v
    q <- exp(lq) * wt_cl
    cl <- exp(lcl + etalcl) * wt_cl
    vc_9oh <- exp(lvc_9oh) * wt_v
    cl_9oh <- exp(lcl_9oh + etalcl_9oh) * wt_cl

    # 3. Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_9oh <- cl_9oh / vc_9oh

    # 4. ODE system: 2-compartment risperidone + 1-compartment 9-hydroxyrisperidone
    # All parent clearance routes to the metabolite compartment; the
    # unidentifiable fraction metabolized is absorbed into Vcm/F and CLm/F.
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (kel + k12) * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1
    d/dt(central_9oh) <- kel * central - kel_9oh * central_9oh

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observations and residual error
    # Dose in mg, volumes in L -> mg/L; x1000 -> ug/L.
    # Observed 9-hydroxyrisperidone concentrations were corrected to risperidone
    # molecular-weight equivalents before NONMEM fitting (Methods), so Cc_9oh
    # is on the risperidone-equivalent ug/L scale.
    Cc <- 1000 * central / vc
    Cc_9oh <- 1000 * central_9oh / vc_9oh

    # Extra DBS residual error components added in variance (Table S1)
    propSdCc <- sqrt(propSd^2 + SAMPLE_DBS * propSd_Cc_dbs^2)
    addSd9oh <- sqrt(addSd_9oh^2 + SAMPLE_DBS * addSd_9oh_dbs^2)
    Cc ~ prop(propSdCc)
    Cc_9oh ~ add(addSd9oh) + prop(propSd_9oh)
  })
}
