Basu_2020_bevacizumab <- function() {
  description <- paste(
    "Two-compartment intravenous PK model for bevacizumab in adults (typical",
    "values fitted in MoBi v8.0 / Phoenix WinNonlin 64 v8.1 to digitized mean",
    "adult plasma concentration-time profiles at 1, 3, and 10 mg/kg from Gordon",
    "et al. 2001), scaled to pediatric populations (0-20 years) by fixed-exponent",
    "allometry on body weight (exponent 0.75 on CL and Q, 1 on Vc and Vp;",
    "reference weight 70 kg). This is the classical allometric comparator of Basu",
    "et al. 2020 (Supplementary Information Section 6, Table S2); the paper's",
    "PK-Sim whole-body PBPK models for palivizumab and bevacizumab are not",
    "included.",
    sep = " "
  )
  reference <- paste(
    "Basu S, Lien YT(K), Vozmediano V, Schlender J-F, Eissing T, Schmidt S,",
    "Niederalt C. Physiologically Based Pharmacokinetic Modeling of Monoclonal",
    "Antibodies in Pediatric Populations Using PK-Sim. Front Pharmacol.",
    "2020;11:868. doi:10.3389/fphar.2020.00868. PMCID PMC7300301.",
    "Parameters from Supplementary Information (DataSheet_1.pdf,",
    "doi:10.3389/fphar.2020.00868.s001), Section 6 ('Allometric Scaling'),",
    "Table S2. Fitted to digitized adult data from Gordon MS et al. J Clin Oncol.",
    "2001;19(3):843-850; pediatric predictions evaluated against Glade Bender JL",
    "et al. J Clin Oncol. 2008;26(3):399-405.",
    sep = " "
  )
  vignette <- "Basu_2020_bevacizumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric size scaling of clearances (exponent 0.75) and volumes",
        "(exponent 1) relative to a 70 kg reference adult (Supplementary",
        "Information Section 6.1 and Table S2).",
        sep = " "
      ),
      source_name = "body weight"
    )
  )

  compartmentData <- list(
    central = list(analyte = "bevacizumab", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "bevacizumab", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 25,
    n_studies = 1,
    age_range = "adults (Gordon 2001); scaled to children 0-20 years (evaluated against Glade Bender 2008: 1-21 years, median 13 years)",
    weight_range = "reference adult 70 kg; pediatric scaling over WHO (0-2 years) and CDC (3-20 years) growth charts and ICRP 13-year-old reference",
    sex_female_pct = NA_real_,
    disease_state = "Adult cancer patients (Gordon 2001 Phase I study) for model fitting; pediatric patients with refractory solid tumors (Glade Bender 2008 Phase I study, n = 20 total, 8 PK) for pediatric evaluation.",
    dose_range = "1, 3, and 10 mg/kg IV (adult fit; days 0, 28, 35, 42); 5 and 15 mg/kg IV (pediatric evaluation)",
    notes = paste(
      "Gordon et al. 2001 enrolled 25 adult cancer patients across 5 dose groups",
      "(0.1, 0.3, 1, 3, and 10 mg/kg IV; main-text Table 1). Because the",
      "sub-therapeutic 0.1 and 0.3 mg/kg groups exhibited target-mediated drug",
      "disposition (TMDD), Basu et al. fitted this linear 2-compartment model to",
      "the digitized mean plasma profiles of the three highest dose groups (1, 3,",
      "and 10 mg/kg; Supplementary Section 6.1, Figure S7, Table S2). No",
      "inter-individual or residual variability was reported for this",
      "typical-value fit.",
      sep = " "
    )
  )

  ini({
    # Supplementary Information (DataSheet_1.pdf) Table S2, 'Parameters of the
    # 2-compartment model for adults (body weight 70 kg) fitted to the plasma
    # concentration-time profiles for the 10, 3 and 1 mg/kg dosages (Gordon et
    # al., 2001)'. Table S2 reports volumes in mL and clearances in mL/h; each
    # value is divided by 1000 here to store L and L/h so that doses in mg
    # directly yield plasma concentrations in mg/L (= ug/mL) with time in h.
    lcl <- log(9.18 / 1000); label("Elimination clearance, 70 kg adult (L/h)") # Supplement Table S2: Clearance 9.18 mL/h
    lvc <- log(2649 / 1000); label("Central volume of distribution, 70 kg adult (L)") # Supplement Table S2: Volume central 2649 mL
    lq <- log(17.8 / 1000); label("Intercompartmental clearance, 70 kg adult (L/h)") # Supplement Table S2: Intercompartmental-clearance 17.8 mL/h
    lvp <- log(1612 / 1000); label("Peripheral volume of distribution, 70 kg adult (L)") # Supplement Table S2: Volume peripheral 1612 mL

    # Allometric exponents fixed a priori (Supplementary Section 6.1: 'scaled
    # to children using an allometric exponent of 0.75 for clearance as well as
    # intercompartmental-clearance and an exponent of 1 for the central and
    # peripheral volumes of distribution').
    cov_wt_cl_q <- fixed(0.75); label("Allometric exponent on CL and Q (unitless)") # Supplement Section 6.1: 0.75 for CL and Q
    cov_wt_vc_vp <- fixed(1); label("Allometric exponent on Vc and Vp (unitless)") # Supplement Section 6.1: 1 for Vc and Vp
  })

  model({
    wt_ratio <- WT / 70

    cl <- exp(lcl) * wt_ratio^cov_wt_cl_q
    q <- exp(lq) * wt_ratio^cov_wt_cl_q
    vc <- exp(lvc) * wt_ratio^cov_wt_vc_vp
    vp <- exp(lvp) * wt_ratio^cov_wt_vc_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # mg / L = ug / mL
    Cc <- central / vc
  })
}
