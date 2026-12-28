Taprogge_2021_radioiodine <- function() {
  description <- paste(
    "Twenty-three-compartment population biokinetic (PK) model for oral",
    "radioiodine (131I-NaI) in differentiated thyroid cancer patients after",
    "near-total or complete thyroidectomy under thyroid hormone withdrawal",
    "(no rhTSH). Adapts the ICRP Publication 128 iodine biokinetic model and",
    "the ICRP Publication 100 human alimentary tract model (37 first-order",
    "transfer pathways; 30 rate constants fixed to ICRP128/ICRP100 values and",
    "7 rate constants represented by 5 population parameters estimated in",
    "Monolix 2019R2 against decay-corrected whole-body, thyroid-remnant,",
    "blood and protein-bound iodine activity retention data from 23 patients",
    "administered a nominal 3000 MBq oral activity). Urinary voiding is",
    "modelled as constant first-order excretion (12 1/day). All states carry",
    "decay-corrected radioactivity in MBq. No covariates were included;",
    "inter-individual variability and combined residual-error magnitudes were",
    "not reported in the source and are omitted / carried as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Taprogge J, Carnegie-Peake L, Murray I, Gear JI, Flux GD.",
    "Adjustment of the iodine ICRP population pharmacokinetic model for the",
    "use in thyroid cancer patients after thyroidectomy.",
    "J Radiol Prot. 2021;41(4):1034-1044. doi:10.1088/1361-6498/ac149a.",
    sep = " "
  )
  vignette <- "Taprogge_2021_radioiodine"
  units <- list(
    time = "day",
    dosing = "MBq",
    concentration = "MBq (decay-corrected compartment activity retention)"
  )

  # Oral 131I-NaI enters the stomach contents compartment (St Content in
  # Figure 1, ICRP Publication 100 human alimentary tract model).
  dosing <- c("st_content")

  # ICRP Publication 128 / ICRP Publication 100 iodine biokinetic compartments
  # (Figure 1). Canonical `salivary_gland` and `urine` are omitted here.
  paper_specific_compartments <- c(
    "st_content",
    "st_wall",
    "si",
    "rc",
    "lc",
    "rs",
    "faeces",
    "blood1",
    "blood2",
    "liver1",
    "liver2",
    "other1",
    "other2",
    "other3",
    "other4",
    "thyroid1",
    "thyroid2",
    "kidney1",
    "kidney2",
    "kidney3",
    "bladder_content"
  )
  paper_specific_parameters <- c(
    "lk_b1_k1",
    "lk_b1_k3",
    "lk_b1_l1",
    "lk_b1_o1",
    "lk_b1_sg",
    "lk_b1_stw",
    "lk_b1_t1",
    "lk_b2_k2",
    "lk_b2_l2",
    "lk_b2_o3",
    "lk_bl_urine",
    "lk_k1_b1",
    "lk_k2_b2",
    "lk_k3_bl",
    "lk_l1_b1",
    "lk_l2_b2",
    "lk_l2_rc",
    "lk_lc_rs",
    "lk_o1_b1",
    "lk_o1_o2",
    "lk_o2_o1",
    "lk_o3_b2",
    "lk_o3_o4",
    "lk_o4_o3",
    "lk_org_b1",
    "lk_rc_lc",
    "lk_rs_faeces",
    "lk_sg_stc",
    "lk_si_b1",
    "lk_si_rc",
    "lk_stc_si",
    "lk_stw_stc",
    "lk_t1_b1",
    "lk_t1_t2",
    "lk_t2_b2"
  )

  compartmentData <- list(
    st_content = list(
      analyte = "iodine-131 (inorganic iodide)",
      units = "MBq",
      specimen = "administration site",
      verified = TRUE
    ),
    st_wall = list(
      analyte = "iodine-131 (inorganic iodide)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    si = list(
      analyte = "iodine-131 (inorganic iodide)",
      units = "MBq",
      specimen = "administration site",
      verified = TRUE
    ),
    rc = list(
      analyte = "iodine-131 (colonic luminal content)",
      units = "MBq",
      specimen = "faeces",
      verified = TRUE
    ),
    lc = list(
      analyte = "iodine-131 (colonic luminal content)",
      units = "MBq",
      specimen = "faeces",
      verified = TRUE
    ),
    rs = list(
      analyte = "iodine-131 (rectosigmoid luminal content)",
      units = "MBq",
      specimen = "faeces",
      verified = TRUE
    ),
    faeces = list(
      analyte = "iodine-131 (cumulative faecal excretion)",
      units = "MBq",
      specimen = "faeces",
      verified = TRUE
    ),
    salivary_gland = list(
      analyte = "iodine-131 (inorganic iodide)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    blood1 = list(
      analyte = "iodine-131 (inorganic iodide in blood)",
      units = "MBq",
      specimen = "whole blood",
      verified = TRUE
    ),
    blood2 = list(
      analyte = "iodine-131 (organic iodine / PBI in blood)",
      units = "MBq",
      specimen = "whole blood",
      verified = TRUE
    ),
    liver1 = list(
      analyte = "iodine-131 (inorganic iodide in liver)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    liver2 = list(
      analyte = "iodine-131 (organic iodine in liver)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    other1 = list(
      analyte = "iodine-131 (inorganic iodide in other tissues, fast)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    other2 = list(
      analyte = "iodine-131 (inorganic iodide in other tissues, slow)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    other3 = list(
      analyte = "iodine-131 (organic iodine in other tissues, compartment 3)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    other4 = list(
      analyte = "iodine-131 (organic iodine in other tissues, compartment 4)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    thyroid1 = list(
      analyte = "iodine-131 (inorganic iodide in thyroid remnant)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    thyroid2 = list(
      analyte = "iodine-131 (organic iodine in thyroid remnant)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney1 = list(
      analyte = "iodine-131 (inorganic iodide in kidneys)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney2 = list(
      analyte = "iodine-131 (organic iodine in kidneys)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    kidney3 = list(
      analyte = "iodine-131 (inorganic iodide, kidney transfer to bladder)",
      units = "MBq",
      specimen = "tissue",
      verified = TRUE
    ),
    bladder_content = list(
      analyte = "iodine-131 (urinary bladder contents)",
      units = "MBq",
      specimen = "urine",
      verified = TRUE
    ),
    urine = list(
      analyte = "iodine-131 (cumulative urinary excretion)",
      units = "MBq",
      specimen = "urine",
      verified = TRUE
    )
  )

  # No covariates were included in the model (Discussion p. 1041: small
  # retrospective sample size).
  covariateData <- list()

  population <- list(
    species = "human",
    n_subjects = 23L,
    n_studies = 1L,
    age_range = "18-70 years",
    age_median = "41 years",
    sex_female_pct = 65.2,
    disease_state = paste(
      "Thyroid cancer patients following near-total or complete thyroidectomy",
      "without distant metastases at presentation, prepared by thyroid hormone",
      "withdrawal (no thyroid hormone replacement after surgery or discontinued",
      "for 14 days prior to treatment; no rhTSH)."
    ),
    dose_range = "Nominal 3000 MBq single oral administration of 131I-NaI",
    regions = "United Kingdom (Royal Marsden NHSFT, Sutton; data from Flux et al. 2010)",
    notes = paste(
      "Section 2.1 (p. 1035-1036): 23 patients (15 female, 8 male; 65.2% female),",
      "median age 41 years (range 18-70). Thyroid remnant retention measured by",
      "SPECT at nominally 24, 48 and 72 h (additional scans at 32 h in 1 patient",
      "and 96 h in 2 patients). Blood and protein-bound iodine (PBI) sampled at",
      "24, 48, 72 and 144 h and converted to total blood activity assuming 5300 mL",
      "blood volume in males and 3900 mL in females (ICRP89). Whole-body retention",
      "measured immediately post-administration and at regular intervals until",
      "discharge. All activity measurements decay-corrected back to administration."
    )
  )

  ini({
    # --------------------------------------------------------------------------
    # Estimated population rate constants (Table 1, p. 1039; shown in red in
    # Figure 1, p. 1037). Monolix 2019R2 assumed log-normal distributions for
    # fitted rate constants (Section 2.2, p. 1036). Inter-individual variability
    # (omega) values were not reported in the paper and are omitted here.
    # --------------------------------------------------------------------------
    lk_b1_t1 <- log(0.15); label("Rate constant from inorganic iodide in blood to thyroid inorganic iodide, kB1T1 (1/day)") # Table 1 p. 1039 'This model' kB1T1 = 0.15 d^-1 (ICRP128 medium = 7.27)
    lk_t1_t2 <- log(181); label("Rate constant from thyroid inorganic iodide to thyroid organic iodine, kT1T2 (1/day)") # Table 1 p. 1039 'This model' kT1T2 = 181 d^-1 (ICRP128 medium = 95)
    lk_t2_b2 <- log(0.50); label("Rate constant from thyroid organic iodine to blood organic iodine, kT2B2 (1/day)") # Table 1 p. 1039 'This model' kT2B2 = 0.50 d^-1 (ICRP128 medium = 0.0077)
    lk_b1_k3 <- log(6.87); label("Rate constant from inorganic iodide in blood to kidney transfer compartment, kB1K3 (1/day)") # Table 1 p. 1039 'This model' kB1K3 = 6.87 d^-1 (ICRP128 medium = 11.83)
    lk_org_b1 <- log(0.29); label("Shared extrathyroidal organic iodine turnover rate to blood inorganic iodide, kK2B1 = kL2B1 = kO4B1 (1/day)") # Table 1 p. 1039 'This model' kK2B1, kL2B1, kO4B1 = 0.29 d^-1 (ICRP128 medium = 0.14)

    # --------------------------------------------------------------------------
    # Fixed ICRP128 and ICRP100 rate constants (Figure 1, p. 1037; held at
    # published values per Section 2.2, p. 1038).
    # --------------------------------------------------------------------------
    # Alimentary tract and salivary / gastric recycling
    lk_b1_sg <- fixed(log(5.2)); label("Rate constant from blood inorganic iodide to salivary glands, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 1 -> Salivary Gl = 5.2 d^-1
    lk_sg_stc <- fixed(log(50)); label("Rate constant from salivary glands to stomach contents, ICRP128 (1/day)") # Figure 1 p. 1037 Salivary Gl -> St Content = 50 d^-1
    lk_b1_stw <- fixed(log(8.6)); label("Rate constant from blood inorganic iodide to stomach wall, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 1 -> St Wall = 8.6 d^-1
    lk_stw_stc <- fixed(log(50)); label("Rate constant from stomach wall to stomach contents, ICRP128 (1/day)") # Figure 1 p. 1037 St Wall -> St Content = 50 d^-1
    lk_stc_si <- fixed(log(20.57)); label("Rate constant from stomach contents to small intestines, ICRP100 (1/day)") # Figure 1 p. 1037 St Content -> SI = 20.57 d^-1
    lk_si_b1 <- fixed(log(595)); label("Absorption rate constant from small intestines to blood inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 SI -> Blood 1 = 595 d^-1
    lk_si_rc <- fixed(log(6)); label("Rate constant from small intestines to right-sided colon, ICRP100 (1/day)") # Figure 1 p. 1037 SI -> RC = 6 d^-1
    lk_rc_lc <- fixed(log(2)); label("Rate constant from right-sided colon to left-sided colon, ICRP100 (1/day)") # Figure 1 p. 1037 RC -> LC = 2 d^-1
    lk_lc_rs <- fixed(log(2)); label("Rate constant from left-sided colon to rectosigmoid, ICRP100 (1/day)") # Figure 1 p. 1037 LC -> RS = 2 d^-1
    lk_rs_faeces <- fixed(log(2)); label("Rate constant from rectosigmoid to faeces, ICRP100 (1/day)") # Figure 1 p. 1037 RS -> Faeces = 2 d^-1

    # Liver compartments (inorganic Liver 1 and organic Liver 2)
    lk_b1_l1 <- fixed(log(15)); label("Rate constant from blood inorganic iodide to liver inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 1 -> Liver 1 = 15 d^-1
    lk_l1_b1 <- fixed(log(100)); label("Rate constant from liver inorganic iodide to blood inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 Liver 1 -> Blood 1 = 100 d^-1
    lk_b2_l2 <- fixed(log(21)); label("Rate constant from blood organic iodine to liver organic iodine, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 2 -> Liver 2 = 21 d^-1
    lk_l2_b2 <- fixed(log(21)); label("Rate constant from liver organic iodine to blood organic iodine, ICRP128 (1/day)") # Figure 1 p. 1037 Liver 2 -> Blood 2 = 21 d^-1
    lk_l2_rc <- fixed(log(0.08)); label("Biliary excretion rate constant from liver organic iodine to right-sided colon, ICRP128 (1/day)") # Figure 1 p. 1037 Liver 2 -> RC = 0.08 d^-1

    # Thyroid inorganic return
    lk_t1_b1 <- fixed(log(36)); label("Rate constant from thyroid inorganic iodide to blood inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 Thyroid 1 -> Blood 1 = 36 d^-1

    # Extrathyroidal Other tissues (Other 1-2 inorganic; Other 3-4 organic)
    lk_b1_o1 <- fixed(log(600)); label("Rate constant from blood inorganic iodide to Other 1, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 1 -> Other 1 = 600 d^-1
    lk_o1_b1 <- fixed(log(331)); label("Rate constant from Other 1 to blood inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 Other 1 -> Blood 1 = 331 d^-1
    lk_o1_o2 <- fixed(log(35)); label("Rate constant from Other 1 to Other 2, ICRP128 (1/day)") # Figure 1 p. 1037 Other 1 -> Other 2 = 35 d^-1
    lk_o2_o1 <- fixed(log(56)); label("Rate constant from Other 2 to Other 1, ICRP128 (1/day)") # Figure 1 p. 1037 Other 2 -> Other 1 = 56 d^-1
    lk_b2_o3 <- fixed(log(15)); label("Rate constant from blood organic iodine to Other 3, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 2 -> Other 3 = 15 d^-1
    lk_o3_b2 <- fixed(log(21)); label("Rate constant from Other 3 to blood organic iodine, ICRP128 (1/day)") # Figure 1 p. 1037 Other 3 -> Blood 2 = 21 d^-1
    lk_o3_o4 <- fixed(log(1.2)); label("Rate constant from Other 3 to Other 4, ICRP128 (1/day)") # Figure 1 p. 1037 Other 3 -> Other 4 = 1.2 d^-1
    lk_o4_o3 <- fixed(log(0.62)); label("Rate constant from Other 4 to Other 3, ICRP128 (1/day)") # Figure 1 p. 1037 Other 4 -> Other 3 = 0.62 d^-1

    # Kidney and urinary bladder excretion
    lk_b1_k1 <- fixed(log(25)); label("Rate constant from blood inorganic iodide to kidney inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 1 -> Kidney 1 = 25 d^-1
    lk_k1_b1 <- fixed(log(100)); label("Rate constant from kidney inorganic iodide to blood inorganic iodide, ICRP128 (1/day)") # Figure 1 p. 1037 Kidney 1 -> Blood 1 = 100 d^-1
    lk_b2_k2 <- fixed(log(3.6)); label("Rate constant from blood organic iodine to kidney organic iodine, ICRP128 (1/day)") # Figure 1 p. 1037 Blood 2 -> Kidney 2 = 3.6 d^-1
    lk_k2_b2 <- fixed(log(21)); label("Rate constant from kidney organic iodine to blood organic iodine, ICRP128 (1/day)") # Figure 1 p. 1037 Kidney 2 -> Blood 2 = 21 d^-1
    lk_k3_bl <- fixed(log(288)); label("Rate constant from Kidney 3 to urinary bladder contents, ICRP128 (1/day)") # Figure 1 p. 1037 Kidney 3 -> Bladder C = 288 d^-1
    lk_bl_urine <- fixed(log(12)); label("Constant urinary bladder excretion rate constant, Leggett 2010 (1/day)") # Figure 1 p. 1037 Bladder C -> Urine = 12 d^-1; Section 2.2 p. 1038 constant excretion

    # --------------------------------------------------------------------------
    # Residual unexplained variability. Section 2.2 (p. 1036) states a combined
    # error model with log-normal residual distribution was used in Monolix,
    # i.e. a lognormal observation with log-scale SD a + b * log(prediction);
    # a and b are not reported and are carried as fixed(0).
    # --------------------------------------------------------------------------
    expSd_Awb <- fixed(0); label("Residual SD on the log scale, whole-body activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    propSd_Awb <- fixed(0); label("Residual SD slope on log(prediction), whole-body activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    expSd_Athyroid <- fixed(0); label("Residual SD on the log scale, thyroid remnant activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    propSd_Athyroid <- fixed(0); label("Residual SD slope on log(prediction), thyroid remnant activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    expSd_Ablood <- fixed(0); label("Residual SD on the log scale, blood activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    propSd_Ablood <- fixed(0); label("Residual SD slope on log(prediction), blood activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    expSd_Apbi <- fixed(0); label("Residual SD on the log scale, protein-bound iodine activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
    propSd_Apbi <- fixed(0); label("Residual SD slope on log(prediction), protein-bound iodine activity; not reported (unitless)") # Section 2.2 p. 1036 combined error model, magnitude not reported
  })

  model({
    # Fitted rate constants (1/day)
    k_b1_t1 <- exp(lk_b1_t1)
    k_t1_t2 <- exp(lk_t1_t2)
    k_t2_b2 <- exp(lk_t2_b2)
    k_b1_k3 <- exp(lk_b1_k3)
    k_org_b1 <- exp(lk_org_b1)

    # Fixed ICRP128 / ICRP100 rate constants (1/day)
    k_b1_sg <- exp(lk_b1_sg)
    k_sg_stc <- exp(lk_sg_stc)
    k_b1_stw <- exp(lk_b1_stw)
    k_stw_stc <- exp(lk_stw_stc)
    k_stc_si <- exp(lk_stc_si)
    k_si_b1 <- exp(lk_si_b1)
    k_si_rc <- exp(lk_si_rc)
    k_rc_lc <- exp(lk_rc_lc)
    k_lc_rs <- exp(lk_lc_rs)
    k_rs_faeces <- exp(lk_rs_faeces)

    k_b1_l1 <- exp(lk_b1_l1)
    k_l1_b1 <- exp(lk_l1_b1)
    k_b2_l2 <- exp(lk_b2_l2)
    k_l2_b2 <- exp(lk_l2_b2)
    k_l2_rc <- exp(lk_l2_rc)

    k_t1_b1 <- exp(lk_t1_b1)

    k_b1_o1 <- exp(lk_b1_o1)
    k_o1_b1 <- exp(lk_o1_b1)
    k_o1_o2 <- exp(lk_o1_o2)
    k_o2_o1 <- exp(lk_o2_o1)
    k_b2_o3 <- exp(lk_b2_o3)
    k_o3_b2 <- exp(lk_o3_b2)
    k_o3_o4 <- exp(lk_o3_o4)
    k_o4_o3 <- exp(lk_o4_o3)

    k_b1_k1 <- exp(lk_b1_k1)
    k_k1_b1 <- exp(lk_k1_b1)
    k_b2_k2 <- exp(lk_b2_k2)
    k_k2_b2 <- exp(lk_k2_b2)
    k_k3_bl <- exp(lk_k3_bl)
    k_bl_urine <- exp(lk_bl_urine)

    # 23-compartment linear ODE system (Figure 1, p. 1037).
    # All states hold decay-corrected 131I activity in MBq.
    d/dt(st_content) <- k_sg_stc * salivary_gland + k_stw_stc * st_wall - k_stc_si * st_content
    d/dt(st_wall) <- k_b1_stw * blood1 - k_stw_stc * st_wall
    d/dt(si) <- k_stc_si * st_content - (k_si_b1 + k_si_rc) * si
    d/dt(rc) <- k_si_rc * si + k_l2_rc * liver2 - k_rc_lc * rc
    d/dt(lc) <- k_rc_lc * rc - k_lc_rs * lc
    d/dt(rs) <- k_lc_rs * lc - k_rs_faeces * rs
    d/dt(faeces) <- k_rs_faeces * rs

    d/dt(salivary_gland) <- k_b1_sg * blood1 - k_sg_stc * salivary_gland

    d/dt(blood1) <-
      k_si_b1 * si +
      k_l1_b1 * liver1 +
      k_org_b1 * liver2 +
      k_org_b1 * other4 +
      k_t1_b1 * thyroid1 +
      k_o1_b1 * other1 +
      k_k1_b1 * kidney1 +
      k_org_b1 * kidney2 -
      (k_b1_sg + k_b1_stw + k_b1_l1 + k_b1_t1 + k_b1_o1 + k_b1_k1 + k_b1_k3) * blood1

    d/dt(blood2) <-
      k_t2_b2 * thyroid2 +
      k_l2_b2 * liver2 +
      k_o3_b2 * other3 +
      k_k2_b2 * kidney2 -
      (k_b2_l2 + k_b2_o3 + k_b2_k2) * blood2

    d/dt(liver1) <- k_b1_l1 * blood1 - k_l1_b1 * liver1
    d/dt(liver2) <- k_b2_l2 * blood2 - (k_l2_b2 + k_l2_rc + k_org_b1) * liver2

    d/dt(other1) <- k_b1_o1 * blood1 + k_o2_o1 * other2 - (k_o1_b1 + k_o1_o2) * other1
    d/dt(other2) <- k_o1_o2 * other1 - k_o2_o1 * other2
    d/dt(other3) <- k_b2_o3 * blood2 + k_o4_o3 * other4 - (k_o3_b2 + k_o3_o4) * other3
    d/dt(other4) <- k_o3_o4 * other3 - (k_o4_o3 + k_org_b1) * other4

    d/dt(thyroid1) <- k_b1_t1 * blood1 - (k_t1_b1 + k_t1_t2) * thyroid1
    d/dt(thyroid2) <- k_t1_t2 * thyroid1 - k_t2_b2 * thyroid2

    d/dt(kidney1) <- k_b1_k1 * blood1 - k_k1_b1 * kidney1
    d/dt(kidney2) <- k_b2_k2 * blood2 - (k_k2_b2 + k_org_b1) * kidney2
    d/dt(kidney3) <- k_b1_k3 * blood1 - k_k3_bl * kidney3

    d/dt(bladder_content) <- k_k3_bl * kidney3 - k_bl_urine * bladder_content
    d/dt(urine) <- k_bl_urine * bladder_content

    # Observation channels (decay-corrected activity retention in MBq).
    # Whole-body = sum of all 21 non-excreta compartments (Section 2.2, p. 1038).
    # Thyroid remnant = Thyroid 1 + Thyroid 2 (Section 2.2, p. 1038).
    # Blood = Blood 1 + Blood 2 (total blood activity, matching Figure 2c and
    # Figure 3c; inorganic blood iodide alone is also exposed as Ablood_inorg).
    # PBI = Blood 2 (organic iodine in blood; Section 2.2, Figure 2d, Figure 3d).
    Awb <- st_content + st_wall + si + rc + lc + rs + salivary_gland +
      blood1 + blood2 + liver1 + liver2 + other1 + other2 + other3 + other4 +
      thyroid1 + thyroid2 + kidney1 + kidney2 + kidney3 + bladder_content
    Athyroid <- thyroid1 + thyroid2
    Ablood <- blood1 + blood2
    Ablood_inorg <- blood1
    Apbi <- blood2

    Awb ~ lnorm(expSd_Awb) + propT(propSd_Awb) + combined1()
    Athyroid ~ lnorm(expSd_Athyroid) + propT(propSd_Athyroid) + combined1()
    Ablood ~ lnorm(expSd_Ablood) + propT(propSd_Ablood) + combined1()
    Apbi ~ lnorm(expSd_Apbi) + propT(propSd_Apbi) + combined1()
  })
}
