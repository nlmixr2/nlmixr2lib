FDA_2017_peginterferonAlfa2a_reviewer <- function() {
  description <- paste(
    "One-compartment population PK model with sequential zero-order and",
    "first-order subcutaneous absorption and an additive endogenous",
    "interferon-alfa baseline for peginterferon alfa-2a (PEGASYS) in adult",
    "patients with chronic hepatitis B or C (including renal impairment) and",
    "pediatric patients aged 3 to <18 years with chronic hepatitis B (FDA",
    "pharmacometrics reviewer independent NONMEM 7.3 FOCE-INTER re-fit of",
    "the sponsor model, FDA 2017 clinical pharmacology review of BLA",
    "103964/S-5270, Table 7). Body weight scales central volume (estimated",
    "power) and clearance (fixed 0.75 allometric power) around 84 kg;",
    "creatinine clearance modifies clearance via a power function around",
    "114.8 mL/min. Exponential IIV on CL, Vc, D1, Ka, and endogenous",
    "baseline; inter-occasion variability on bioavailability (3 occasions)",
    "and Ka (2 occasions); combined additive and proportional residual error",
    "on serum concentration."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Center for Drug Evaluation and Research.",
    "PEGASYS (peginterferon alfa-2a) BLA 103964/S-5270 (Pediatric efficacy",
    "supplement for chronic hepatitis B, submitted 2016-12-15, signed",
    "2017-09-08, Reference ID 4149835): Office of Clinical Pharmacology Review,",
    "Section 1.2 Reviewer's Analysis (Simbarashe Zvada, Ph.D. and Jeffry",
    "Florian, Ph.D.; Table 7, p. 12; Figures 3-4, pp. 13-14), independent",
    "NONMEM 7.3 FOCE-INTER re-fit of Hoffman-La Roche final model",
    "(PEGfinalCTL.txt, dataset 24FEB16_04.csv; pooled studies NP17354,",
    "NP17355, PP22512, PP22612, and YV25718).",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/196_103964S5270%20peginterferon%20clinpharm%20prea.pdf",
    sep = " "
  )
  vignette <- "FDA_2017_peginterferonAlfa2a"
  units <- list(time = "h", dosing = "ug", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(
      analyte = "peginterferon alfa-2a",
      units = "ug",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "peginterferon alfa-2a",
      units = "ug",
      specimen = "serum",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Total body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on central volume ((WT / 84)^cov_wt_vc) and clearance",
        "((WT / 84)^cov_wt_cl). Reference weight 84 kg is carried from the",
        "sponsor control stream PEGfinalCTL.txt (Table 5 footnotes, p. 8;",
        "Table 6, p. 10). Range across the 5 pooled studies: 15-136 kg",
        "(Table 4, p. 6)."
      ),
      source_name = "BW"
    ),
    CRCL = list(
      description = "Creatinine clearance",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power covariate on clearance ((CRCL / 114.8)^cov_crcl_cl). Reference",
        "114.8 mL/min is carried from the sponsor control stream PEGfinalCTL.txt",
        "(Table 5 footnote **, p. 8; Table 6, p. 10). Range across the 5 pooled",
        "studies: 8.0-292 mL/min (Table 4, p. 6)."
      ),
      source_name = "CRCL"
    ),
    OCC = list(
      description = "Pharmacokinetic sampling occasion index (1, 2, or 3) for inter-occasion variability on bioavailability and absorption rate",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Table 7 (p. 12) reports %IOV on bioavailability (49.8%, RSE 6.1%) and",
        "absorption rate constant (91.9%, RSE 8.8%) from the re-fit of",
        "PEGfinalCTL.txt, which carries 3 occasions on bioavailability (eta6-8)",
        "and 2 occasions on Ka (eta11-12) per Table 5 (p. 8). Pass OCC = 1 for",
        "single-occasion simulations or OCC = 1, 2, 3 across repeated PK",
        "occasions."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 158L,
    n_studies = 5L,
    n_observations = 2563L,
    age_range = "3-65 years (pediatric YV25718: mean 8, range 3-17 years; adults: 23-65 years; Table 4, p. 6)",
    weight_range = "15-136 kg (pediatric YV25718: mean 36, range 15-88 kg; adults: 52-136 kg; Table 4, p. 6)",
    bsa_range = "0.62-2.76 m^2 (pediatric YV25718: mean 1.14, range 0.62-2.06 m^2; adults: 1.49-2.76 m^2; Table 4, p. 6)",
    crcl_range = "8.0-292 mL/min (adult renal study NP17355: mean 45.8, range 8.0-162 mL/min; pediatric YV25718: mean 113, range 48-292 mL/min; Table 4, p. 6)",
    sex_female_pct = 31.1,
    race_ethnicity = c(White = 40.4, Black = 28.0, Asian = 28.6, Other = 3.1),
    disease_state = "Adults with chronic hepatitis C (including moderate/severe renal impairment and ESRD on hemodialysis) or chronic hepatitis B, and pediatric patients aged 3 to <18 years with HBeAg-positive chronic hepatitis B in the immune-active phase",
    dose_range = "Adults: 180 ug SC once weekly (135 ug in ESRD; PP22512 participants dosed at 300/360 ug followed by 180 ug per pp. 6 and 11). Pediatric YV25718: BSA-category SC dosing once weekly for 48 weeks (65, 90, 135, or 180 ug; 45 ug category had n = 0)",
    regions = "Multinational (5 Hoffman-La Roche clinical studies: NP17354, NP17355, PP22512, PP22612, and Phase IIIb pediatric study YV25718)",
    notes = paste(
      "Same pooled 5-study dataset as the sponsor model (dataset 24FEB16_04.csv,",
      "Table 6, p. 10; 158 analyzed subjects, 2563 serum concentrations). Fitted",
      "independently by the FDA pharmacometrics reviewer in NONMEM 7.3 with",
      "FOCE INTER (Section 1.2.2, p. 11). Unlike the sponsor AUC summary, the",
      "reviewer accounted for occasion-specific bioavailability F = 1*exp(IOVF)",
      "when computing individual steady-state AUCs (Figure 3, p. 13) and",
      "verified model performance with a study-stratified pcVPC (Figure 4, p. 14)."
    )
  )

  ini({
    # Structural PK parameters (Table 7, p. 12; reference WT = 84 kg and CRCL = 114.8 mL/min
    # carried from PEGfinalCTL.txt per Table 5 footnotes, p. 8, and Table 6, p. 10).
    lvc     <- log(15.1);     label("Central volume of distribution at 84 kg (L)")                 # Table 7, p. 12: Vc = 15.1 L (RSE 9.8%)
    lcl     <- log(0.0711);   label("Clearance at 84 kg and CRCL 114.8 mL/min (L/h)")              # Table 7, p. 12: CL = 0.0711 L/hr (RSE 6.0%)
    ld1     <- log(6.47);     label("Zero-order subcutaneous absorption duration D1 (h)")          # Table 7, p. 12: Zero-order duration = 6.47 h (RSE 11%)
    lka     <- log(0.0233);   label("First-order subcutaneous absorption rate constant Ka (1/h)")  # Table 7, p. 12: Absorption rate = 0.0233 1/hr (RSE 12%)
    lfdepot <- fixed(log(1)); label("Typical relative subcutaneous bioavailability F1 (fraction)") # Table 7, p. 12: Bioavailability (F) = 1 (Fixed); Section 1.2.2, p. 11: F = 1*exp(IOVF)
    lrbase  <- log(0.246);    label("Endogenous baseline interferon concentration (ng/mL)")        # Table 7, p. 12: Endogenous INF2 alpha = 0.246 ng/mL (RSE 12%)

    # Covariate effects (Table 7, p. 12)
    cov_crcl_cl <- 0.0358;      label("Power exponent of CRCL/114.8 on clearance (unitless)") # Table 7, p. 12: CRCL on CL = 0.0358 (RSE 195%)
    cov_wt_vc   <- 1.53;        label("Power exponent of WT/84 on central volume (unitless)") # Table 7, p. 12: BW effect on Vc = 1.53 (RSE 12%)
    cov_wt_cl   <- fixed(0.75); label("Allometric exponent of WT/84 on clearance (unitless)") # Table 7, p. 12: BW effect on CL = 0.75 (Fixed)

    # IIV variances (Table 7 %IIV column, p. 12). Comparing Table 5 omega^2 vs IIV%
    # shows the review reports %IIV = sqrt(omega^2)*100% (with RSE halved relative to
    # variance RSE), so omega^2 = (%IIV / 100)^2.
    etalvc    ~ 0.748^2 # Table 7, p. 12: Vc IIV = 74.8% (RSE 11%); omega^2 = 0.748^2 = 0.5595
    etalcl    ~ 0.366^2 # Table 7, p. 12: CL IIV = 36.6% (RSE 12%); omega^2 = 0.366^2 = 0.1340
    etald1    ~ 1.10^2  # Table 7, p. 12: Zero-order duration IIV = 110% (RSE 8.2%); omega^2 = 1.10^2 = 1.21
    etalka    ~ 0.90^2  # Table 7, p. 12: Absorption rate IIV = 90% (RSE 18.1%); omega^2 = 0.90^2 = 0.81
    etalrbase ~ 0.673^2 # Table 7, p. 12: Endogenous INF2 alpha IIV = 67.3% (RSE 13.9%); omega^2 = 0.673^2 = 0.4529

    # IOV variances (Table 7 %IOV column, p. 12; occasion counts from Table 5 eta6-8 and eta11-12)
    etaiov_fdepot_1 ~ 0.498^2        # Table 7, p. 12: Bioavailability IOV = 49.8% (RSE 6.1%); omega^2 = 0.498^2 = 0.2480
    etaiov_fdepot_2 ~ fixed(0.498^2) # Table 7, p. 12: shared IOV variance for occasion 2
    etaiov_fdepot_3 ~ fixed(0.498^2) # Table 7, p. 12: shared IOV variance for occasion 3
    etaiov_ka_1     ~ 0.919^2        # Table 7, p. 12: Absorption rate IOV = 91.9% (RSE 8.8%); omega^2 = 0.919^2 = 0.8446
    etaiov_ka_2     ~ fixed(0.919^2) # Table 7, p. 12: shared IOV variance for occasion 2

    # Residual error (Table 7, p. 12; transcribed verbatim as printed in Table 7;
    # see vignette Assumptions and deviations regarding near-transposition vs Table 5)
    addSd  <- 0.197; label("Additive residual error on serum concentration (ng/mL)")        # Table 7, p. 12: Additive error = 0.197 (RSE 4.3%)
    propSd <- 0.159; label("Proportional residual error on serum concentration (fraction)") # Table 7, p. 12: Proportional error = 15.9% (RSE 1.1%)
  })

  model({
    # Inter-occasion variability indicators
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 + oc3 * etaiov_fdepot_3
    iov_ka     <- oc1 * etaiov_ka_1     + oc2 * etaiov_ka_2

    # Individual parameters (Table 5 footnotes * and **, p. 8; Section 1.2.2, p. 11; Table 7, p. 12)
    vc     <- exp(lvc + etalvc) * (WT / 84)^cov_wt_vc
    cl     <- exp(lcl + etalcl) * (CRCL / 114.8)^cov_crcl_cl * (WT / 84)^cov_wt_cl
    d1     <- exp(ld1 + etald1)
    ka     <- exp(lka + etalka + iov_ka)
    fdepot <- exp(lfdepot + iov_fdepot)
    rbase  <- exp(lrbase + etalrbase)

    kel <- cl / vc

    # One-compartment disposition with sequential zero-order (d1; dose records
    # must supply rate = -2) then first-order (ka) subcutaneous absorption
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    dur(depot) <- d1
    f(depot)   <- fdepot

    # Serum concentration: ug / L = ng/mL, plus endogenous IFN baseline (ng/mL)
    Cc <- central / vc + rbase
    Cc ~ add(addSd) + prop(propSd)
  })
}
