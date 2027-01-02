Bartelink_2017_carboplatin <- function() {
  description <- paste(
    "Three-compartment intravenous plasma PK of carboplatin with a peripheral-",
    "blood-mononuclear-cell (PBMC) platinum-adduct submodel, in 19 adults with",
    "advanced solid tumours treated with carboplatin and the PARP inhibitor",
    "talazoparib (Bartelink 2017). Clearance increases marginally between",
    "single-agent day 1 and combination day 15 (talazoparib added from day 2);",
    "no between-patient variability was identified on the plasma PK. Platinum",
    "adducts in PBMC DNA follow a concentration-driven effect compartment fed",
    "by plasma carboplatin, with a slow formation rate and a small",
    "adduct-to-plasma ratio (RPT) that differs by germline BRCA1/2 status."
  )
  reference <- paste(
    "Bartelink IH, Prideaux B, Krings G, Wilmes L, Lee PRE, Bo P, Hwang B,",
    "Koch A, Zijp T, Jones L, van 't Veer L, Wolf D, Iagaru A, Dartois V,",
    "Glynne-Jones R, Joe BN, Esserman LJ, Benz CC, Hylton NM. Heterogeneous",
    "drug penetrance of veliparib and carboplatin measured in triple negative",
    "breast tumors. Breast Cancer Res. 2017;19(1):107.",
    "doi:10.1186/s13058-017-0896-4 (PMID 28893315; PMCID PMC5594551).",
    "Parameters from Additional file 1, Table S2 and its structural equation."
  )
  vignette <- "Bartelink_2017_veliparib_carboplatin"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "mg/L"
  )

  # Carrier adduct ratio extends the registered lkp_<tissue> family with germline
  # BRCA status; the non-carrier reference uses the bare lkp_pbmc.
  paper_specific_parameters <- c("lkp_pbmc_carrier")

  compartmentData <- list(
    central = list(
      analyte = "carboplatin",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "carboplatin",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral2 = list(
      analyte = "carboplatin",
      units = "mg/L",
      specimen = "plasma",
      verified = TRUE
    ),
    pbmc = list(
      analyte = "platinum-DNA adducts",
      units = "mg/L",
      specimen = "blood cell",
      verified = TRUE
    )
  )

  covariateData <- list(
    COMBO_TALAZOPARIB = list(
      description = "Concomitant talazoparib indicator (1 = carboplatin given with daily talazoparib from day 2, 0 = single-agent carboplatin on day 1)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single-agent carboplatin, day 1)",
      notes = paste(
        "Selects the combination-day clearance (5.33 L/h) over the single-agent",
        "day-1 clearance (5.2 L/h); a 2.5% difference the authors report as no",
        "PARP-inhibitor-platinum PK interaction."
      ),
      source_name = "TALAZOPARIB"
    ),
    BRCA_GERMLINE_MUT = list(
      description = "Germline BRCA1/2 pathogenic-variant carrier indicator (1 = carrier, 0 = non-carrier)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-carrier)",
      notes = paste(
        "Carrier status for a germline BRCA1 or BRCA2 pathogenic variant.",
        "Distinct from the somatic tumour-genotype TUM_*_MUT family (e.g.",
        "TUM_BRAF_MUT): germline and somatic status are not interchangeable.",
        "Selects the adduct-to-plasma ratio RPT printed in Table S2 (carriers",
        "0.40%, non-carriers 1.20%). See the vignette Errata: this table",
        "direction is the opposite of the Abstract, Results prose, Fig. 5b and",
        "Fig. S14, which all show higher adduct formation in carriers."
      ),
      source_name = "GBRCA"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 19L,
    n_studies = 1L,
    disease_state = "Adults with advanced solid tumours (phase 1 trial NCT02358200).",
    dose_range = paste(
      "Carboplatin targeted to AUC 1.5 mg.min/mL as a single agent on day 1,",
      "then weekly combined with talazoparib 0.75 mg daily from day 2; doses",
      "held and reduced for grade 3/4 toxicity."
    ),
    regions = "USA",
    notes = paste(
      "Full plasma carboplatin profiles in the first 3 patients (51 samples),",
      "platinum adducts in 52 PBMC samples from 19 patients up to 15 days post",
      "dose. GFR 60-151 mL/min, BSA 1.58-2.0 m^2. NONMEM VII FOCEI. Plasma",
      "half-life 2.1 h; no between-patient variability on the plasma PK."
    )
  )

  ini({
    lcl <- log(5.2)
    label("Clearance, single-agent day 1 (L/h)") # Table S2: CLday1 5.2 L/h (RSE 10%)
    cov_talazoparib_cl <- log(5.33 / 5.2)
    label("Fractional change in log-clearance with talazoparib (unitless)") # Table S2: CLday15 5.33 L/h (RSE 13%) with daily talazoparib from day 2
    lvc <- log(0.935)
    label("Central volume of distribution V1 (L)") # Table S2: V1 0.935 L (RSE 49%)
    lq <- log(0.324)
    label("Intercompartmental clearance to the slow peripheral Q (L/h)") # Table S2: Q 0.324 L/h (RSE 61%)
    lvp <- log(52.8)
    label("Slow peripheral volume of distribution V2 (L)") # Table S2: V2 52.8 L (RSE 25%)
    lq2 <- log(16.7)
    label("Intercompartmental clearance to the fast peripheral Q2 (L/h)") # Table S2: Q2 16.7 L/h (RSE 29%)
    lvp2 <- log(7.97)
    label("Fast peripheral volume of distribution V3 (L)") # Table S2: V3 7.97 L (RSE 9%)

    lke0 <- log(0.0156)
    label("Plasma-to-PBMC adduct formation rate KPT (1/h)") # Table S2: KPT 0.0156 printed 'L/h', modelled 1/h (RSE 2%)
    lkp_pbmc <- log(0.0120)
    label("Adduct-to-plasma ratio RPT, non-carrier reference (fraction)") # Table S2: RPT non-carriers 1.20% (RSE 56%)
    lkp_pbmc_carrier <- log(0.0040)
    label("Adduct-to-plasma ratio RPT, germline BRCA1/2 carrier (fraction)") # Table S2: RPT gBRCA 1/2 0.40% (RSE 77%); see Errata for the direction contradiction

    etalkp_pbmc ~ 2.402 # Table S2: IIV on platinum adduct formation RPT 317% CV (no RSE); log(3.17^2+1)

    propSd <- 0.28
    label("Proportional residual error, plasma carboplatin (fraction)") # Table S2: proportional residual error plasma carboplatin 28% (RSE 26%)
    propSd_Cadducts <- 1.10
    label("Proportional residual error, PBMC adducts (fraction)") # Table S2: proportional residual error adduct formation 110% (RSE 6%)
  })

  model({
    cl <- exp(lcl + cov_talazoparib_cl * COMBO_TALAZOPARIB)
    vc <- exp(lvc)
    q <- exp(lq)
    vp <- exp(lvp)
    q2 <- exp(lq2)
    vp2 <- exp(lvp2)
    kpt <- exp(lke0)

    # Adduct-to-plasma ratio (RPT), selected by germline BRCA1/2 status
    # (non-carrier reference); large between-patient variability on formation.
    rpt_pbmc <-
      (exp(lkp_pbmc) * (1 - BRCA_GERMLINE_MUT) +
        exp(lkp_pbmc_carrier) * BRCA_GERMLINE_MUT) *
      exp(etalkp_pbmc)

    Cc <- central / vc

    # Three-compartment plasma carboplatin disposition.
    d/dt(central) <- -cl / vc * central -
      q / vc * central + q / vp * peripheral1 -
      q2 / vc * central + q2 / vp2 * peripheral2
    d/dt(peripheral1) <- q / vc * central - q / vp * peripheral1
    d/dt(peripheral2) <- q2 / vc * central - q2 / vp2 * peripheral2
    # PBMC platinum-adduct effect compartment (Eq. 1): dCadducts/dt =
    # KPT*(RPT*Cplasma - Cadducts).
    d/dt(pbmc) <- kpt * (rpt_pbmc * Cc - pbmc)

    Cadducts <- pbmc
    Cc ~ prop(propSd)
    Cadducts ~ prop(propSd_Cadducts)
  })
}
