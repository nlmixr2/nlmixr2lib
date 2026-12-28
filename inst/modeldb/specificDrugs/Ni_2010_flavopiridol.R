Ni_2010_flavopiridol <- function() {
  description <- "Two-compartment population PK model for intravenous flavopiridol (alvocidib) in adults with relapsed chronic lymphocytic leukemia given the pharmacokinetically derived 30-minute bolus plus 4-hour infusion schedule (Ni 2010 final pharmacogenetic covariate model). Linear elimination; baseline total bilirubin (power, median-normalised) on inter-compartmental clearance, SLCO1B1 rs11045819 A-allele carriage (fractional change) on central volume, ABCC2 rs8187710 A-allele carriage (fractional change) on peripheral volume; IIV on CL, Q and V2, between-occasion variability on CL over two occasions, and proportional residual error."
  reference <- paste(
    "Ni W, Ji J, Dai Z, Papp A, Johnson AJ, Ahn S, Farley KL, Lin TS,",
    "Dalton JT, Li X, Jarjoura D, Byrd JC, Sadee W, Grever MR, Phelps MA.",
    "Flavopiridol pharmacogenetics: clinical and functional evidence for",
    "the role of SLCO1B1/OATP1B1 in flavopiridol disposition.",
    "PLoS One. 2010;5(11):e13792. doi:10.1371/journal.pone.0013792"
  )
  vignette <- "Ni_2010_flavopiridol"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    TBILI = list(
      description = "Baseline total serum bilirubin",
      units = "umol/L",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Time-fixed (pre-treatment value; Ni 2010 Figure 1 'baseline total",
        "bilirubin'). The canonical TBILI column is in umol/L; Ni 2010 modelled",
        "bilirubin in mg/dL, so model() converts with TBILI / 17.1 before the",
        "power function Q = theta_Q * (BIL / median)^0.939 (Methods Eq. 1;",
        "Table 7). The 0.68 mg/dL reference (11.6 umol/L) is the median of",
        "the 35-patient pharmacogenetic subset on which the final model was",
        "fitted (Table 1, range 0.39-1.52 mg/dL)."
      ),
      source_name = "BIL"
    ),
    SNP_SLCO1B1_RS11045819 = list(
      description = "SLCO1B1 rs11045819 (OATP1B1 T155P) carrier indicator (1 = A/C or A/A; 0 = C/C)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous C/C)",
      notes = paste(
        "Dichotomised genotype with heterozygotes pooled with the minor-allele",
        "homozygotes (Methods 'Population Pharmacokinetic Modeling'; Figure 2A",
        "groups 'C/C' versus 'A/A or A/C'). Fractional-change effect on V1",
        "(Methods Eq. 2): V1 = 60.6 * (1 + 0.417 * SNP) (Table 7), so carriers",
        "have a 42% larger central volume (85.9 L vs 60.6 L; Figure 2A)."
      ),
      source_name = "SLCO1B1_rs11045819"
    ),
    SNP_ABCC2_RS8187710 = list(
      description = "ABCC2 rs8187710 (MRP2 C1515Y) carrier indicator (1 = A/G or A/A; 0 = G/G)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (homozygous G/G)",
      notes = paste(
        "Dichotomised genotype, carriers of the polymorphic A allele coded 1",
        "(Discussion: '5 of 35 ... individuals were genotyped for the",
        "polymorphic A allele'; Figure 2C groups 'G/G' versus 'A/A or A/G').",
        "Fractional-change effect on V2 (Methods Eq. 2):",
        "V2 = 181 * (1 - 0.68 * SNP) (Table 7), so carriers have a 68% smaller",
        "peripheral volume (57.9 L vs 181 L). Figure 2C's axis label reads",
        "'ABCC2_rs17222568', but its caption, Tables 6-8 and the text all name",
        "rs8187710."
      ),
      source_name = "ABCC2_rs8187710"
    ),
    OCC = list(
      description = "Integer pharmacokinetic occasion index (1 or 2) for the between-occasion variability on clearance",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "PK was sampled on two occasions in patients who received an escalated",
        "dose (Methods 'Population Pharmacokinetic Modeling'); Table 8 lists",
        "one BOV variance 'OMEGA2/3 (IOV-CL)' shared by the two occasion",
        "slots. OCC = 1 for the first course, OCC = 2 for the second; a",
        "single-course simulation may use OCC = 1 throughout."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    central = list(analyte = "flavopiridol", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "flavopiridol", units = "mg", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 35L,
    n_studies = 1L,
    age_range = "39-84 years",
    age_median = "60 years",
    weight_range = "51.8-120.7 kg",
    weight_median = "82 kg",
    sex_female_pct = 25.7,
    race_ethnicity = "Not reported",
    disease_state = "Relapsed chronic lymphocytic leukemia (phase I study NCI-5746, NCT00058240, The Ohio State University)",
    dose_range = "Single-agent flavopiridol IV by the pharmacokinetically derived 4.5-hour schedule (30-minute bolus followed by a 4-hour infusion); some patients sampled again after dose escalation. Dose levels are not printed in Ni 2010.",
    regions = "United States",
    bsa_range = "1.54-2.41 m^2 (median 1.9)",
    bilirubin = "Baseline total bilirubin median 0.68 mg/dL (range 0.39-1.52)",
    sampling = "388 plasma flavopiridol concentrations from the 35 genotyped patients (reduced dataset); the base model was also fitted to the full dataset of 50 patients and 577 concentrations.",
    notes = "Demographics of the 35-patient pharmacogenetic subset from Ni 2010 Table 1 (26 male, 9 female). The structural base model was carried over from Phelps 2009 (Blood 113:2637) and re-estimated here."
  )

  ini({
    # Final model (Ni 2010 Table 7, reduced 35-patient dataset; Table 8 lists
    # the same estimates with bootstrap summaries).
    lcl <- log(30.9); label("Clearance CL (L/h)") # Table 7 'thetaCL (L/h)' 30.9 (CV 5.6%)
    lvc <- log(60.6); label("Central volume V1, SLCO1B1 rs11045819 C/C (L)") # Table 7 'thetaV1 (L)' 60.6 (CV 4.1%)
    lq <- log(8.5); label("Inter-compartmental clearance Q at bilirubin 0.68 mg/dL (L/h)") # Table 7 'thetaQ (L/h)' 8.5 (CV 11.5%)
    lvp <- log(181); label("Peripheral volume V2, ABCC2 rs8187710 G/G (L)") # Table 7 'thetaV2 (L)' 181 (CV 15.4%)

    cov_tbili_q <- 0.939; label("Power exponent of baseline total bilirubin on Q (unitless)") # Table 7 'thetaBIL (on Q)' 0.939 (CV 37.2%); Methods Eq. 1
    cov_snp_slco1b1_rs11045819_vc <- 0.417; label("Fractional change in V1 for SLCO1B1 rs11045819 A-allele carriers (unitless)") # Table 7 'thetaSLCO1B1_rs11045819 (on V1)' 0.417 (CV 34.1%); Methods Eq. 2
    cov_snp_abcc2_rs8187710_vp <- -0.68; label("Fractional change in V2 for ABCC2 rs8187710 A-allele carriers (unitless)") # Table 7 'thetaABCC2_rs8187710 (on V2)' -0.68 (CV 22.9%); Methods Eq. 2

    # BSV and BOV are reported as CV% (Table 7) and equal the OMEGA values
    # of Table 8 (0.18, 0.23, 0.57, 0.6), i.e. the SD of eta; variance = SD^2.
    etalcl ~ 0.031684 # Table 7 BSV CL 17.8% (Table 8 OMEGA1 0.18); 0.178^2
    etalq ~ 0.329476 # Table 7 BSV Q 57.4% (Table 8 OMEGA4 0.57); 0.574^2
    etalvp ~ 0.366025 # Table 7 BSV V2 60.5% (Table 8 OMEGA5 0.6); 0.605^2

    # Between-occasion variability on CL, two occasions sharing one variance
    # (Table 8 'OMEGA2/3 (IOV-CL)').
    etaiov_cl_1 ~ 0.054289 # Table 7 BOV CL 23.3% (Table 8 OMEGA2/3 0.23); 0.233^2
    etaiov_cl_2 ~ fixed(0.054289) # same variance as occasion 1 (Table 8 'OMEGA2/3')

    propSd <- 0.354; label("Proportional residual error (fraction)") # Table 7 'residual error' 35.4% (CV 8.2%)
  })
  model({
    # Baseline total bilirubin in the paper's mg/dL units (canonical TBILI is umol/L)
    tbili_mgdl <- TBILI / 17.1

    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    cl <- exp(lcl + etalcl + iov_cl)
    vc <- exp(lvc) * (1 + cov_snp_slco1b1_rs11045819_vc * SNP_SLCO1B1_RS11045819)
    q <- exp(lq + etalq) * (tbili_mgdl / 0.68)^cov_tbili_q
    vp <- exp(lvp + etalvp) * (1 + cov_snp_abcc2_rs8187710_vp * SNP_ABCC2_RS8187710)

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d / dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
