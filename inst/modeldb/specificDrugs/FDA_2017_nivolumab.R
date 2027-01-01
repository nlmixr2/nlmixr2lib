FDA_2017_nivolumab <- function() {
  description <- "Two-compartment population PK model with sigmoidal time-varying clearance for intravenous nivolumab (anti-PD-1 IgG4) in patients with hepatocellular carcinoma and other advanced solid tumors (FDA BLA 125554/S-041, 2017)"
  reference <- "U.S. Food and Drug Administration. BLA 125554/S-041 (Opdivo, nivolumab) Clinical Pharmacology and Biopharmaceutics Review (Reference ID 4143404; signed August 23-24, 2017; approval date September 22, 2017). Sponsor (Bristol-Myers Squibb Company) PopPK analysis, Section 5, Table 3. https://www.accessdata.fda.gov/drugsatfda_docs/nda/2017/125554Orig1s041.pdf"
  vignette <- "FDA_2017_nivolumab"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    central = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE),
    peripheral1 = list(analyte = "nivolumab", units = "mg", specimen = "serum", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Baseline body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (0.529) and on VC (0.734) with reference weight 80 kg (Table 3 footnote b). Pooled analysis median 74 kg (5th-95th percentile 50-109.5 kg, Figure 5); HCC cohort median 70.8 kg (Section 2.5).",
      source_name = "BBWT"
    ),
    CRCL = list(
      description = "Baseline estimated glomerular filtration rate, BSA-normalized",
      units = "mL/min/1.73 m^2",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (0.158) with reference 90 mL/min/1.73 m^2 (Table 3 footnote b). Stored under the canonical CRCL; source column is GFR (estimated GFR). Pooled analysis median 87.2 mL/min/1.73 m^2 (5th-95th percentile 49.1-112.4 mL/min/1.73 m^2, Figure 5).",
      source_name = "GFR"
    ),
    SEXF = list(
      description = "Biological sex indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (male)",
      notes = "Exponential effect on CL (-0.208) and on VC (-0.142); female subjects have lower CL and lower VC than the male reference (Table 3 footnote b; Figure 5). Pooled dataset: 364 female (32.6%) and 753 male (67.4%) of 1,117 subjects (Figure 5).",
      source_name = "Sex"
    ),
    ECOG_GE1 = list(
      description = "Baseline Eastern Cooperative Oncology Group performance-status indicator (1 if PS > 0, else 0)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (ECOG performance status = 0)",
      notes = "Exponential effect on CL (0.0747; exp(0.0747) = 1.078). Pooled dataset: 679 with PS > 0 (60.8%) and 438 with PS = 0 (39.2%) of 1,117 subjects (Figure 5). Renamed from source column PS to canonical ECOG_GE1.",
      source_name = "PS"
    ),
    TUMTP_OTHER = list(
      description = "Tumor-type indicator: solid tumors other than NSCLC 2L+ and HCC",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC 2L+, the reference tumor type; Table 3 footnote b)",
      notes = "Exponential effect on CL (0.0642; exp(0.0642) = 1.066). Pooled dataset: 324 OTHER (non-NSCLC 2L+, non-HCC solid tumors from MDX-1106-01 and MDX-1106-03 such as melanoma and renal cell carcinoma), 539 NSCLC 2L+ (reference), and 254 HCC of 1,117 subjects (Section 2.1, Section 5, Figure 5). Renamed from source 'Tumor Type (OTHER)' to canonical TUMTP_OTHER.",
      source_name = "Tumor Type (OTHER)"
    ),
    RACE_ASIAN = list(
      description = "Race indicator: Asian",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (non-Asian; white or other, defined in Table 3 footnote b as not African American and not Asian)",
      notes = "Exponential effect on CL (-0.0630; exp(-0.0630) = 0.939). Pooled dataset: 135 Asian subjects (12.1% of 1,117; Figure 5). Renamed from source 'Race (Asian)' to canonical RACE_ASIAN.",
      source_name = "Race (Asian)"
    ),
    TUMTP_HCC = list(
      description = "Tumor-type indicator: hepatocellular carcinoma (HCC)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (NSCLC 2L+, the reference tumor type; Table 3 footnote b)",
      notes = "Exponential effect on baseline CL (-0.0211; exp(-0.0211) = 0.979, ~2% difference vs NSCLC 2L+) and exponential effect on T50 of time-varying CL (1.38; exp(1.38) = 3.975, increasing typical T50 from 1530 h [~2 months] to 6082 h [~8 months]; Section 5 text below Table 3). Pooled dataset: 254 HCC subjects from study CA209040 (22.7% of 1,117; Figure 5).",
      source_name = "Tumor Type (HCC)"
    ),
    ALB = list(
      description = "Baseline serum albumin concentration",
      units = "g/L",
      type = "continuous",
      reference_category = NULL,
      notes = "Power scaling on CL (-0.800) with reference 4 g/dL (= 40 g/L; Table 3 footnote b). Stored in canonical SI units (g/L); model() applies inline conversion alb_gdL <- ALB * 0.1 to match the source 4 g/dL calibration. Pooled analysis median 3.9 g/dL = 39 g/L (5th-95th percentile 3.0-4.7 g/dL = 30-47 g/L, Figure 5).",
      source_name = "Baseline Albumin"
    )
  )

  covariatesDataExcluded <- list(
    TUMOR_SIZE_BASE = list(
      description = "Baseline tumor burden (sum of diameters of target lesions)",
      units = "cm",
      type = "continuous",
      reference_category = NULL,
      notes = "Evaluated only in the sponsor's tumor-burden sensitivity analysis (Figure 5, median 8.6 cm, 5th-95th percentile 2.2-22.5 cm) and not included in the Table 3 Full Model parameter table; review Conclusions note the tumor burden effect on CL in prior-sorafenib HCC subjects was within +/-20%.",
      source_name = "Tumor Burden"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 1117L,
    n_studies = 6L,
    age_range = "Adults; pooled PopPK age range not tabulated in the Clinical Pharmacology review (CA209040 HCC efficacy cohort N = 154: median 63 years, range 19-81 years; Clinical Review Table 1)",
    weight_range = "50-109.5 kg (5th-95th percentile, pooled PopPK dataset; Figure 5)",
    weight_median = "74 kg (pooled PopPK dataset, Figure 5); 70.8 kg (CA209040 HCC subjects, Section 2.5)",
    sex_female_pct = 32.6,
    race_ethnicity = "Asian 135/1117 (12.1%); non-Asian 982/1117 (87.9%) in the pooled PopPK dataset (Figure 5). In CA209040 HCC efficacy cohort (N = 154, Clinical Review Table 1): Asian 52%, White 46%, Other 1.9%.",
    renal_function = "Baseline eGFR median 87.2 mL/min/1.73 m^2 (5th-95th percentile 49.1-112.4 mL/min/1.73 m^2; Figure 5)",
    hepatic_function = "CA209040 HCC PopPK subset by NCI hepatic dysfunction criteria (Section 2.2, Figure 3): normal 88, mild 152, moderate 13; pooled mild hepatic impairment also included 92 non-HCC patients (Section 3, Labeling 12.3). Baseline serum albumin median 3.9 g/dL = 39 g/L (5th-95th percentile 3.0-4.7 g/dL = 30-47 g/L; Figure 5).",
    performance_status = "ECOG PS = 0: 438/1117 (39.2%); ECOG PS > 0: 679/1117 (60.8%) (Figure 5)",
    disease_state = "Advanced solid tumors receiving nivolumab monotherapy: NSCLC 2L+ 539 (48.3%), other solid tumors 324 (29.0%), and advanced hepatocellular carcinoma (HCC, CA209040) 254 (22.7%) (Figure 5).",
    dose_range = "Nivolumab 0.1 to 10 mg/kg IV monotherapy (60-minute infusion; Q2W in CA209040; bridging simulation compares 3 mg/kg Q2W vs 240 mg flat Q2W)",
    regions = "Global multicenter clinical trials (MDX-1106-01, MDX-1106-03, CA209063, CA209017, CA209057, and CA209040)",
    notes = "PopPK model fitted by the sponsor (Bristol-Myers Squibb Company) and reviewed by FDA Division of Pharmacometrics / Division of Clinical Pharmacology V in BLA 125554/S-041 (Clinical Pharmacology Review Section 5, Table 3, and Figure 5). Pooled sample size N = 1,117 is verified identically across sex (364 + 753), performance status (679 + 438), and tumor type (254 + 539 + 324) counts printed in Figure 5."
  )

  ini({
    # Structural PK parameters at the reference covariates (Table 3 footnote b):
    # male, WT = 80 kg, eGFR = 90 mL/min/1.73 m^2, serum albumin = 4 g/dL (40 g/L),
    # ECOG PS = 0, tumor type = NSCLC 2L+, race = white or other (non-Asian).
    # CL and Q are reported in mL/h in Table 3 and converted to L/h (/ 1000) so
    # central / vc gives mg/L = ug/mL and micro-constants have units 1/h.
    lcl <- log(11.6 / 1000)
    label("Baseline clearance CL at reference covariates (L/h)") # FDA BLA 125554/S-041 ClinPharm Review Table 3: CL = 11.6 mL/h (%RSE 4.36)
    lvc <- log(4.27)
    label("Central volume of distribution VC at reference covariates (L)") # FDA BLA 125554/S-041 ClinPharm Review Table 3: VC = 4.27 L (%RSE 1.36)
    lq <- log(33.1 / 1000)
    label("Intercompartmental clearance Q (L/h)") # FDA BLA 125554/S-041 ClinPharm Review Table 3: Q = 33.1 mL/h (%RSE 8.96)
    lvp <- log(3.06)
    label("Peripheral volume of distribution VP (L)") # FDA BLA 125554/S-041 ClinPharm Review Table 3: VP = 3.06 L (%RSE 4.10)

    # Covariate effects on baseline CL (Table 3: power form for continuous
    # covariates marked superscript c; exponential form for categorical
    # covariates marked superscript d).
    cov_wt_cl <- 0.529
    label("Power exponent of baseline body weight on CL (unitless)") # Table 3: CL: Power of BBWT on CL = 0.529 (%RSE 11.4)
    cov_crcl_cl <- 0.158
    label("Power exponent of baseline eGFR on CL (unitless)") # Table 3: CL: Power of GFR on CL = 0.158 (%RSE 29.9)
    cov_sexf_cl <- -0.208
    label("Exponential coefficient of female sex on CL (unitless)") # Table 3: CL: Sex Effect on CL = -0.208 (%RSE 14.8)
    cov_ecog_ge1_cl <- 0.0747
    label("Exponential coefficient of ECOG PS > 0 on CL (unitless)") # Table 3: CL: PS Effect on CL = 0.0747 (%RSE 33.3)
    cov_tumtp_other_cl <- 0.0642
    label("Exponential coefficient of OTHER tumor type on CL, versus NSCLC 2L+ (unitless)") # Table 3: CL: Tumor Type (OTHER) Effect on CL = 0.0642 (%RSE 49.0)
    cov_race_asian_cl <- -0.0630
    label("Exponential coefficient of Asian race on CL (unitless)") # Table 3: CL: Race (Asian) Effect on CL = -0.0630 (%RSE 60.2)
    cov_tumtp_hcc_cl <- -0.0211
    label("Exponential coefficient of HCC tumor type on CL, versus NSCLC 2L+ (unitless)") # Table 3: CL: Tumor Type (HCC) Effect on CL = -0.0211 (%RSE 203)
    cov_alb_cl <- -0.800
    label("Power exponent of baseline serum albumin on CL (unitless)") # Table 3: CL: Baseline Albumin Effect on CL = -0.800 (%RSE 11.9)

    # Covariate effects on VC (Table 3).
    cov_wt_vc <- 0.734
    label("Power exponent of baseline body weight on VC (unitless)") # Table 3: VC: Power of BBWT on VC = 0.734 (%RSE 6.63)
    cov_sexf_vc <- -0.142
    label("Exponential coefficient of female sex on VC (unitless)") # Table 3: VC: Sex Effect on VC = -0.142 (%RSE 19.1)

    # Time-varying clearance: sigmoidal Emax function of time since first dose.
    # Section 5 text below Table 3 confirms maximal fractional decrease is
    # 1 - exp(EMAX) = 1 - exp(-0.302) = 26.1% (~26%) and T50 is ~2 months
    # (1530 h = 63.75 days) in NSCLC/other solid tumors vs ~8 months
    # (1530 * exp(1.38) = 6082 h = 253.4 days) in HCC.
    cl_time_max <- -0.302
    label("Maximal change in log-clearance at time-effect saturation (unitless)") # Table 3: EMAX: Time-varying CL = -0.302 (%RSE 21.1)
    lcl_t50 <- log(1530)
    label("Time to half-maximal change in CL for reference tumor types (h)") # Table 3: T50: Time-varying CL = 1530 h (%RSE 17.9)
    cov_tumtp_hcc_cl_t50 <- 1.38
    label("Exponential coefficient of HCC tumor type on T50 (unitless)") # Table 3: T50: Tumor Type (HCC) Effect on T50 = 1.38 (%RSE 22.2)
    cl_time_hill <- 1.63
    label("Hill sigmoidicity exponent for time-varying CL (unitless)") # Table 3: HILL: Coefficient for Time-varying CL = 1.63 (%RSE 17.8)

    # Inter-individual variability (Table 3, Interindividual Variability column).
    # Estimates are variances/covariance: omega^2_CL = 0.103 (%RSE 8.95, shrinkage 16.7%),
    # omega^2_VC = 0.0938 (%RSE 18.1, shrinkage 19.8%), cov(VC, CL) = 0.0476 (%RSE 15.0,
    # correlation r = 0.484), omega^2_VP = 0.193 (%RSE 14.9, shrinkage 43.6%),
    # omega^2_EMAX = 0.165 (%RSE 26.6, shrinkage 47.1%, additive on linear EMAX).
    # Q, T50, and HILL had no IIV estimated (Table 3: NE).
    etalcl + etalvc ~ c(
      0.103,
      0.0476, 0.0938
    ) # Table 3: IIV CL = 0.103, cov(IIV in VC, IIV in CL) = 0.0476, IIV VC = 0.0938
    etalvp ~ 0.193 # Table 3: IIV VP = 0.193 (%RSE 14.9)
    etacl_time_max ~ 0.165 # Table 3: IIV EMAX = 0.165 (%RSE 26.6; additive IIV on linear EMAX)

    # Residual variability (Table 3, Residual Variability column).
    # Table 3 prints 0.0529 (%RSE 4.07, epsilon shrinkage 12.9%) in the
    # variance column (Final Parameter Estimate = NE); sqrt(0.0529) = 0.230 (23.0% CV).
    propSd <- sqrt(0.0529)
    label("Proportional residual error SD (fraction)") # Table 3: RV: Residual Error (Proportional) variance = 0.0529 (%RSE 4.07) -> SD = 0.230
  })

  model({
    # 1. Derived unit conversion: canonical ALB (g/L) -> source calibration (g/dL)
    alb_gdL <- ALB * 0.1

    # 2. Individual baseline PK parameters at t = 0
    cl_base <- exp(lcl + etalcl) *
      (WT / 80)^cov_wt_cl *
      (CRCL / 90)^cov_crcl_cl *
      (alb_gdL / 4)^cov_alb_cl *
      exp(cov_sexf_cl * SEXF) *
      exp(cov_ecog_ge1_cl * ECOG_GE1) *
      exp(cov_tumtp_other_cl * TUMTP_OTHER) *
      exp(cov_race_asian_cl * RACE_ASIAN) *
      exp(cov_tumtp_hcc_cl * TUMTP_HCC)

    vc <- exp(lvc + etalvc) *
      (WT / 80)^cov_wt_vc *
      exp(cov_sexf_vc * SEXF)

    q <- exp(lq)
    vp <- exp(lvp + etalvp)

    # Time-varying clearance (t = time since first dose in hours; place first dose at t = 0)
    cl_t50 <- exp(lcl_t50 + cov_tumtp_hcc_cl_t50 * TUMTP_HCC)
    cl_time_max_i <- cl_time_max + etacl_time_max
    cl <- cl_base * exp(cl_time_max_i * t^cl_time_hill / (cl_t50^cl_time_hill + t^cl_time_hill))

    # 3. Micro-constants (1/h)
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # 4. Two-compartment linear ODE system
    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    # 5. Observation and proportional residual error (mg / L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
