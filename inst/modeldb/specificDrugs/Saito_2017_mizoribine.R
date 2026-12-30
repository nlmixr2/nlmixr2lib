Saito_2017_mizoribine <- function() {
  description <- paste(
    "One-compartment oral population PK model for mizoribine in adult Japanese",
    "patients with kidney disease (Saito 2017); first-order absorption with",
    "absorption lag time, apparent volume of distribution V/F proportional to",
    "body weight, and apparent oral clearance CL/F proportional to creatinine",
    "clearance. Only typical fixed-effect parameters were published in the",
    "source; inter-individual variability is omitted and residual error is",
    "encoded as fixed(0).",
    sep = " "
  )
  reference <- paste(
    "Saito T, Iwano M, Matsumoto K, Mitarai T, Yokoyama H, Yorioka N,",
    "Nishi S, Yoshimura A, Sato H, Ogahara S, Sasatomi Y, Kataoka Y,",
    "Ueda S, Koyama A, Maruyama S, Nangaku M, Imai E, Matsuo S, Tomino Y.",
    "Mizoribine therapy combined with steroids and mizoribine blood",
    "concentration monitoring for idiopathic membranous nephropathy with",
    "steroid-resistant nephrotic syndrome.",
    "Clin Exp Nephrol. 2017;21(6):961-970.",
    "doi:10.1007/s10157-016-1340-2",
    sep = " "
  )
  vignette <- "Saito_2017_mizoribine"
  units <- list(time = "h", dosing = "mg", concentration = "ug/mL")

  compartmentData <- list(
    depot = list(
      analyte = "mizoribine",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "mizoribine",
      units = "mg",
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
        "Linear through-origin scaling on apparent volume of distribution:",
        "V/F (L) = theta_2 * WT (Methods equation and Table 4).",
        "PPK cohort (n = 64; Table 3a): mean 57.0 kg, SD 12.4 kg,",
        "median 56.7 kg, range 27.8-93.6 kg.",
        sep = " "
      ),
      source_name = "WT"
    ),
    CRCL = list(
      description = "Creatinine clearance, raw mL/min (not BSA-normalized)",
      units = "mL/min",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear through-origin scaling on apparent oral clearance:",
        "CL/F (mL/min) = 2.10 * CLcr (Table 4), converted to L/h inside",
        "model() via * (60 / 1000) to match Results text",
        "('2.1 x CLcr x 60/1000 L/h'). PPK cohort (n = 64; Table 3a):",
        "mean 71.9 mL/min, SD 41.1 mL/min, median 67.2 mL/min,",
        "range 8.4-269.9 mL/min. The source does not state whether CLcr",
        "was measured or calculated by Cockcroft-Gault.",
        sep = " "
      ),
      source_name = "CLcr"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 64L,
    n_studies = 1L,
    n_observations = 304L,
    age_range = "19.0-80.0 years (mean 53.8, SD 14.9)",
    age_median = "54.5 years",
    weight_range = "27.8-93.6 kg (mean 57.0, SD 12.4)",
    weight_median = "56.7 kg",
    sex_female_pct = 51.6,
    race_ethnicity = "Japanese (Fukuoka University Hospital PPK cohort, Japan; not tabulated)",
    disease_state = paste(
      "Adult patients with kidney disease (n = 64; Table 3 footnote):",
      "membranous nephropathy (26), SLE (12), IgA nephropathy (7),",
      "kidney transplantation (7), focal segmental glomerulosclerosis (5),",
      "minimal change nephrotic syndrome (2), dermatomyositis (2),",
      "rheumatoid arthritis (2), Henoch-Schoenlein purpura nephritis (1).",
      "Clinical trial application cohort: 37 adults with idiopathic",
      "membranous nephropathy and steroid-resistant nephrotic syndrome",
      "(22 monitored for serum mizoribine C0-4).",
      sep = " "
    ),
    dose_range = paste(
      "Clinical trial (IMN with SRNS): oral mizoribine 150 mg once daily",
      "after breakfast (Group 1, n = 19; 12 PK-monitored) or 50 mg three",
      "times daily after meals (Group 2, n = 18; 10 PK-monitored) combined",
      "with prednisolone. Doses for the 64-patient Fukuoka University",
      "Hospital PPK dataset are not separately tabulated.",
      sep = " "
    ),
    regions = "Japan (PPK cohort: Fukuoka University Hospital; IMN randomized trial: 23 kidney centers in Japan)",
    renal_function = paste(
      "Creatinine clearance (CLcr) mean 71.9 (SD 41.1, median 67.2,",
      "range 8.4-269.9) mL/min; serum creatinine mean 1.1 (SD 0.6,",
      "median 0.9, range 0.5-3.5) mg/dL (Table 3a).",
      sep = " "
    ),
    notes = paste(
      "Demographics from Table 3a (n = 64 adult patients with kidney",
      "disease, male/female 31:33). Methods and Table 3b report 304",
      "sampling points (0, 1, 2, 3, 4, 6, 8, 12, 24 h: 56, 39, 59, 46,",
      "55, 25, 3, 13, 8 points), whereas Table 4 reports 315 samples.",
      "Serum mizoribine assayed by HPLC (LOQ 0.05 ug/mL). NONMEM was",
      "used following Honda 2006 and Ishida 2011; inter-individual",
      "variability and residual error magnitudes were not reported.",
      sep = " "
    )
  )

  ini({
    # Structural parameters -- Saito 2017 Table 4 ('Adult patients with kidney
    # disease') and Results ('PPK parameters of MZR'). Inter-individual
    # variability variances and parameter standard errors were not reported.
    ltlag <- log(0.675); label("Absorption lag time (h)") # Table 4 ALAG = 0.675 h; Results text
    lka   <- log(0.723); label("Absorption rate constant (1/h)") # Table 4 KA = 0.723 h^-1; Results text
    lvc   <- log(0.744); label("Apparent volume of distribution per kg body weight, (V/F)/WT (L/kg)") # Table 4 V/F = 0.744 * WT (L); Methods Eq. 2
    lcl   <- log(2.10);  label("Apparent oral clearance per unit creatinine clearance, (CL/F)/CLcr (unitless)") # Table 4 CL/F (mL/min) = 2.10 * CLcr; Results text: 2.1 * CLcr * 60/1000 L/h

    # Residual error -- neither the residual error structure nor its magnitude
    # was reported in Saito 2017. Set to zero per standing policy for
    # unreported residual variability; see vignette Assumptions and deviations.
    propSd <- fixed(0); label("Proportional residual error; not published (fraction)") # Not reported in Saito 2017
  })

  model({
    # 1. Derived covariate terms: convert CRCL from mL/min to L/h (x 60/1000),
    #    matching Results text: CL/F = 2.1 x CLcr x 60/1000 L/h.
    crcl_lh <- CRCL * (60 / 1000)

    # 2. Individual PK parameters (typical values only; IIV variances were not
    #    published in Saito 2017).
    tlag <- exp(ltlag)
    ka   <- exp(lka)
    vc   <- exp(lvc) * WT
    cl   <- exp(lcl) * crcl_lh

    # 3. Micro-constants
    kel <- cl / vc

    # 4. ODE system (one-compartment oral model with first-order absorption)
    d/dt(depot)   <- -ka * depot
    d/dt(central) <-  ka * depot - kel * central

    # 5. Absorption lag time
    alag(depot) <- tlag

    # 6. Observation and residual error (dose in mg, vc in L -> Cc in mg/L = ug/mL)
    Cc <- central / vc
    Cc ~ prop(propSd)
  })
}
