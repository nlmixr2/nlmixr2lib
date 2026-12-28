FDA_2011_darunavir <- function() {
  description <- paste(
    "Two-compartment population PK model for ritonavir-boosted oral darunavir",
    "with alpha-1-acid glycoprotein (AAG)-dependent apparent clearance and",
    "allometric body-weight scaling on CL/F and V2/F, fitted by the sponsor",
    "(Tibotec, Inc.) across HIV-1-infected pediatric (3 to <18 years) and",
    "adult patients in FDA NDA 202895 (2011)."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. Clinical Pharmacology",
    "Review (Pediatric Clinical Pharmacology Review and Pharmacometrics",
    "Review, Section 4), Prezista (darunavir) oral suspension 100 mg/mL,",
    "NDA 202895 ORIG-1 (with NDA 21976 SDN 201 / S-20), signed 2011-09-06,",
    "decision date 2011-12-16, Reference ID 3011060.",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/202895-Darunavir-Clinpharm-BPCA.pdf.",
    "Sponsor population PK model parameters from Pharmacometrics Review",
    "Section 3, Table 5 (page 60)."
  )
  vignette <- "FDA_2011_darunavir"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot       = list(analyte = "darunavir", units = "mg", specimen = "administration site", verified = TRUE),
    central     = list(analyte = "darunavir", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "darunavir", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description        = "Baseline body weight",
      units              = "kg",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Power allometric scaling referenced to 70 kg on CL/F (exponent 0.524)",
        "and V2/F (exponent 0.867); Q/F and V3/F are not weight-scaled.",
        "Pharmacometrics Review Section 3, page 60."
      ),
      source_name        = "WT"
    ),
    AAG = list(
      description        = "Serum alpha-1-acid glycoprotein concentration",
      units              = "g/L",
      type               = "continuous",
      reference_category = NULL,
      notes              = paste(
        "Canonical AAG unit is g/L (1 g/L = 100 mg/dL). Table 5 (page 60)",
        "reports KAFF = 0.0304 dL/mg with AAG in mg/dL; converted to canonical",
        "L/g: cov_aag_cl = 0.0304 * 100 = 3.04 L/g. Linear-binding inverse-",
        "saturation effect on CL/F: CL/F is multiplied by",
        "1 / (1 + cov_aag_cl * AAG)."
      ),
      source_name        = "AAG"
    )
  )

  population <- list(
    species        = "human",
    n_subjects     = 95L,
    n_studies      = 4L,
    age_range      = "3 years to adult (TMC114-C228 pediatric cohort: 3.1-5.8 years, median 4.5 years)",
    weight_range   = "10 kg to adult (TMC114-C228 pediatric cohort: 11.9-19.8 kg, median 14.9 kg)",
    disease_state  = "HIV-1 infection (treatment-experienced)",
    dose_range     = paste(
      "20 mg/kg BID oral suspension (TMC114-C228, 3-<6 y),",
      "300-600 mg BID tablets (TMC114-C212, 6-<18 y), and",
      "600 mg BID tablets (TMC125-C206 and TMC125-C216, adults),",
      "coadministered with low-dose ritonavir"
    ),
    notes          = paste(
      "Pooled model-adjustment dataset (Pharmacometrics Review Table 4, page 59):",
      "555 plasma darunavir concentrations from 95 subjects across four trials:",
      "TMC114-C228 (ARIEL, ages 3-<6 y, N=24, Week 2, 5 samples/subject, 100 mg/mL oral suspension),",
      "TMC114-C212 (DELPHI, ages 6-<18 y, N=41, 5 samples/subject, 75 mg F027 and 300 mg F016 tablets),",
      "TMC125-C206 (DUET-1, adults, N=11, 8 samples/subject, 300 mg F016 tablets), and",
      "TMC125-C216 (DUET-2, adults, N=19, 8 samples/subject, 300 mg F016 tablets).",
      "Assay LOQ 5.00 ng/mL across all studies. Ritonavir was coadministered as a",
      "pharmacokinetic booster but ritonavir concentrations were not modeled.",
      "TMC114-C228 enrolled demographics (Clinical Pharmacology Review Table 5, page 34, N=27):",
      "12 female (44.4%), 15 male (55.6%); 66.7% Black or African American, 22.2% White,",
      "7.4% Black/White, 3.7% Asian; 37.0% Hispanic or Latino; median height 102.0 cm,",
      "median BMI 14.7 kg/m^2."
    )
  )

  ini({
    # Structural PK parameters -- Pharmacometrics Review Section 3, Table 5 (page 60)
    lcl      <- log(51.4);         label("Apparent intrinsic clearance CLint/F before AAG and WT effects (L/h)") # PM Review Table 5 (p. 60): CLint/F = 51.4 L/h (SEE 5.6%)
    lvc      <- log(131);          label("Apparent central volume V2/F at 70 kg reference weight (L)")          # PM Review Table 5 (p. 60): V2/F = 131 L (SEE 11%)
    lq       <- fixed(log(15.0));  label("Apparent intercompartmental clearance Q/F (L/h)")                     # PM Review Table 5 (p. 60): Q/F = 15.0 L/h (SEE '---', held from prior model)
    lvp      <- fixed(log(84.3));  label("Apparent peripheral volume V3/F (L)")                                 # PM Review Table 5 (p. 60): V3/F = 84.3 L (SEE '---', held from prior model)
    lka      <- fixed(log(0.455)); label("First-order absorption rate constant KA (1/h)")                        # PM Review Table 5 (p. 60): KA = 0.455 1/h (SEE '---', held from prior model)
    lfdepot  <- fixed(log(1.18));  label("Relative bioavailability correction Frel for commercial formulation (fraction)") # PM Review Table 5 (p. 60): Frel = 1.18 (SEE '---', from original adult model)

    # Covariate effects -- Pharmacometrics Review Section 3, Table 5 (page 60)
    cov_wt_cl  <- 0.524;             label("Allometric body-weight power exponent on CL/F (unitless)")            # PM Review Table 5 (p. 60): 'Influence of WT' on CLint/F = 0.524 (SEE 12%)
    cov_wt_vc  <- 0.867;             label("Allometric body-weight power exponent on V2/F (unitless)")            # PM Review Table 5 (p. 60): 'Influence of WT' on V2/F = 0.867 (SEE 16%)
    cov_aag_cl <- fixed(3.04);       label("AAG affinity constant KAFF on CL/F in canonical g/L units (L/g)")     # PM Review Table 5 (p. 60): KAFF of AAG = 0.0304 dL/mg (SEE '---') * 100 = 3.04 L/g

    # Inter-individual variability -- Table 5 reports %CV using sqrt(OMEGA)*100 approximation (OMEGA = (CV/100)^2)
    etalcl          ~ 0.0841                         # PM Review Table 5 (p. 60): IIV CLint/F = 29% CV -> 0.29^2 = 0.0841 (IIV SEE 19%)
    etalvc + etalka ~ c(0.2304, 0.247632, 0.5929)    # PM Review Table 5 (p. 60): IIV V2/F = 48% CV (0.2304, SEE 103%), IIV KA = 77% CV (0.5929, SEE 32%), footnote b corr = 0.67 -> cov = 0.67*0.48*0.77 = 0.247632
    etalq           ~ fixed(0.4225)                  # PM Review Table 5 (p. 60): IIV Q/F = 65% CV -> 0.65^2 = 0.4225 (IIV SEE '---', held from prior model)
    etalvp          ~ fixed(0.3136)                  # PM Review Table 5 (p. 60): IIV V3/F = 56% CV -> 0.56^2 = 0.3136 (IIV SEE '---', held from prior model)

    # Residual error -- proportional; Table 5 reports multiplicative variance 0.0623 (SEE 10%), converted to SD scale
    propSd   <- sqrt(0.0623);      label("Proportional residual error SD (fraction)")                           # PM Review Table 5 (p. 60): Residual Error variance = 0.0623 (SEE 10%) -> SD = sqrt(0.0623) = 0.2496
  })

  model({
    # Individual PK parameters (PM Review Section 3, page 60)
    #   CL/F_i = CLint/F * (1 / (1 + KAFF * AAG_i)) * (WT_i / 70)^cov_wt_cl * exp(etalcl) / Frel
    #   V2/F_i = V2/F * (WT_i / 70)^cov_wt_vc * exp(etalvc) / Frel
    # Frel is applied as bioavailability on depot (f(depot) = exp(lfdepot) = 1.18),
    # which divides all apparent clearances and volumes by Frel equivalently.
    cl <- exp(lcl + etalcl) / (1 + cov_aag_cl * AAG) * (WT / 70)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq + etalq)
    vp <- exp(lvp + etalvp)
    ka <- exp(lka + etalka)

    # Micro-constants
    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    # Two-compartment ODEs with first-order oral absorption
    d/dt(depot)       <- -ka * depot
    d/dt(central)     <-  ka * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-  k12 * central - k21 * peripheral1

    # Relative bioavailability correction for commercial tablet / suspension formulation
    f(depot) <- exp(lfdepot)

    # Plasma concentration: dose in mg, vc in L -> mg/L; * 1000 -> ng/mL (assay LOQ 5.00 ng/mL)
    Cc <- central / vc * 1000
    Cc ~ prop(propSd)
  })
}
