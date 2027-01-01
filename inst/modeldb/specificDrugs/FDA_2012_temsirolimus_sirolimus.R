FDA_2012_temsirolimus_sirolimus <- function() {
  description <- paste(
    "Two-compartment population PK model with first-order formation for",
    "whole-blood sirolimus (major active metabolite of temsirolimus) after",
    "60-minute weekly intravenous temsirolimus infusions in pediatric",
    "patients (28 days to 21 years) with relapsed or refractory solid tumors,",
    "from the FDA Office of Clinical Pharmacology pediatric exclusivity",
    "review of NDA 022088 Supplement 014 (Torisel, signed May 2012; sponsor",
    "Wyeth report RPT-10021 run525 on Study 3066K1-139-US, reproduced by the",
    "FDA pharmacometrics reviewer). Standalone metabolite model dosed into",
    "the depot compartment with the administered temsirolimus dose (mg) to",
    "yield apparent parameters (CL/F, V2/F, Q/F, V3/F) and first-order",
    "formation rate constant Ka. Apparent clearance scales with administered",
    "temsirolimus flat dose (reference 75 mg, exponent 0.187) with no",
    "additional body-weight effect; apparent central volume scales with body",
    "weight (reference 70 kg, exponent 0.477). Correlated log-normal BSV on",
    "CL/F and V2/F (r = 0.958), BSV on V3/F and Ka, BOV across two sampling",
    "occasions on Ka, V2/F and CL/F, and log-normal residual error on",
    "whole-blood concentrations. Companion parent model:",
    "FDA_2012_temsirolimus."
  )
  reference <- paste(
    "U.S. Food and Drug Administration, Office of Clinical Pharmacology",
    "(Fourie Zirkelbach J, Liu Q, Yu J, Garnett CE). Clinical Pharmacology",
    "and Pharmacometrics Review, NDA 022088 Supplement 014 (SDN 353,",
    "Efficacy Supplement, Pediatric Exclusivity; Torisel / temsirolimus",
    "injection, Wyeth), submission date 2011-12-02, signed 2012-05-07 and",
    "2012-05-08 (Reference ID 3127384; listed on Drugs@FDA under NDA 022088",
    "ORIG-1 original approval 2007-05-30). Study 3066K1-139-US, Sponsor",
    "Population Pharmacokinetics Report RPT-10021 (run525), Section 6.2",
    "and Table 11 (pp. 25, 27).",
    "URL: https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/022088_temsirolimus_clinpharm_bpca.pdf",
    sep = " "
  )
  vignette <- "FDA_2012_temsirolimus"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ng/mL"
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power scaling on apparent central volume V2/F with exponent 0.477,",
        "referenced to 70 kg (Table 11 footnote c, p. 27). No additional",
        "body-weight effect was retained on sirolimus CL/F (Section 4.1.1,",
        "p. 17)."
      ),
      source_name = "WT"
    ),
    DOSE = list(
      description = "Administered flat intravenous temsirolimus dose per weekly infusion",
      units = "mg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Use case (a) of the canonical DOSE register entry (per-subject or",
        "per-administration flat temsirolimus dose in mg). Power scaling on",
        "sirolimus apparent clearance CL/F with exponent 0.187, referenced",
        "to 75 mg (Table 11 footnote b, p. 27; Figure 11 x-axis 'Dose (mg)',",
        "p. 29). The same temsirolimus dose (mg) is dosed into the depot",
        "compartment (Section 6.2.2, p. 25)."
      ),
      source_name = "Dose"
    ),
    OCC = list(
      description = "Integer pharmacokinetic sampling-occasion index (1 or 2) for between-occasion variability on Ka, V2/F, and CL/F",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = paste(
        "Study 3066K1-139-US collected PK profiles on two occasions: OCC = 1",
        "for Cycle 1 Day 1 (single dose, Part 1) and OCC = 2 for Cycle 2",
        "Day 1 (multiple dose / steady state, Parts 1 and 2; Section 2.3.2.1,",
        "p. 6). Drives the two-occasion BOV terms on Ka (eta6, eta7), V2/F",
        "(eta8, eta9), and CL/F (eta10, eta11) in Table 11 (p. 27). For a",
        "single-occasion steady-state simulation, supply OCC = 2 throughout."
      ),
      source_name = "OCC"
    )
  )

  compartmentData <- list(
    depot = list(
      analyte = "temsirolimus",
      units = "mg",
      specimen = "administration site",
      verified = TRUE
    ),
    central = list(
      analyte = "sirolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "sirolimus",
      units = "mg",
      specimen = "whole blood",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 55L,
    n_observations = 473L,
    n_studies = 1L,
    studies = "Wyeth Protocol 3066K1-139-US (open-label 2-part Phase 1/2 trial; Part 1 dose escalation N = 19, Part 2 efficacy N = 52 enrolled with 35 multiple-dose PK subjects; Sponsor PPK Report RPT-10021).",
    age_range = "28 days to 21 years (Part 1 PK n = 19: 4-21 years, median 11, mean 12 SD 6; Part 2 multiple-dose PK n = 35: 28 days-21 years, median 8, mean 10 SD 6; Tables 1 and 4)",
    bsa_range = "0.54-2.01 m^2 (Part 1 n = 19: 0.65-2.00, mean 1.26 SD 0.46; Part 2 n = 35: 0.54-2.01, mean 1.17 SD 0.52; Tables 1 and 4)",
    weight_range = "Not tabulated in review; Figure 9 spans approximately 10-90 kg",
    sex_female_pct = 33.3,
    race_ethnicity = "Not reported in the FDA review",
    disease_state = "Pediatric patients with relapsed or refractory solid tumors (Part 2 cohorts: high-grade glioma, neuroblastoma, rhabdomyosarcoma)",
    dose_range = "10, 25, 75, and 150 mg/m^2 (Part 1) and 75 mg/m^2 (Part 2) IV temsirolimus over 60 min once weekly in 3-week cycles",
    regions = "United States / international (Protocol 3066K1-139-US)",
    notes = paste(
      "Table 9 (p. 25): 55 subjects, 485 post-dose whole-blood sirolimus",
      "samples available (6 not reported, 2 outliers excluded, 4 [0.8%]",
      "< LLOQ of 0.25 ng/mL, 473 >= LLOQ included). Sex counts from Part 1",
      "(11 M, 8 F; p. 6) and Part 2 PK (25 M, 10 F; p. 11) give 18/54",
      "(33.3%) female. Fitted by sponsor (Wyeth, RPT-10021 run525) and",
      "reproduced by FDA reviewer in NONMEM 7.2 (Section 7.1.2, p. 35)."
    )
  )

  ini({
    # Structural apparent PK parameters (dosed with temsirolimus mg;
    # FDA review Table 11, p. 27; Sponsor Report RPT-10021 p. 41, run525).
    lcl <- log(9.76); label("Apparent clearance CL/F at 75 mg dose (L/h)") # Table 11 (p. 27), theta1: CL/F = 9.76 L/hr (RSE 7%)
    lvc <- log(703);  label("Apparent central volume V2/F at 70 kg (L)") # Table 11 (p. 27), theta2: V2/F = 703 L (RSE 7.9%)
    lq  <- log(1.13); label("Apparent inter-compartmental clearance Q/F (L/h)") # Table 11 (p. 27), theta3: Q/F = 1.13 L/hr (RSE 32.8%)
    lvp <- log(74.8); label("Apparent peripheral volume V3/F (L)") # Table 11 (p. 27), theta4: V3/F = 74.8 L (RSE 25.4%)
    lkmet_temsirolimus_sirolimus <- log(1.60); label("First-order sirolimus formation rate constant Ka (1/h)") # Table 11 (p. 27), theta5: Ka = 1.60 1/hr (RSE 23.8%)

    # Covariate power exponents (Table 11, p. 27, footnotes b-c).
    cov_dose_cl <- 0.187; label("Power exponent of administered temsirolimus dose on CL/F (unitless)") # Table 11 (p. 27), theta7: Dose on CL/F = 0.187 (RSE 29.4%), footnote b
    cov_wt_vc   <- 0.477; label("Power exponent of body weight on V2/F (unitless)") # Table 11 (p. 27), theta10: WT on V2/F = 0.477 (RSE 11.7%), footnote c

    # Inter-individual variability (Table 11, p. 27; exponential error model,
    # Section 6.2.2, p. 25). CV% converted via omega^2 = log(CV^2 + 1):
    #   CL/F (eta2): 39.4% -> log(0.394^2 + 1) = 0.144306 (RSE 27.4%)
    #   V2/F (eta1): 39.0% -> log(0.390^2 + 1) = 0.141587 (RSE 24.9%)
    #   r(CL/F, V2/F) = 0.958 -> cov = 0.958 * sqrt(0.144306 * 0.141587) = 0.136937
    #   Q/F  (eta3): 0.0 (fixed) in Table 11; omitted here to keep OMEGA non-singular.
    #   V3/F (eta4): 59.6% -> log(0.596^2 + 1) = 0.303961 (RSE 65.6%)
    #   Ka/F (eta5): 71.1% -> log(0.711^2 + 1) = 0.409142 (RSE 20.4%)
    etalcl + etalvc ~ c(
      0.144306,
      0.136937, 0.141587
    ) # Table 11 (p. 27): BSV CL/F 39.4% (eta2), V2/F 39.0% (eta1), correlation 0.958
    etalvp ~ 0.303961 # Table 11 (p. 27), eta4: BSV of V3/F = 59.6% CV (RSE 65.6%)
    etalkmet_temsirolimus_sirolimus ~ 0.409142 # Table 11 (p. 27), eta5: BSV of Ka/F = 71.1% CV (RSE 20.4%)

    # Between-occasion variability across two PK sampling occasions
    # (Table 11, p. 27; NONMEM SAME across occasions):
    #   BOV Ka/F (eta6, eta7): 'same as above' = 71.1% CV -> 0.409142
    #   BOV V2/F (eta8, eta9): 8.1% CV (RSE 192.1%) -> log(0.081^2 + 1) = 0.0065395
    #   BOV CL/F (eta10, eta11): 7.7% CV (RSE 82.1%) -> log(0.077^2 + 1) = 0.0059115
    etaiov_kmet_temsirolimus_sirolimus_1 ~ fixed(0.409142) # Table 11 (p. 27), eta6: BOV of Ka/F occasion 1, same variance as BSV Ka/F (71.1% CV)
    etaiov_kmet_temsirolimus_sirolimus_2 ~ fixed(0.409142) # Table 11 (p. 27), eta7: BOV of Ka/F occasion 2, same variance as BSV Ka/F (71.1% CV)
    etaiov_vc_1 ~ 0.0065395 # Table 11 (p. 27), eta8: BOV of V2/F occasion 1 = 8.1% CV (RSE 192.1%)
    etaiov_vc_2 ~ fixed(0.0065395) # Table 11 (p. 27), eta9: BOV of V2/F occasion 2, shared variance with occasion 1
    etaiov_cl_1 ~ 0.0059115 # Table 11 (p. 27), eta10: BOV of CL/F occasion 1 = 7.7% CV (RSE 82.1%)
    etaiov_cl_2 ~ fixed(0.0059115) # Table 11 (p. 27), eta11: BOV of CL/F occasion 2, shared variance with occasion 1

    # Residual error: proportional error on log-transformed whole-blood
    # concentrations (Section 6.2.2, p. 25; Table 11 theta6, p. 27),
    # encoded as log-normal in nlmixr2.
    expSd <- 0.246; label("Log-normal residual error SD on whole-blood concentration (unitless)") # Table 11 (p. 27), theta6: Proportional residual error = 24.6% CV (RSE 2.1%) on log-transformed concentrations
  })

  model({
    # Between-occasion variability indicators (OCC = 1 Cycle 1; OCC = 2 Cycle 2)
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_kmet_temsirolimus_sirolimus <- oc1 * etaiov_kmet_temsirolimus_sirolimus_1 + oc2 * etaiov_kmet_temsirolimus_sirolimus_2
    iov_vc <- oc1 * etaiov_vc_1 + oc2 * etaiov_vc_2
    iov_cl <- oc1 * etaiov_cl_1 + oc2 * etaiov_cl_2

    # Individual apparent PK parameters (Table 11 footnotes b-c, p. 27)
    cl <- exp(lcl + etalcl) * exp(iov_cl) * (DOSE / 75)^cov_dose_cl
    vc <- exp(lvc + etalvc) * exp(iov_vc) * (WT / 70)^cov_wt_vc
    q  <- exp(lq)
    vp <- exp(lvp + etalvp)
    kmet_temsirolimus_sirolimus <- exp(lkmet_temsirolimus_sirolimus + etalkmet_temsirolimus_sirolimus) * exp(iov_kmet_temsirolimus_sirolimus)

    # Micro-constants
    kel <- cl / vc
    k12 <- q  / vc
    k21 <- q  / vp

    # Two-compartment disposition with first-order formation from depot
    # (dosed with the administered temsirolimus amount in mg)
    d/dt(depot)       <- -kmet_temsirolimus_sirolimus * depot
    d/dt(central)     <-  kmet_temsirolimus_sirolimus * depot - kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <-                               k12 * central - k21 * peripheral1

    # Whole-blood sirolimus concentration (mg / L * 1000 = ng/mL = ug/L)
    Cc <- central / vc * 1000
    Cc ~ lnorm(expSd)
  })
}
