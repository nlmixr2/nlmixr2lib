FDA_2014_palonosetron <- function() {
  description <- paste(
    "Two-compartment population PK model with intravenous infusion input and",
    "first-order elimination for palonosetron in pediatric cancer patients",
    "(0.3-17.4 years) receiving single intravenous doses of 3-20 ug/kg for",
    "prevention of chemotherapy-induced nausea and vomiting (studies",
    "PALO-99-07 and PALO-10-20). Fitted by the Applicant (Helsinn) and",
    "accepted by the FDA reviewer in the pediatric clinical pharmacology",
    "review of NDA 021372 S-019. Power body-weight effects on CL, V1, Q and",
    "V2 centred on the 33 kg median weight, exponential IIV on all four",
    "structural parameters, and combined proportional plus fixed additive",
    "residual error."
  )
  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research (CDER), Office of Clinical Pharmacology. NDA 021372 SUPPL-19",
    "(Aloxi, palonosetron hydrochloride injection; Helsinn Healthcare SA),",
    "Pediatric Clinical Pharmacology Review (Best Pharmaceuticals for",
    "Children Act), reviewers Jian Wang and Insook Kim, signed 2014-05-12,",
    "decision date 2014-05-27. Section 4.1.2 (Applicant's population PK",
    "analysis), Table 14 (p. 29) and Figure 9 (final parameter estimates,",
    "p. 30); Section 4.2.2 (reviewer's assessment, pp. 36-39). URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/021372%20palonsetron%20clinpharm%20bpca.pdf"
  )
  vignette <- "FDA_2014_palonosetron"
  units <- list(time = "h", dosing = "ug", concentration = "ug/L")

  dosing <- "central"

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effect on CL, V1, Q and V2 centred on 33 kg (the median",
        "weight of the 134-patient analysis set, Table 14). The review does",
        "not print the centring weight; 33 kg is the weight at which the",
        "review states the typical clearance and the weight at which the",
        "Figure 16 typical-value curve equals THETA(1) = 5.72 L/h."
      ),
      source_name = "WT"
    )
  )

  compartmentData <- list(
    central = list(
      analyte = "palonosetron",
      units = "ug",
      specimen = "plasma",
      verified = TRUE
    ),
    peripheral1 = list(
      analyte = "palonosetron",
      units = "ug",
      specimen = "tissue",
      verified = TRUE
    )
  )

  population <- list(
    species = "human",
    n_subjects = 134L,
    n_studies = 2L,
    n_observations = 779L,
    studies = paste(
      "PALO-99-07 (71 patients; 3 or 10 ug/kg as a 30 s intravenous",
      "injection) and PALO-10-20 (63 patients in the PK analysis; 10 or 20",
      "ug/kg as a 15 min intravenous infusion)."
    ),
    age_range = "0.3-17.4 years",
    age_median = "9.2 years",
    weight_range = "4.5-112 kg",
    weight_median = "33 kg",
    bmi_median = "16.9 kg/m^2 (range 13-41.6)",
    sex_female_pct = 44.0,
    race_ethnicity = c(
      White = 71.6,
      Asian = 1.5,
      Black = 1.5,
      Multiracial = 2.2,
      Missing = 23.1
    ),
    disease_state = paste(
      "Pediatric cancer patients receiving moderately or highly emetogenic",
      "chemotherapy (prevention of acute chemotherapy-induced nausea and",
      "vomiting)."
    ),
    dose_range = paste(
      "Single intravenous palonosetron dose of 3, 10 or 20 ug/kg (0.0134-1.50",
      "mg total; median 0.245 mg)."
    ),
    regions = "Multinational (not itemised in the review).",
    notes = paste(
      "Demographics from Table 14 (p. 29). Age groups: <2 y 18 (13.4%), 2 to",
      "<6 y 27 (20.2%), 6 to <12 y 37 (27.6%), 12-17 y 52 (38.8%). Median",
      "baseline creatinine clearance 121 mL/min (51-150). Concomitant CYP2D6",
      "inhibitors 44.8%, doxorubicin 38.8%, dexamethasone 19.4%. Hispanic or",
      "Latino 25.3%. Plasma concentrations were assayed and reported in ng/L;",
      "the 0.25 h samples from PALO-99-07 site 711 were excluded as unreliable."
    )
  )

  ini({
    # Structural PK parameters -- Figure 9 (p. 30), Applicant's population PK
    # report p. 43. Typical values at the 33 kg median weight.
    lcl <- log(5.72); label("Clearance CL at 33 kg (L/h)") # Figure 9 THETA 1 'CL' = 5.72 (RSE 7.74%)
    lvc <- log(27.5); label("Central volume V1 at 33 kg (L)") # Figure 9 THETA 2 'V1' = 27.5 (RSE 25.1%)
    lq <- log(47.6); label("Intercompartmental clearance Q at 33 kg (L/h)") # Figure 9 THETA 3 'Q' = 47.6 (RSE 17.3%)
    lvp <- log(130); label("Peripheral volume V2 at 33 kg (L)") # Figure 9 THETA 4 'V2' = 130 (RSE 4.48%)

    # Body-weight power exponents -- Figure 9 (p. 30)
    cov_wt_vp <- 1.10; label("Power exponent of (WT/33) on V2 (unitless)") # Figure 9 THETA 5 'WT-V2' = 1.10 (RSE 6.45%)
    cov_wt_cl <- 0.715; label("Power exponent of (WT/33) on CL (unitless)") # Figure 9 THETA 6 'WT-CL' = 0.715 (RSE 11.7%)
    cov_wt_q <- 1.37; label("Power exponent of (WT/33) on Q (unitless)") # Figure 9 THETA 7 'WT-Q' = 1.37 (RSE 20.8%)
    cov_wt_vc <- 0.855; label("Power exponent of (WT/33) on V1 (unitless)") # Figure 9 THETA 8 'WT-V1' = 0.855 (RSE 31.6%)

    # IIV -- Figure 9 OMEGA block (diagonal), variances on the log scale.
    # The review's CV column is 100*sqrt(omega).
    etalcl ~ 0.306 # Figure 9 OMEGA(1,1) = 0.306, CV 55.3%
    etalvc ~ 3.14 # Figure 9 OMEGA(2,2) = 3.14, CV 177%
    etalq ~ 1.50 # Figure 9 OMEGA(3,3) = 1.50, CV 122%
    etalvp ~ 0.0721 # Figure 9 OMEGA(4,4) = 0.0721, CV 26.9%

    # Residual error -- Figure 9 SIGMA block
    propSd <- 0.27; label("Proportional residual error (fraction)") # Figure 9 SIGMA(1,1) = 0.0729 variance, CV 27.0% -> SD sqrt(0.0729) = 0.27
    addSd <- fixed(0.05); label("Additive residual error (ug/L)") # Figure 9 SIGMA(2,2) = 2.50e+003 (ng/L)^2, SD = 50.0 ng/L = 0.05 ug/L; SE printed '...' (fixed)
  })
  model({
    cl <- exp(lcl + etalcl) * (WT / 33)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / 33)^cov_wt_vc
    q <- exp(lq + etalq) * (WT / 33)^cov_wt_q
    vp <- exp(lvp + etalvp) * (WT / 33)^cov_wt_vp

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp

    d/dt(central) <- -kel * central - k12 * central + k21 * peripheral1
    d/dt(peripheral1) <- k12 * central - k21 * peripheral1

    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
