FDA_2016_blinatumomab_reviewer <- function() {
  description <- paste(
    "One-compartment population PK model with linear elimination for",
    "continuous intravenous blinatumomab (BLINCYTO, CD19/CD3 bispecific T cell",
    "engager) in pediatric and adult patients with relapsed/refractory B-cell",
    "precursor ALL, fitted independently by the FDA pharmacometrics reviewer",
    "(NONMEM 7.3) to the sponsor's combined dataset (382 patients, 46",
    "children) and reported in the FDA pediatric Clinical Pharmacology Review",
    "of BLA 125557 SDN 127 (2016). A two-class mixture on CL (91.4 percent at",
    "2.02 L/h, 8.6 percent at 7.01 L/h, at the median BSA of 1.84 m2),",
    "power effects of body surface area on CL (exponent 0.716) and V (0.755,",
    "V 5.95 L), log-normal IIV on CL and on the residual-error magnitude, and",
    "a log-scale additive residual error estimated separately for the",
    "multicenter sparse-sampling studies MT103-205/-211 and the single-site",
    "studies."
  )

  reference <- paste(
    "U.S. Food and Drug Administration (FDA), Center for Drug Evaluation and",
    "Research. Pediatric Clinical Pharmacology Review (Best Pharmaceuticals",
    "for Children Act) for BLINCYTO (blinatumomab), BLA 125557 SDN 127",
    "(supplement submitted 2016-03-01 for pediatric patients and adults",
    "under 45 kg; review signed 2016-08-10, Reference ID 3970500; reviewer",
    "analysis by Lian Ma, Ph.D., Division of Pharmacometrics).",
    "Pharmacometrics Review Section 4.1.3 'Reviewer's Analysis', equation",
    "and Table 8 (review pp. 17-18). Original adult approval BLA 125557",
    "ORIG-1, 2014-12-03. URL:",
    "https://www.accessdata.fda.gov/drugsatfda_docs/pediatric/352_125557%20blinatumomab%20clinpharm%20bpca.pdf"
  )

  vignette <- "FDA_2016_blinatumomab"

  # CL in L/h and V in L (Table 8). A dose in ug gives ug/L in central; the
  # observation multiplies by 1000 so Cc is in pg/mL.
  units <- list(time = "h", dosing = "ug", concentration = "pg/mL")

  covariateData <- list(
    BSA = list(
      description = "Body surface area",
      units = "m^2",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Power effects on CL and V centred on the observed median BSA 1.84 m2",
        "(review p. 18: 'The clearance and volume terms were centered on",
        "observed median BSA (1.84 m2) and scaled to BSA'; CLi = CLpop x",
        "(BSA/Median BSA)^Scaling factor). Dataset range 0.37-2.7 m2. The",
        "BSA formula is not stated."
      ),
      source_name = "BSA"
    ),
    MIX_FAST_ELIM = list(
      description = "Mixture-model class indicator: 1 = CL subpopulation 2 (high CL, 7.01 L/h); 0 = subpopulation 1 (low CL, 2.02 L/h)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (subpopulation 1)",
      notes = paste(
        "Latent class of the reviewer's NONMEM mixture model. Table 8",
        "'Proportion in Subpopulation 1' = 91.4%, so for a virtual cohort",
        "draw MIX_FAST_ELIM ~ Bernoulli(1 - 0.914 = 0.086) per subject."
      ),
      source_name = "Subpopulation 1 / Subpopulation 2"
    ),
    STUDY_MT103_205_211 = list(
      description = "1 = observation from study MT103-205 (pediatric) or MT103-211 (adult); 0 = MT103-104, MT103-202 or MT103-206",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (single-site intensive-sampling studies MT103-104, -202, -206)",
      notes = paste(
        "Selects the residual-error SD (Table 8 'For study MT103205 and",
        "MT103211' = 56.7% vs 'For other studies' = 40.1%). Review p. 18",
        "attributes the difference to multicenter sparse sampling in",
        "MT103-205 and MT103-211."
      ),
      source_name = "study"
    )
  )

  compartmentData <- list(
    central = list(analyte = "blinatumomab", units = "ug", specimen = "serum", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 382L,
    n_studies = 5L,
    n_observations = 3125L,
    age_range = "0.62-80 years (pediatric 0.62-16.0, median 5.0; adult 18-80, median 44)",
    weight_range = "7.5-149 kg (pediatric median 21.2; adult median 74)",
    bsa_range = "0.37-2.70 m2 (observed median 1.84; pediatric median 0.83; adult median 1.89)",
    sex_female_pct = 38.2,
    race_ethnicity = "Pediatric 91.3 percent White; adult 84.5 percent White (Table 6)",
    disease_state = "Relapsed/refractory B-cell precursor ALL (MT103-205 children; MT103-206 and -211 adults), MRD-positive ALL (MT103-202) and relapsed NHL (MT103-104)",
    age_groups = "46 children (8 infants, 32 children, 6 adolescents) and 336 adults",
    dose_range = "Continuous IV infusion over 4 weeks per cycle; pediatric 3.75-30 ug/m2/day; adult BSA-based 5-90 ug/m2/day or fixed 9-28 ug/day",
    mixture_probabilities = c(subpopulation1_low_cl = 0.914, subpopulation2_high_cl = 0.086),
    regions = "Multinational (Amgen studies MT103-104, -202, -205, -206, -211)",
    notes = "Same combined dataset as the sponsor's model (review p. 17, 'AMGPK103All_CRCL_2.xpt'); demographics from Table 6 of the review. The female percentage is (21 + 125) / 382."
  )

  ini({
    # Structural fixed effects -- Table 8 (review p. 18), at BSA 1.84 m2.
    lcl <- log(2.02); label("CL of subpopulation 1 at BSA 1.84 m2 (L/h)") # Table 8 'Clearance (L/hr) Subpopulation 1' = 2.02 (RSE 3.3%)
    lvc <- log(5.95); label("Volume of distribution V at BSA 1.84 m2 (L)") # Table 8 'V (L)' = 5.95 (RSE 8.5%)

    cov_mix_fast_elim_cl <- log(7.01 / 2.02); label("Log ratio of subpopulation-2 to subpopulation-1 CL (unitless)") # Table 8 'Subpopulation 2' = 7.01 (RSE 16.1%) over subpopulation 1 = 2.02

    # Review p. 18: CLi = CLpop x (BSA / Median BSA)^Scaling factor, median 1.84 m2
    cov_bsa_cl <- 0.716; label("Power exponent of BSA on CL, normalised to 1.84 m2 (unitless)") # Table 8 'Effect of BSA on CL (Scaling factor)' = 0.716 (RSE 11.7%)
    cov_bsa_vc <- 0.755; label("Power exponent of BSA on V, normalised to 1.84 m2 (unitless)") # Table 8 'Effect of BSA on V (Scaling factor)' = 0.755 (RSE 56.2%)

    # IIV -- Table 8 prints %CV (shrinkage in brackets); omega^2 = (CV/100)^2.
    # No correlation is printed.
    etalcl ~ 0.142129 # Table 8 'Inter-individual variability in CL' = 37.7 CV% (shrinkage 9.6%, RSE 6.3%)
    etaexpSd ~ 0.118336 # Table 8 'Inter-individual variability in residual error' = 34.4 CV% (shrinkage 19.9%, RSE 6.1%)

    # Residual error: additive on the natural-log scale, SD = CV%/100, per study group.
    expSd_Cc_mt103_205_211 <- 0.567; label("Log-scale residual SD, studies MT103-205 and MT103-211 (unitless)") # Table 8 'For study MT103205 and MT103211' = 56.7% (RSE 3.2%)
    expSd_Cc_mt103_104_202_206 <- 0.401; label("Log-scale residual SD, studies MT103-104, -202, -206 (unitless)") # Table 8 'For other studies' = 40.1% (RSE 3.8%)
  })

  model({
    cl <- exp(lcl + cov_mix_fast_elim_cl * MIX_FAST_ELIM + etalcl) * (BSA / 1.84)^cov_bsa_cl
    vc <- exp(lvc) * (BSA / 1.84)^cov_bsa_vc

    kel <- cl / vc
    d/dt(central) <- -kel * central

    # ug/L x 1000 = pg/mL
    Cc <- 1000 * central / vc

    expSd <- expSd_Cc_mt103_205_211 * STUDY_MT103_205_211 + expSd_Cc_mt103_104_202_206 * (1 - STUDY_MT103_205_211)
    expSdInd <- expSd * exp(etaexpSd)
    Cc ~ lnorm(expSdInd)
  })
}
