vanderLaan_2021_aminosalicylicAcid <- function() {
  description <- "One-compartment population PK model for oral slow-release para-aminosalicylic acid (PAS) granules in South African children treated for multidrug-resistant tuberculosis (van der Laan 2021, PAGE abstract and poster), with Savic transit-compartment absorption (absorption rate equal to the transit rate), allometric body-weight scaling (reference 13.3 kg), an increase in CL with concomitant efavirenz, and between-occasion variability on MTT and relative bioavailability. The renal maturation function used in the final model was not printed and is not encoded."
  reference <- paste(
    "van der Laan LE, Garcia-Prats AJ, Schaaf HS, Chirehwa M, Winckler JL,",
    "Draper HR, Wiesner L, Norman J, McIlleron H, Donald PR, Hesseling AC,",
    "Denti P. Pharmacokinetics of para-aminosalicylic acid in children treated",
    "for multidrug-resistant tuberculosis. PAGE 29 (2021) Abstr 9787",
    "[www.page-meeting.org/?abstract=9787]."
  )
  vignette <- "vanderLaan_2021_aminosalicylicAcid"
  units <- list(time = "h", dosing = "mg", concentration = "mg/L")

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Allometric scaling of CL (exponent 0.75) and Vc (exponent 1), reference 13.3 kg, the cohort median weight (poster Table 2 footnote a). The exponents are not printed; the theory-based values of the cited standard (Holford 2013) are used.",
      source_name = "WT"
    ),
    CONMED_EFV = list(
      description = "Concomitant efavirenz-based antiretroviral therapy (1 = yes, 0 = no)",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (no efavirenz)",
      notes = "Poster Table 2 'Effect of efavirenz on CL in a single child (%)' = +162%; estimated from both PK profiles of the only child on efavirenz, and retained because the interaction was reported in adults. CL is multiplied by (1 + cov_conmed_efv_cl * CONMED_EFV).",
      source_name = "efavirenz"
    ),
    OCC = list(
      description = "Pharmacokinetic occasion (PK sampling profile) index",
      units = "(count)",
      type = "categorical",
      reference_category = NULL,
      notes = "Multiplexes the between-occasion etas on MTT and F. The abstract and poster do not state how occasions were defined beyond the efavirenz child contributing two PK profiles; the model carries two occasion slots with equal variance. For a single-occasion simulation pass OCC = 1.",
      source_name = "OCC"
    )
  )

  covariatesDataExcluded <- list(
    FFM = list(
      description = "Fat-free mass as the allometric size descriptor",
      units = "kg",
      type = "continuous",
      notes = "Tested as an alternative to total body weight; no improvement (abstract Results; poster Model)."
    ),
    CREAT = list(
      description = "Serum creatinine (renal function)",
      units = "umol/L",
      type = "continuous",
      notes = "Renal function tested; no effect detected (abstract Results; poster Model)."
    ),
    SEXF = list(
      description = "Female sex",
      units = "(binary)",
      type = "binary",
      notes = "Tested; no effect detected (abstract Results)."
    ),
    RACE_BLACK = list(
      description = "Black race",
      units = "(binary)",
      type = "binary",
      notes = "Ethnicity tested; no effect detected (abstract Results)."
    ),
    WAZ = list(
      description = "Weight-for-age Z-score (nutritional status)",
      units = "(Z-score)",
      type = "continuous",
      notes = "Nutritional status tested; no effect detected (abstract Results)."
    ),
    HIV_POS = list(
      description = "HIV-positive status",
      units = "(binary)",
      type = "binary",
      notes = "Tested; no effect detected (abstract Results)."
    ),
    CONMED_LPV = list(
      description = "Concomitant lopinavir/ritonavir-based antiretroviral therapy",
      units = "(binary)",
      type = "binary",
      notes = "Tested together with lamivudine and abacavir; no effect detected (abstract Results)."
    )
  )

  compartmentData <- list(
    depot = list(analyte = "aminosalicylic acid", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "aminosalicylic acid", units = "mg", specimen = "plasma", verified = TRUE)
  )

  population <- list(
    species = "human",
    n_subjects = 27L,
    n_studies = 1L,
    age_range = "0.58-13.7 years (IQR 1.78-5.23 years)",
    age_median = "3.87 years",
    weight_range = "7.15-30.5 kg (IQR 10.9-17.0 kg)",
    weight_median = "13.3 kg",
    sex_female_pct = 40.7,
    race_ethnicity = c(Black = 51.9, Other = 48.1),
    disease_state = "Children routinely treated for multidrug-/rifampicin-resistant tuberculosis with an individualised PAS-containing regimen for at least 2 weeks; 4 (14.8%) HIV-positive (3 lopinavir/ritonavir-based, 1 efavirenz-based ART).",
    dose_range = "PAS slow-release granules (PASER) 150-200 mg/kg/day in two divided doses, given with acidic food.",
    regions = "Cape Town, South Africa",
    co_medication = "Terizidone (100%), pyrazinamide (92.6%), high-dose isoniazid (92.6%), ethambutol (77.8%), ethionamide (77.8%), amikacin (55.6%), clofazimine (40.7%), levofloxacin (37.0%), linezolid (37.0%), moxifloxacin (33.3%), capreomycin (22.2%), ofloxacin (11.1%) (poster Table 1).",
    notes = "Demographics from the abstract Results and poster Table 1. Intensive sampling pre-dose and 1, 2, 4, 8 and 11 h post-dose; LC-MS/MS, LLOQ 0.391 mg/L; NONMEM 7.4.4 FOCE-I. Ten children (37%) were below 2 years of age and two below 1 year. A full paper on this analysis was later published (van der Laan LE et al., Antimicrob Agents Chemother 2022;66:e0226421)."
  )

  ini({
    # Structural parameters for a 13.3-kg child (poster Table 2 footnote a)
    lcl <- log(9.15); label("Clearance CL (F = 1) at 13.3 kg (L/h)") # Poster Table 2 CL = 9.15 L/h (95% CI 6.97, 11.7)
    lvc <- log(38.7); label("Central volume Vc at 13.3 kg (L)") # Poster Table 2 Vc = 38.7 L (95% CI 27.9, 53.5)
    lmtt <- log(4.41); label("Absorption mean transit time MTT (h)") # Poster Table 2 MTT = 4.41 (95% CI 3.81, 4.92); unit not printed, hours assumed
    lntr <- log(16.3); label("Number of absorption transit compartments NN (unitless)") # Poster Table 2 NN = 16.3 (95% CI 10.2, 25.3)
    lfdepot <- fixed(log(1)); label("Relative bioavailability F, typical value (fraction)") # Poster Table 2 F = 1 fixed

    # Concomitant efavirenz effect on CL
    cov_conmed_efv_cl <- 1.62; label("Fractional increase in CL with concomitant efavirenz (fraction)") # Poster Table 2 'Effect of efavirenz on CL in a single child (%)' = +162 (+32, +351)

    # Allometric exponents (theory-based; not printed)
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CL (unitless)") # Poster Model / abstract Methods: allometric scaling per Holford 2013; exponent not printed
    cov_wt_vc <- fixed(1); label("Allometric exponent on Vc (unitless)") # Poster Model / abstract Methods: allometric scaling per Holford 2013; exponent not printed

    # Between-subject variability
    etalcl ~ log(1 + 0.342^2) # Poster Table 2 BSV CL = 34.2% (95% CI 21.8, 46.8)

    # Between-occasion variability (two occasions; second slot same as the first)
    etaiov_mtt_1 ~ log(1 + 0.342^2) # Poster Table 2 BOV MTT = 34.2% (95% CI 26.4, 45.6)
    etaiov_mtt_2 ~ fixed(log(1 + 0.342^2)) # same variance as occasion 1
    etaiov_fdepot_1 ~ log(1 + 0.651^2) # Poster Table 2 BOV F = 65.1% (95% CI 48.2, 86.2); abstract 65.9%
    etaiov_fdepot_2 ~ fixed(log(1 + 0.651^2)) # same variance as occasion 1

    # Residual error
    addSd <- fixed(0.0782); label("Additive residual error (mg/L)") # Poster Table 2 additive error = 0.0782 mg/L fixed (footnote c)
    propSd <- 0.342; label("Proportional residual error (fraction)") # Poster Table 2 proportional error = 34.2% (95% CI 28.7, 41.1)
  })

  model({
    # 1. Occasion multiplexing of the between-occasion etas
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2

    # 2. Individual parameters (reference weight 13.3 kg)
    cl <- exp(lcl + etalcl) * (WT / 13.3)^cov_wt_cl * (1 + cov_conmed_efv_cl * CONMED_EFV)
    vc <- exp(lvc) * (WT / 13.3)^cov_wt_vc
    mtt <- exp(lmtt + iov_mtt)
    ntr <- exp(lntr)
    fdepot <- exp(lfdepot + iov_fdepot)

    # 3. Savic transit chain (ktr = (NN + 1) / MTT); no separate ka is reported,
    #    so the absorption compartment empties at ktr and MTT is the mean time
    #    through the NN transit compartments and the absorption compartment.
    #    transit() reads the dose from podo(depot) and scales it by fdepot;
    #    f(depot) <- 0 stops the dose also entering the depot as a bolus.
    ktr <- (ntr + 1) / mtt
    kel <- cl / vc
    d/dt(depot) <- transit(ntr, mtt, fdepot) - ktr * depot
    d/dt(central) <- ktr * depot - kel * central
    f(depot) <- 0

    # 4. Observation: mg / L
    Cc <- central / vc
    Cc ~ add(addSd) + prop(propSd)
  })
}
