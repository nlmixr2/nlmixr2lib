Onyamboko_2020_artemether <- function() {
  description <- paste(
    "Joint population PK model of oral artemether and its active metabolite",
    "dihydroartemisinin (DHA) in 96 Congolese women (48 pregnant in the",
    "second or third trimester, 48 nonpregnant) with uncomplicated",
    "Plasmodium falciparum malaria given artemether-lumefantrine 80/480 mg",
    "with milk as the standard 3-day (6 doses) or an extended 5-day (10",
    "doses) regimen (Onyamboko 2020). Artemether: relative bioavailability",
    "fixed to 1, decreasing linearly by 1.2% per week of estimated",
    "gestational age (EGA = 0 for nonpregnant women), 6 transit compartments",
    "with ka = ktr, one-compartment disposition. DHA is formed by complete",
    "conversion of eliminated artemether (stoichiometric molar correction)",
    "and has one-compartment disposition. Between-occasion variability (one",
    "occasion per dose) on relative bioavailability and mean transit time;",
    "between-subject variability on artemether CL/F and Vc/F and on DHA CL/F.",
    "Allometric body-weight scaling on every clearance (exponent 0.75) and",
    "volume (exponent 1), centred on 57 kg. The companion lumefantrine model",
    "from the same paper is Onyamboko_2020_lumefantrine."
  )
  reference <- paste(
    "Onyamboko MA, Hoglund RM, Lee SJ, Kabedi C, Kayembe D, Badjanga BB,",
    "Turner GDH, Jackson NV, Tarning J, McGready R, Nosten F, White NJ,",
    "Day NPJ, Fanello C (2020).",
    "A randomized controlled trial of three- versus five-day",
    "artemether-lumefantrine regimens for treatment of uncomplicated",
    "Plasmodium falciparum malaria in pregnancy in Africa.",
    "Antimicrobial Agents and Chemotherapy 64(3):e01140-19.",
    "doi:10.1128/AAC.01140-19."
  )
  vignette <- "Onyamboko_2020_artemether_lumefantrine"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")

  compartmentData <- list(
    depot = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    transit5 = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    transit6 = list(analyte = "artemether", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "artemether", units = "mg", specimen = "plasma", verified = TRUE),
    central_dihydroart = list(analyte = "dihydroartemisinin", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on artemether and DHA CL/F (exponent 0.75) and",
        "Vc/F (exponent 1), centred on 57 kg (Table 9 footnote: 'Parameter",
        "estimates are presented for a 57-kg nonpregnant patient'; supplement",
        "PK methods). Not significant, but retained 'due to its strong",
        "biological prior' (Results)."
      ),
      source_name = "WT"
    ),
    EGA = list(
      description = "Maternal estimated gestational age (EGA = 0 for nonpregnant women)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Linear effect on artemether relative bioavailability,",
        "F = 1 + cov_ega_fdepot * EGA with cov_ega_fdepot = -0.012 per week",
        "(Results: 'a 1.2% decrease in the relative bioavailability for each",
        "additional week in estimated gestational age ... a maximum difference",
        "of 48% between nonpregnant and pregnant women (i.e., by week 40)').",
        "Nonpregnant women take EGA = 0. Gestational age was by ultrasound",
        "(Hadlock's method); pregnant women had EGA >= 14 weeks. The effect",
        "passes to DHA through the complete-conversion structure ('The impact",
        "on DHA exposure was proportional')."
      ),
      source_name = "EGA"
    ),
    OCC = list(
      description = "Dose occasion index, 1 to 10 across the artemether-lumefantrine regimen",
      units = "(count)",
      type = "categorical",
      reference_category = "1 (the first dose, at hour 0)",
      notes = paste(
        "Integer occasion column taking value k from the k-th dose until the",
        "next dose; it must be set on the dose records. Doses are given at 0,",
        "8, 24, 36, 48 and 60 h (3-day regimen) and additionally at 72, 84, 96",
        "and 108 h (5-day regimen) (Methods, Drug regimens), so OCC runs 1-6",
        "or 1-10. Each dose is one occasion (supplement PK methods:",
        "'Between-occasion variability (i.e. within-subject variability",
        "between dose occasions)'). OCC only selects the between-occasion",
        "etas on relative bioavailability and mean transit time; ten slots",
        "cover the 5-day regimen, and OCC outside 1-10 switches the",
        "between-occasion variability off."
      ),
      source_name = "OCC"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 96L,
    n_studies = 1L,
    n_pregnant = 48L,
    n_nonpregnant = 48L,
    age_range = "18-45 years (eligibility); arm means 25.7-28.5 years (Table 1)",
    weight_median = "pregnant 61.5 kg (IQR 54.5-68.8), nonpregnant 53.0 kg (IQR 48.0-61.0) (Results)",
    sex_female_pct = 100,
    race_ethnicity = "Congolese (Black African)",
    ga_range = paste(
      "pregnant women had EGA >= 14 weeks; arm means 18.7-19.2 weeks in the",
      "2nd trimester and 24.9-28.9 weeks in the 3rd trimester (Table 1)"
    ),
    disease_state = "Uncomplicated Plasmodium falciparum malaria (100-200,000 parasites/uL)",
    dose_range = paste(
      "Coartem 20/120 mg tablets, 4 tablets (80 mg artemether + 480 mg",
      "lumefantrine) per dose with 200 mL milk; 3-day regimen 6 doses at 0, 8,",
      "24, 36, 48, 60 h; 5-day regimen 10 doses at 0, 8, 24, 36, 48, 60, 72,",
      "84, 96, 108 h"
    ),
    regions = "Democratic Republic of the Congo (Kingasani Maternity Hospital, Kinshasa)",
    notes = paste(
      "Randomised open-label trial, 24 women per pregnancy-status x regimen",
      "arm. 496 artemether and 488 DHA plasma samples (LLOQ 1.4 ng/mL; 5.7%",
      "and 7.2% below LLOQ, omitted by the M1 method). Demographics in",
      "Table 1; median mg/kg doses in supplement Table S1."
    )
  )

  ini({
    # Table 9 'Population estimate' column, 57-kg nonpregnant patient.
    lfdepot <- fixed(log(1))
    label("Relative bioavailability of artemether in nonpregnant women (fraction)") # Table 9 'F (%)' = 1 fixed
    lmtt <- log(0.487)
    label("Mean absorption transit time, 6 transit compartments (h)") # Table 9 'MTT (h)' = 0.487 (RSE 10.2%); 'No. of trans comp' = 6 fixed
    lcl <- log(365)
    label("Apparent artemether elimination clearance CL/F at 57 kg (L/h)") # Table 9 'CL/F (liters/h)' = 365 (RSE 5.72%)
    lvc <- log(1350)
    label("Apparent artemether central volume Vc/F at 57 kg (L)") # Table 9 'Vc/F (liters)' = 1,350 (RSE 6.58%)
    lcl_dihydroart <- log(363)
    label("Apparent DHA elimination clearance at 57 kg (L/h)") # Table 9 dihydroartemisinin 'CL/F (liters/h)' = 363 (RSE 5.44%)
    lvc_dihydroart <- log(110)
    label("Apparent DHA central volume at 57 kg (L)") # Table 9 dihydroartemisinin 'Vc/F (liters)' = 110 (RSE 12.7%)

    # Results text: 1.2% decrease in F per week of EGA, 48% by week 40. Table 9
    # prints 'EGA on F (%)' = -0.175 (RSE 9.07%), which reproduces neither the
    # stated per-week effect nor the 48% at week 40 under any reading; the
    # text value is used (see the vignette).
    cov_ega_fdepot <- -0.012
    label("Linear EGA effect on artemether relative bioavailability (1/week)") # Results, artemether paragraph: '1.2% decrease ... for each additional week in estimated gestational age'

    cov_wt_cl <- fixed(0.75)
    label("Allometric WT exponent on all clearances (unitless)") # supplement PK methods: power of 0.75 on clearances
    cov_wt_vc <- fixed(1)
    label("Allometric WT exponent on all volumes (unitless)") # supplement PK methods: power of 1 on volumes

    # Table 9 footnote: CV% = 100 * sqrt(exp(omega^2) - 1), so
    # omega^2 = log(1 + CV^2). The 'IIV/IOV' column gives one CV per row: F
    # and MTT are between-occasion (one eta per dose occasion; BOV was
    # evaluated on the absorption parameters, supplement PK methods), CL/F
    # and Vc/F are between-subject. DHA Vc/F carries none.
    etalcl ~ log(1 + 0.205^2) # Table 9 artemether 'CL/F' IIV = 20.5% CV (shrinkage 33.0%)
    etalvc ~ log(1 + 0.175^2) # Table 9 artemether 'Vc/F' IIV = 17.5% CV (shrinkage 50.7%)
    etalcl_dihydroart ~ log(1 + 0.256^2) # Table 9 dihydroartemisinin 'CL/F' IIV = 25.6% CV (shrinkage 44.7%)

    # Between-occasion variability: one variance per parameter shared by all
    # occasions (NONMEM BLOCK(1) SAME), so occasions 2-10 are fixed to the
    # occasion-1 value.
    etaiov_fdepot_1 ~ log(1 + 0.365^2) # Table 9 artemether 'F (%)' IOV = 36.5% CV (shrinkage 25.0%)
    etaiov_fdepot_2 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_3 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_4 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_5 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_6 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_7 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_8 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_9 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_fdepot_10 ~ fixed(log(1 + 0.365^2)) # same as occasion 1
    etaiov_mtt_1 ~ log(1 + 0.673^2) # Table 9 artemether 'MTT (h)' IOV = 67.3% CV (shrinkage 49.6%)
    etaiov_mtt_2 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_3 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_4 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_5 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_6 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_7 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_8 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_9 ~ fixed(log(1 + 0.673^2)) # same as occasion 1
    etaiov_mtt_10 ~ fixed(log(1 + 0.673^2)) # same as occasion 1

    # Additive error on log-transformed concentrations (supplement PK methods),
    # encoded as proportional error on the linear scale. Table 9 labels RUV a
    # variance, so the artemether SD is sqrt(0.549). The DHA value 0.474 lies
    # outside its own bootstrap CI (0.211-0.315) as a variance but inside it
    # when squared (0.225), so it is read as an SD.
    propSd <- sqrt(0.549)
    label("Artemether residual error, SD on the log scale (fraction)") # Table 9 artemether 'RUV' = 0.549 (variance)
    propSd_dihydroart <- 0.474
    label("DHA residual error, SD on the log scale (fraction)") # Table 9 dihydroartemisinin 'RUV' = 0.474 (read as SD; CI 0.211-0.315)
  })
  model({
    # Molecular weights (g/mol): artemether C16H26O5 = 298.37,
    # dihydroartemisinin C15H24O5 = 284.35. Complete (100%) conversion of
    # artemether to DHA is assumed (supplement PK methods) and the analysis is
    # on a molar scale (Figure S3 axes in nM), so eliminated artemether mass
    # is converted 1:1 in moles.
    mw_artemether <- 298.37
    mw_dihydroart <- 284.35

    # Dose-occasion indicators (see covariateData$OCC).
    oc1 <- (OCC == 1)
    oc2 <- (OCC == 2)
    oc3 <- (OCC == 3)
    oc4 <- (OCC == 4)
    oc5 <- (OCC == 5)
    oc6 <- (OCC == 6)
    oc7 <- (OCC == 7)
    oc8 <- (OCC == 8)
    oc9 <- (OCC == 9)
    oc10 <- (OCC == 10)
    iov_fdepot <- oc1 * etaiov_fdepot_1 + oc2 * etaiov_fdepot_2 +
      oc3 * etaiov_fdepot_3 + oc4 * etaiov_fdepot_4 +
      oc5 * etaiov_fdepot_5 + oc6 * etaiov_fdepot_6 +
      oc7 * etaiov_fdepot_7 + oc8 * etaiov_fdepot_8 +
      oc9 * etaiov_fdepot_9 + oc10 * etaiov_fdepot_10
    iov_mtt <- oc1 * etaiov_mtt_1 + oc2 * etaiov_mtt_2 +
      oc3 * etaiov_mtt_3 + oc4 * etaiov_mtt_4 +
      oc5 * etaiov_mtt_5 + oc6 * etaiov_mtt_6 +
      oc7 * etaiov_mtt_7 + oc8 * etaiov_mtt_8 +
      oc9 * etaiov_mtt_9 + oc10 * etaiov_mtt_10

    # Allometric weight factors, reference 57 kg.
    wt_cl <- (WT / 57)^cov_wt_cl
    wt_v <- (WT / 57)^cov_wt_vc

    cl <- exp(lcl + etalcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    cl_dihydroart <- exp(lcl_dihydroart + etalcl_dihydroart) * wt_cl
    vc_dihydroart <- exp(lvc_dihydroart) * wt_v

    # Transit absorption (Figure S2): dose compartment -> 6 transit
    # compartments -> central, every step at ktr, with ka = ktr (Results).
    # With 6 transit compartments there are 7 equal-rate steps, so
    # ktr = (6 + 1) / MTT.
    mtt <- exp(lmtt + iov_mtt)
    ktr <- 7 / mtt

    kel <- cl / vc
    kel_dihydroart <- cl_dihydroart / vc_dihydroart

    d / dt(depot) <- -ktr * depot
    d / dt(transit1) <- ktr * depot - ktr * transit1
    d / dt(transit2) <- ktr * transit1 - ktr * transit2
    d / dt(transit3) <- ktr * transit2 - ktr * transit3
    d / dt(transit4) <- ktr * transit3 - ktr * transit4
    d / dt(transit5) <- ktr * transit4 - ktr * transit5
    d / dt(transit6) <- ktr * transit5 - ktr * transit6
    d / dt(central) <- ktr * transit6 - kel * central
    d / dt(central_dihydroart) <- kel * central * (mw_dihydroart / mw_artemether) -
      kel_dihydroart * central_dihydroart

    # Linear gestational-age effect on the typical relative bioavailability.
    fdepot_ega <- 1 + cov_ega_fdepot * EGA
    f(depot) <- exp(lfdepot + iov_fdepot) * fdepot_ega

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_dihydroart <- 1000 * central_dihydroart / vc_dihydroart

    Cc ~ prop(propSd)
    Cc_dihydroart ~ prop(propSd_dihydroart)
  })
}
