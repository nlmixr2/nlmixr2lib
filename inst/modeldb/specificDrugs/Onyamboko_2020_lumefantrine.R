Onyamboko_2020_lumefantrine <- function() {
  description <- paste(
    "Population PK model of oral lumefantrine and its active metabolite",
    "desbutyl-lumefantrine in 96 Congolese women (48 pregnant in the second",
    "or third trimester, 48 nonpregnant) with uncomplicated Plasmodium",
    "falciparum malaria given artemether-lumefantrine 80/480 mg with milk as",
    "the standard 3-day (6 doses) or an extended 5-day (10 doses) regimen",
    "(Onyamboko 2020). Lumefantrine: relative bioavailability fixed to 1 with",
    "between-subject variability, 4 transit compartments with ka = ktr, and",
    "two-compartment disposition. Desbutyl-lumefantrine (fitted sequentially",
    "on the individual lumefantrine parameters) is formed by complete",
    "conversion of eliminated lumefantrine (stoichiometric molar correction)",
    "and has three-compartment disposition. Allometric body-weight scaling on",
    "every clearance (exponent 0.75) and volume (exponent 1), centred on 57 kg.",
    "Neither pregnancy nor gestational age affected lumefantrine or",
    "desbutyl-lumefantrine PK. The companion artemether-dihydroartemisinin",
    "model from the same paper is Onyamboko_2020_artemether."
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
    depot = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    transit1 = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    transit3 = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    transit4 = list(analyte = "lumefantrine", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "lumefantrine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1 = list(analyte = "lumefantrine", units = "mg", specimen = "plasma", verified = TRUE),
    central_desbutlum = list(analyte = "desbutyl-lumefantrine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral1_desbutlum = list(analyte = "desbutyl-lumefantrine", units = "mg", specimen = "plasma", verified = TRUE),
    peripheral2_desbutlum = list(analyte = "desbutyl-lumefantrine", units = "mg", specimen = "plasma", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Allometric scaling on every clearance (CL/F, Q/F and the three",
        "desbutyl-lumefantrine clearances; exponent 0.75) and every volume",
        "(exponent 1), centred on 57 kg (Table 7 footnote: 'Parameter",
        "estimates are presented for a typical 57-kg nonpregnant patient';",
        "supplement PK methods). Weight was not statistically significant for",
        "lumefantrine but was retained on the basis of a pooled analysis",
        "(Results), and improved the desbutyl-lumefantrine fit."
      ),
      source_name = "WT"
    )
  )

  covariatesDataExcluded <- list(
    EGA = list(
      description = "Maternal estimated gestational age (EGA = 0 for nonpregnant women)",
      units = "weeks",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Pregnancy was screened as categorical (pregnant vs nonpregnant),",
        "three-level (nonpregnant / 2nd / 3rd trimester) and continuous (EGA)",
        "covariates but none was significant for lumefantrine (Results: 'None",
        "of the covariates evaluated (including body weight, pregnancy, and",
        "treatment duration) had a significant impact'). Desbutyl-lumefantrine",
        "was not screened for covariates other than weight."
      ),
      source_name = "EGA"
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
      "arm. 816 lumefantrine and 712 desbutyl-lumefantrine plasma samples",
      "(LLOQ 9.71 ng/mL). Demographics in Table 1; median mg/kg doses in",
      "supplement Table S1."
    )
  )

  ini({
    # Table 7 'Population estimate' column, typical 57-kg nonpregnant patient.
    lfdepot <- fixed(log(1))
    label("Relative bioavailability of lumefantrine (fraction)") # Table 7 'F (%)' = 1 fixed
    lmtt <- log(6.33)
    label("Mean absorption transit time, 4 transit compartments (h)") # Table 7 'MTT (h)' = 6.33 (RSE 5.58%); 'No. of trans comp' = 4 fixed
    lcl <- log(5.22)
    label("Apparent lumefantrine elimination clearance CL/F at 57 kg (L/h)") # Table 7 'CL/F (liters/h)' = 5.22 (RSE 4.18%)
    lvc <- log(130)
    label("Apparent lumefantrine central volume Vc/F at 57 kg (L)") # Table 7 'Vc/F (liters)' = 130 (RSE 7.20%)
    lq <- log(1.68)
    label("Apparent lumefantrine intercompartmental clearance Q/F at 57 kg (L/h)") # Table 7 'Q/F (liters/h)' = 1.68 (RSE 10.7%; bootstrap CI 1.22-1.72)
    lvp <- log(144)
    label("Apparent lumefantrine peripheral volume Vp/F at 57 kg (L)") # Table 7 'Vp/F (liters)' = 144 (RSE 6.47%)

    lcl_desbutlum <- log(241)
    label("Apparent desbutyl-lumefantrine elimination clearance at 57 kg (L/h)") # Table 7 desbutyl-lumefantrine 'CL/F (liters/h)' = 241 (RSE 3.68%)
    lvc_desbutlum <- log(2570)
    label("Apparent desbutyl-lumefantrine central volume at 57 kg (L)") # Table 7 desbutyl-lumefantrine 'Vc/F (liters)' = 2,570 (RSE 13.5%)
    lq_desbutlum <- log(189)
    label("Apparent desbutyl-lumefantrine first intercompartmental clearance at 57 kg (L/h)") # Table 7 desbutyl-lumefantrine 'Q1/F (liters/h)' = 189 (RSE 6.28%)
    lvp_desbutlum <- log(32500)
    label("Apparent desbutyl-lumefantrine first peripheral volume at 57 kg (L)") # Table 7 desbutyl-lumefantrine 'Vp1/F (liters)' = 32,500 (RSE 11.2%)
    lq2_desbutlum <- log(4340)
    label("Apparent desbutyl-lumefantrine second intercompartmental clearance at 57 kg (L/h)") # Table 7 desbutyl-lumefantrine 'Q2/F (liters/h)' = 4,340 (RSE 11.6%)
    lvp2_desbutlum <- log(12800)
    label("Apparent desbutyl-lumefantrine second peripheral volume at 57 kg (L)") # Table 7 desbutyl-lumefantrine 'Vp2/F (liters)' = 12,800 (RSE 7.04%)

    # Supplement PK methods: body weight 'as an allometric function to all
    # clearance (power of 0.75) and volume (power of 1) parameters'.
    cov_wt_cl <- fixed(0.75)
    label("Allometric WT exponent on all clearances (unitless)") # supplement PK methods: power of 0.75 on clearances
    cov_wt_vc <- fixed(1)
    label("Allometric WT exponent on all volumes (unitless)") # supplement PK methods: power of 1 on volumes

    # BSV in Table 7 is reported as CV% = 100 * sqrt(exp(omega^2) - 1)
    # (Table 9 footnote, same analysis), so omega^2 = log(1 + CV^2).
    # Lumefantrine CL/F, Q/F and Vp/F carry no BSV in Table 7. The BSV of the
    # desbutyl-lumefantrine Q1/Vp1 pair was fixed to zero 'to stabilize the
    # model' (Results), so those parameters carry no eta.
    etalfdepot ~ log(1 + 0.451^2) # Table 7 lumefantrine 'F (%)' BSV = 45.1% CV (shrinkage 5.49%)
    etalmtt ~ log(1 + 0.517^2) # Table 7 lumefantrine 'MTT (h)' BSV = 51.7% CV (shrinkage 9.29%)
    etalvc ~ log(1 + 0.265^2) # Table 7 lumefantrine 'Vc/F (liters)' BSV = 26.5% CV (shrinkage 37.7%)
    etalcl_desbutlum ~ log(1 + 0.395^2) # Table 7 desbutyl-lumefantrine 'CL/F' BSV = 39.5% CV (shrinkage 10.2%)
    etalvc_desbutlum ~ log(1 + 1.81^2) # Table 7 desbutyl-lumefantrine 'Vc/F' BSV = 181% CV (shrinkage 13.1%)
    etalq2_desbutlum ~ log(1 + 0.676^2) # Table 7 desbutyl-lumefantrine 'Q2/F' BSV = 67.6% CV (shrinkage 33.4%)
    etalvp2_desbutlum ~ log(1 + 0.637^2) # Table 7 desbutyl-lumefantrine 'Vp2/F' BSV = 63.7% CV (shrinkage 18.4%)

    # Additive error on log-transformed concentrations (supplement PK methods),
    # encoded as proportional error on the linear scale. Table 7 'RUV is the
    # variance of the unexplained residual variability', so SD = sqrt(RUV).
    propSd <- sqrt(0.159)
    label("Lumefantrine residual error, SD on the log scale (fraction)") # Table 7 lumefantrine 'RUV' = 0.159 (variance)
    propSd_desbutlum <- sqrt(0.0398)
    label("Desbutyl-lumefantrine residual error, SD on the log scale (fraction)") # Table 7 desbutyl-lumefantrine 'RUV' = 0.0398 (variance)
  })
  model({
    # Molecular weights (g/mol): lumefantrine C30H32Cl3NO = 528.94,
    # desbutyl-lumefantrine C26H24Cl3NO = 472.83. Complete (100%) conversion
    # of lumefantrine to desbutyl-lumefantrine is assumed (supplement PK
    # methods) and the analysis is on a molar scale (Figure S3 axes in nM),
    # so the eliminated lumefantrine mass is converted 1:1 in moles.
    mw_lumefantrine <- 528.94
    mw_desbutlum <- 472.83

    # Allometric weight factors, reference 57 kg.
    wt_cl <- (WT / 57)^cov_wt_cl
    wt_v <- (WT / 57)^cov_wt_vc

    cl <- exp(lcl) * wt_cl
    vc <- exp(lvc + etalvc) * wt_v
    q <- exp(lq) * wt_cl
    vp <- exp(lvp) * wt_v

    cl_desbutlum <- exp(lcl_desbutlum + etalcl_desbutlum) * wt_cl
    vc_desbutlum <- exp(lvc_desbutlum + etalvc_desbutlum) * wt_v
    q_desbutlum <- exp(lq_desbutlum) * wt_cl
    vp_desbutlum <- exp(lvp_desbutlum) * wt_v
    q2_desbutlum <- exp(lq2_desbutlum + etalq2_desbutlum) * wt_cl
    vp2_desbutlum <- exp(lvp2_desbutlum + etalvp2_desbutlum) * wt_v

    # Transit absorption (Figure S2): dose compartment -> 4 transit
    # compartments -> central, every step at ktr, with ka = ktr (Results:
    # 'they were assumed to be identical in the final model'). With 4 transit
    # compartments there are 5 equal-rate steps, so ktr = (4 + 1) / MTT.
    mtt <- exp(lmtt + etalmtt)
    ktr <- 5 / mtt

    kel <- cl / vc
    k12 <- q / vc
    k21 <- q / vp
    kel_desbutlum <- cl_desbutlum / vc_desbutlum
    k12_desbutlum <- q_desbutlum / vc_desbutlum
    k21_desbutlum <- q_desbutlum / vp_desbutlum
    k13_desbutlum <- q2_desbutlum / vc_desbutlum
    k31_desbutlum <- q2_desbutlum / vp2_desbutlum

    d / dt(depot) <- -ktr * depot
    d / dt(transit1) <- ktr * depot - ktr * transit1
    d / dt(transit2) <- ktr * transit1 - ktr * transit2
    d / dt(transit3) <- ktr * transit2 - ktr * transit3
    d / dt(transit4) <- ktr * transit3 - ktr * transit4
    d / dt(central) <- ktr * transit4 - kel * central - k12 * central + k21 * peripheral1
    d / dt(peripheral1) <- k12 * central - k21 * peripheral1
    d / dt(central_desbutlum) <- kel * central * (mw_desbutlum / mw_lumefantrine) -
      kel_desbutlum * central_desbutlum -
      k12_desbutlum * central_desbutlum + k21_desbutlum * peripheral1_desbutlum -
      k13_desbutlum * central_desbutlum + k31_desbutlum * peripheral2_desbutlum
    d / dt(peripheral1_desbutlum) <- k12_desbutlum * central_desbutlum - k21_desbutlum * peripheral1_desbutlum
    d / dt(peripheral2_desbutlum) <- k13_desbutlum * central_desbutlum - k31_desbutlum * peripheral2_desbutlum

    f(depot) <- exp(lfdepot + etalfdepot)

    # mg / L * 1000 = ng/mL
    Cc <- 1000 * central / vc
    Cc_desbutlum <- 1000 * central_desbutlum / vc_desbutlum

    Cc ~ prop(propSd)
    Cc_desbutlum ~ prop(propSd_desbutlum)
  })
}
