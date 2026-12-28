Veal_2021_isotretinoin <- function() {
  description <- "Joint parent-metabolite population PK model for oral isotretinoin (13-cis-retinoic acid, 13-CRA) and its active metabolite 4-oxo-isotretinoin (4-oxo-13-CRA) in children with high-risk or intermediate-risk neuroblastoma, comparing a novel oral liquid formulation with drug extracted from capsules (randomized crossover). The liquid dose passes through two transit compartments into the absorption compartment that receives the capsule-extracted dose, and its bioavailability is 1.65-fold that of the extracted capsule. One-compartment parent disposition with a reversible exchange with a gallbladder compartment approximating enterohepatic recirculation; all eliminated parent forms 4-oxo-isotretinoin, which has one-compartment disposition. Allometric scaling on 14.2 kg body weight with a fixed exponent of 0.75; correlated lognormal IIV on parent volume and on parent and metabolite clearance. Clearances and volumes are apparent values relative to the extracted-capsule bioavailability."
  reference <- paste(
    "Veal GJ, Tweddle DA, Visser J, Errington J, Buck H, Marange J, Moss J,",
    "Joseph S, Mulla H. Pharmacokinetics and Safety of a Novel",
    "Oral Liquid Formulation of 13-cis Retinoic Acid in Children with",
    "Neuroblastoma: A Randomized Crossover Clinical Trial. Cancers (Basel).",
    "2021;13(8):1868. doi:10.3390/cancers13081868.",
    "Structure from Supplementary File S1 Figure S1; estimates from",
    "Supplementary File S1 Table S1.",
    sep = " "
  )
  vignette <- "Veal_2021_isotretinoin"
  units <- list(time = "h", dosing = "mg", concentration = "ng/mL")
  dosing <- c("transit1", "depot")

  compartmentData <- list(
    transit1 = list(analyte = "isotretinoin", units = "mg", specimen = "administration site", verified = TRUE),
    transit2 = list(analyte = "isotretinoin", units = "mg", specimen = "administration site", verified = TRUE),
    depot = list(analyte = "isotretinoin", units = "mg", specimen = "administration site", verified = TRUE),
    central = list(analyte = "isotretinoin", units = "mg", specimen = "plasma", verified = TRUE),
    gallbladder = list(analyte = "isotretinoin", units = "mg", specimen = "bile", verified = TRUE),
    central_4oxoisotretinoin = list(
      analyte = "4-oxo-isotretinoin",
      units = "mg (isotretinoin mass equivalents)",
      specimen = "plasma",
      verified = TRUE
    )
  )

  covariateData <- list(
    WT = list(
      description = "Body weight, used for allometric scaling of the apparent parent volume and of the apparent parent and metabolite clearances around the 14.2 kg cohort median.",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = "Veal 2021 Results 3.2: 'Only allometric scaling by weight (to a fixed exponent of 0.75) was found to be an influential covariate on the kinetics of 13-CRA and 4-oxo-13-CRA.' Supplementary File S1 (Covariate model) gives the form P = theta_TV * (BW/BW_med)^theta_cov * exp(eta), with BW_med 'the population median bodyweight', and states that covariates were investigated 'on all structural PK parameters with IIV' (VP, CLP, CLM). The median baseline weight is 14.2 kg (range 9.3-38.9 kg; Veal 2021 Table 1). Which of the three parameters carry the exponent is not tabulated (Table S1 has no exponent rows); this model applies 0.75 to all three, as the vignette explains.",
      source_name = "BW"
    ),
    DAY14 = list(
      description = "1 = the sample was drawn on day 14 or later of the 14-day treatment cycle; 0 = the sample was drawn on day 1 of the cycle.",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (day 1 of a treatment cycle)",
      notes = "Selects between the two 4-oxo-isotretinoin residual-error variances of Veal 2021 Supplementary Table S1 ('Errmetabolite at Day=1' and 'Errmetabolite at Day=14', the latter described as 'on day >= 14'). The day counter restarts with each 14-day cycle: the study gave two cycles separated by a 14-day break (Veal 2021 Figure 1) and sampled on Day 1 and Day 14 of each, so the first dose of cycle 2 is again DAY14 = 0. The indicator affects only the metabolite residual error, never the structural model.",
      source_name = "Day"
    )
  )

  population <- list(
    species = "human",
    n_subjects = 20L,
    n_studies = 1L,
    age_range = "1-11.6 years",
    age_median = "4.3 years",
    weight_range = "9.3-38.9 kg",
    weight_median = "14.2 kg",
    height_range = "74-152 cm",
    height_median = "100 cm",
    bsa_range = "0.4-1.3 m^2",
    bsa_median = "0.6 m^2",
    sex_female_pct = 25,
    race_ethnicity = c(White = 75, `Asian or Asian British` = 20, Other = 5),
    disease_state = "Children with high-risk neuroblastoma (18) or unresectable unfavourable-histology intermediate-risk neuroblastoma (2) who could not swallow intact capsules.",
    dose_range = "Oral isotretinoin 200 mg/m^2/day in two divided doses (100 mg/m^2 every 12 h) for 14 days, reduced to 160 mg/m^2/day for body weight <= 12 kg; mean (SD) dose 192.1 (23.6) mg/m^2/day. Randomized crossover over two consecutive 14-day cycles (liquid then extracted capsule, n = 11, or the reverse, n = 9), 14-day break between cycles.",
    regions = "United Kingdom (12 paediatric oncology centres)",
    notes = "Demographics from Veal 2021 Table 1 and Results 3.1 (the Table 1 'White 15 (25%)' percentage is a typo for 75%). Twelve children received the drug by nasogastric or gastrostomy tube and 8 orally. 373 isotretinoin and 262 4-oxo-isotretinoin concentrations above the 20 ng/mL LLOQ (the metabolite from 15 patients); 21 and 28 BLQ values were retained with the M3 method in the final model. Clinical trial NCT03291080."
  )

  ini({
    # Structural parameters: Veal 2021 Supplementary File S1 Table S1.
    # Footnote 1: CLP, VP, CLM and VM are apparent parameters, 'equivalent to
    # CLpop/F and V/F, where F is the absolute bioavailability of the capsule
    # formulation'. Rows printed with '--' for RSE and CI carry no
    # uncertainty, i.e. were fixed in the final run (VP, k45, k54).
    lktr <- log(9.23); label("Transit rate constant for the liquid formulation, ktr (1/h)") # Table S1 'ktr 9.23 h-1 (RSE 27.0%)'
    lka <- log(0.249); label("Absorption rate constant, KA (1/h)") # Table S1 'KA 0.249 h-1 (RSE 63.6%)'
    lcl <- log(9.74); label("Apparent isotretinoin clearance CLP/F at 14.2 kg (L/h)") # Table S1 'CLP pop 9.74 L/h (RSE 30.3%)'
    lvc <- fixed(log(41.15)); label("Apparent isotretinoin volume VP/F at 14.2 kg (L)") # Table S1 'VP pop 41.15 L', RSE '--' (fixed)
    lcl_4oxoisotretinoin <- log(2.66); label("Apparent 4-oxo-isotretinoin clearance CLM/F at 14.2 kg (L/h)") # Table S1 'CLM pop 2.66 L/h (RSE 56.8%)'
    lvc_4oxoisotretinoin <- log(30.3); label("Apparent 4-oxo-isotretinoin volume VM/F (L)") # Table S1 'VM pop 30.3 L (RSE 29.7%)'
    lfdepot <- log(1.65); label("Bioavailability of the liquid formulation relative to the extracted capsule, F1 (unitless)") # Table S1 'F1 1.65 (RSE 4.2%)'; Results 3.3 '65% higher (95% CI 51-79%)'
    lk12 <- fixed(log(0.1047)); label("Rate constant from central to gallbladder, k45 (1/h)") # Table S1 'k45 0.1047 h-1', RSE '--' (fixed)
    lk21 <- fixed(log(0.05652)); label("Rate constant from gallbladder back to central, k54 (1/h)") # Table S1 'k54 0.05652 h-1', RSE '--' (fixed)

    # Allometric exponent: Results 3.2 'allometric scaling by weight (to a
    # fixed exponent of 0.75)'; applied to the parameters with IIV (VP, CLP,
    # CLM), on which the supplement says covariates were screened.
    cov_wt_cl <- fixed(0.75); label("Allometric exponent on CLP and CLM (unitless)") # Results 3.2 'fixed exponent of 0.75'
    cov_wt_vc <- fixed(0.75); label("Allometric exponent on VP (unitless)") # Results 3.2 'fixed exponent of 0.75'

    # IIV: Table S1 OMEGA diagonal and off-diagonal elements (variances on the
    # log scale; footnote 2 CV = 100*sqrt(exp(omega2)-1) reproduces the printed
    # 198.82%, 38.91% and 69.28%).
    etalvc + etalcl + etalcl_4oxoisotretinoin ~ c(
      1.6,
      0.346, 0.141,
      0.517, 0.23, 0.392
    ) # Table S1 'VP (w2) 1.6', 'VP and CLP 0.346', 'CLP 0.141', 'VP and CLM 0.517', 'CLP and CLM 0.23', 'CLM 0.392'

    # Residual error: Table S1 SIGMA. Parent: exponential (log-scale) plus an
    # additive term that footnote 6 says 'approximates an additive structure
    # on the untransformed scale'; encoded here as combined proportional +
    # additive on the linear scale.
    propSd <- 0.6245; label("Isotretinoin exponential (proportional) residual SD (fraction)") # Table S1 'Errparent (s2) 0.39' (exponential); sqrt(0.39) = 0.6245
    addSd <- 216; label("Isotretinoin additive residual SD (ng/mL)") # Table S1 'Errparent (s2) 46656' (additive); sqrt(46656) = 216; footnote 5 CV 21.6% at 1000 ng/mL
    expSd_4oxoisotretinoin_early <- 0.8905; label("4-oxo-isotretinoin exponential residual SD on the log scale, day 1 of a cycle (unitless)") # Table S1 'Errmetabolite at Day=1 (s2) 0.793'; sqrt(0.793) = 0.8905
    expSd_4oxoisotretinoin_late <- 0.3728; label("4-oxo-isotretinoin exponential residual SD on the log scale, day 14 or later of a cycle (unitless)") # Table S1 'Errmetabolite at Day=14 (s2) 0.139'; sqrt(0.139) = 0.3728
  })

  model({
    # Allometric scaling on the 14.2 kg median weight (Table 1).
    wtref <- 14.2
    ktr <- exp(lktr)
    ka <- exp(lka)
    cl <- exp(lcl + etalcl) * (WT / wtref)^cov_wt_cl
    vc <- exp(lvc + etalvc) * (WT / wtref)^cov_wt_vc
    cl_4oxoisotretinoin <- exp(lcl_4oxoisotretinoin + etalcl_4oxoisotretinoin) * (WT / wtref)^cov_wt_cl
    vc_4oxoisotretinoin <- exp(lvc_4oxoisotretinoin)
    k12 <- exp(lk12)
    k21 <- exp(lk21)
    kel <- cl / vc
    kel_4oxoisotretinoin <- cl_4oxoisotretinoin / vc_4oxoisotretinoin

    # Figure S1: liquid dose -> transit1 -(ktr)-> transit2 -(ktr)-> depot
    # (where the capsule-extracted dose enters) -(KA)-> parent central, which
    # exchanges with the gallbladder (k45 out, k54 back) and is eliminated
    # entirely to the metabolite (k46 = CLP/VP; 'all 13-CRA that is absorbed
    # is metabolized to 4-oxo-13-CRA before being excreted'), which is
    # eliminated at k60 = CLM/VM. The metabolite amount is in isotretinoin mass
    # units (no molecular-weight conversion, as fitted).
    d/dt(transit1) <- -ktr * transit1
    d/dt(transit2) <- ktr * transit1 - ktr * transit2
    d/dt(depot) <- ktr * transit2 - ka * depot
    d/dt(central) <- ka * depot - kel * central - k12 * central + k21 * gallbladder
    d/dt(gallbladder) <- k12 * central - k21 * gallbladder
    d/dt(central_4oxoisotretinoin) <- kel * central - kel_4oxoisotretinoin * central_4oxoisotretinoin

    # NONMEM F1: bioavailability of the liquid dose (compartment 1) relative to
    # the capsule-extracted dose given into the absorption compartment.
    f(transit1) <- exp(lfdepot)

    # mg / L = ug/mL; x1000 for ng/mL.
    Cc <- 1000 * central / vc
    Cc_4oxoisotretinoin <- 1000 * central_4oxoisotretinoin / vc_4oxoisotretinoin

    expSd_4oxoisotretinoin <- expSd_4oxoisotretinoin_early * (1 - DAY14) + expSd_4oxoisotretinoin_late * DAY14

    Cc ~ add(addSd) + prop(propSd)
    Cc_4oxoisotretinoin ~ lnorm(expSd_4oxoisotretinoin)
  })
}
