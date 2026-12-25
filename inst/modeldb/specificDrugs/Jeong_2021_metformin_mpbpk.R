Jeong_2021_metformin_mpbpk <- function() {
  description <- paste(
    "mPBPK (minimal physiologically based, interspecies).",
    "Preclinical + human (mouse, rat, rabbit, cat, cynomolgus monkey, minipig, dog, human, horse).",
    "Metformin minimal PBPK model jointly fitted to digitized intravenous plasma profiles from",
    "nine species. A blood compartment exchanges with two lumped tissue pools by",
    "permeability-limited distribution: the distributional clearances are fd1*QCO and fd2*QCO",
    "with fd1 + fd2 = fd,total < 1 conserved across species, the non-blood body volume is split",
    "by the tissue-volume fraction ft, and a single tissue-to-plasma partition coefficient Kp",
    "applies to both pools in every species. Elimination is a linear clearance from blood that",
    "is species-specific and selected by mutually exclusive SPECIES_* indicators, with human as",
    "the reference species. Species body weight, blood volume and cardiac output are fixed at",
    "the values of Jeong 2021 Supplementary Table S2. Naive-pooled deterministic fit in ADAPT 5",
    "with no between-subject variability. The per-species intravenous plus oral fits of the same",
    "paper are the Jeong_2021_metformin_<species>_mpbpk models.",
    sep = " "
  )
  reference <- paste(
    "Jeong YS, Jusko WJ. Meta-assessment of metformin absorption and disposition",
    "pharmacokinetics in nine species. Pharmaceuticals (Basel). 2021;14(6):545.",
    "doi:10.3390/ph14060545.",
    sep = " "
  )
  vignette <- "Jeong_2021_metformin_interspecies"
  units <- list(
    time = "h",
    dosing = "mg",
    concentration = "ug/mL",
    weight = "kg"
  )
  dosing <- "central"

  # `central` is Jeong 2021's Blood compartment (Figure 2, Eq. 2): its amount
  # divided by VB*Rb is the PLASMA concentration Cp that every pooled source
  # study measured. `peripheral1` / `peripheral2` are the paper's lumped Tissue 1
  # (rapidly equilibrating) and Tissue 2 (slowly equilibrating) pools. In the
  # joint fit they are defined only by the fitted volume fraction ft, not by
  # named organs.
  paper_specific_parameters <- c(
    "v_blood_cat",
    "v_blood_dog",
    "v_blood_horse",
    "v_blood_minipig",
    "v_blood_monkey",
    "v_blood_mouse",
    "v_blood_rabbit",
    "v_blood_rat"
  )

  compartmentData <- list(
    central = list(analyte = "metformin", units = "mg", specimen = "whole blood", verified = TRUE),
    peripheral1 = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE),
    peripheral2 = list(analyte = "metformin", units = "mg", specimen = "tissue", verified = TRUE)
  )

  covariateData <- list(
    SPECIES_MOUSE = list(
      description = "Mouse species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = mouse, 0 = another species in the model. Selects the mouse joint-fit clearance of",
        "Table 3 (32.9 mL/min/kg) and the mouse physiology of Supplementary Table S2 (BW",
        "0.025 kg, VB 1.64 mL, QCO 14.0 mL/min). Mutually exclusive with the other SPECIES_*",
        "indicators; all of them 0 selects the human parameter set.",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_RAT = list(
      description = "Rat species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = rat, 0 = another species. Selects the rat joint-fit clearance of Table 3",
        "(23.5 mL/min/kg) and the rat physiology of Supplementary Table S2 (BW 0.25 kg,",
        "VB 15.3 mL, QCO 80.0 mL/min). The rat data were Sprague-Dawley (Choi 2006).",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_RABBIT = list(
      description = "Rabbit species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = rabbit (New Zealand White), 0 = another species. Selects the rabbit joint-fit",
        "clearance of Table 3 (1.43 mL/min/kg) and the rabbit physiology of Supplementary",
        "Table S2 (BW 2 kg, VB 120 mL, QCO 395 mL/min).",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_CAT = list(
      description = "Cat species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = cat (domestic shorthair), 0 = another species. Selects the cat joint-fit clearance",
        "of Table 3 (2.90 mL/min/kg) and the cat physiology of Supplementary Table S2 (BW 5 kg,",
        "VB 300 mL, QCO 786 mL/min).",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_MACAQUE = list(
      description = "Cynomolgus monkey species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = cynomolgus monkey, 0 = another species. Selects the monkey joint-fit clearance of",
        "Table 3 (12.5 mL/min/kg) and the monkey physiology of Supplementary Table S2 (BW 7 kg,",
        "VB 420 mL, QCO 1010 mL/min).",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_PIG = list(
      description = "Pig (minipig) species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = minipig (Hanford), 0 = another species. Minipigs are recorded under SPECIES_PIG",
        "per the register. Selects the minipig joint-fit clearance of Table 3 (6.08 mL/min/kg)",
        "and the minipig physiology of Supplementary Table S2 (BW 14 kg, VB 875 mL,",
        "QCO 1700 mL/min).",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_DOG = list(
      description = "Dog species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = dog (mixed breed), 0 = another species. Selects the dog joint-fit clearance of",
        "Table 3 (9.01 mL/min/kg) and the dog physiology of Supplementary Table S2 (BW 28 kg,",
        "VB 2520 mL, QCO 2860 mL/min). Jeong 2021 notes the joint fit underestimates the dog",
        "clearance (9.01 versus a reported 24.1 mL/min/kg) because the dog volume of",
        "distribution (10.1 L/kg by NCA) lies far outside the range the shared distribution",
        "parameters can reach.",
        sep = " "
      ),
      source_name = "species"
    ),
    SPECIES_HORSE = list(
      description = "Horse species indicator",
      units = "(binary)",
      type = "binary",
      reference_category = 0,
      notes = paste(
        "1 = horse, 0 = another species. Selects the horse joint-fit clearance of Table 3",
        "(5.51 mL/min/kg) and the horse physiology of Supplementary Table S2 (BW 530 kg,",
        "VB 39800 mL, QCO 26000 mL/min).",
        sep = " "
      ),
      source_name = "species"
    )
  )

  population <- list(
    species = paste(
      "mouse + rat + rabbit + cat + cynomolgus monkey + minipig + dog + human + horse",
      "(joint interspecies fit; human is the model's reference species)",
      sep = " "
    ),
    n_subjects = NA_integer_,
    n_studies = 11L,
    weight_range = "0.025-530 kg (one typical body weight per species; Table 3 and Supplementary Table S2)",
    disease_state = "Healthy animals and healthy human volunteers",
    dose_range = paste(
      "Single intravenous doses: mouse 5, rat 50, 100 and 200, rabbit 5, cat 25, monkey 3.9,",
      "minipig 0.5 and dog 24.8 mg/kg; human 250, 500 and 926 mg; horse 6 g (Table 1).",
      sep = " "
    ),
    notes = paste(
      "Meta-assessment of published metformin PK. Mean plasma concentration-time profiles were",
      "digitized from the literature (raw dog data supplied by Johnston 2017) for the",
      "intravenous datasets marked in Table 1: Higgins 2012 (mouse), Choi 2006 (rat, three",
      "doses), Bouriche 2020 (rabbit), Michels 1999 (cat), Shen 2016 (monkey), Patel 2017",
      "(Hanford minipig), Johnston 2017 (dog), Sirtori 1978, Pentikainen 1979 and Tucker 1981",
      "(human), and Hustace 2009 (horse). The fit is naive-pooled and deterministic (maximum",
      "likelihood in ADAPT 5 on the pooled mean profiles), so there is no between-subject",
      "variability and n_subjects is not applicable. AIC = 248.19 (Table 2 footnote b).",
      sep = " "
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Distribution parameters shared across the nine species (Table 2).
    # Permeability-limited: fd1 + fd2 = fd,total <= 1 (Eq. 7), and a single
    # Kp for Tissues 1 and 2. fd2 is a secondary parameter, fd,total - fd1.
    # ---------------------------------------------------------------------
    lkp <- log(1.29); label("Tissue-to-plasma partition coefficient Kp, both tissues, all species (unitless)") # Table 2 Kp = 1.29 (CV% 9.67)
    fd_total <- 0.0457; label("Sum of the fractional distribution parameters, fd,total (unitless)") # Table 2 fd,total = 0.0457 (CV% 8.12)
    frac_qco_tissue1 <- 0.0390; label("Fractional distribution parameter for tissue 1, fd1, as a fraction of cardiac output (unitless)") # Table 2 fd1 = 0.0390 (CV% 8.91); fd2 = fd,total - fd1 = 0.00677 (CV% 7.59)
    frac_tissue1 <- 0.172; label("Fraction of the non-blood body volume assigned to tissue 1, ft (unitless)") # Table 2 ft = 0.172 (CV% 8.87)
    bpr <- fixed(1); label("Blood-to-plasma concentration ratio Rb (unitless)") # Methods 4.2: Rb and fup 'were found to be in unity'

    # ---------------------------------------------------------------------
    # Species-specific elimination clearance from blood, Table 3 'mPBPK Joint
    # CL' column, per kg body weight; model() multiplies by the species body
    # weight. Human is the reference species (all SPECIES_* indicators 0).
    # ---------------------------------------------------------------------
    lcl <- log(5.20); label("Elimination clearance per kg body weight, human (mL/min/kg)") # Table 3 Man joint CL = 5.20 (CV% 3.77)
    lcl_mouse <- log(32.9); label("Elimination clearance per kg body weight, mouse (mL/min/kg)") # Table 3 Mouse joint CL = 32.9 (CV% 6.05)
    lcl_rat <- log(23.5); label("Elimination clearance per kg body weight, rat (mL/min/kg)") # Table 3 Rat joint CL = 23.5 (CV% 3.80)
    lcl_rabbit <- log(1.43); label("Elimination clearance per kg body weight, rabbit (mL/min/kg)") # Table 3 Rabbit joint CL = 1.43 (CV% 14.5)
    lcl_cat <- log(2.90); label("Elimination clearance per kg body weight, cat (mL/min/kg)") # Table 3 Cat joint CL = 2.90 (CV% 4.78)
    lcl_monkey <- log(12.5); label("Elimination clearance per kg body weight, cynomolgus monkey (mL/min/kg)") # Table 3 Monkey joint CL = 12.5 (CV% 5.87)
    lcl_minipig <- log(6.08); label("Elimination clearance per kg body weight, minipig (mL/min/kg)") # Table 3 Minipig joint CL = 6.08 (CV% 6.37)
    lcl_dog <- log(9.01); label("Elimination clearance per kg body weight, dog (mL/min/kg)") # Table 3 Dog joint CL = 9.01 (CV% 4.15)
    lcl_horse <- log(5.51); label("Elimination clearance per kg body weight, horse (mL/min/kg)") # Table 3 Horse joint CL = 5.51 (CV% 5.49)

    # ---------------------------------------------------------------------
    # Species physiology (Supplementary Table S2). Cardiac output follows
    # Eq. 1, QCO = 0.235*BW^0.75 L/min; Table S2 tabulates the per-species
    # values, which match Eq. 1 except for mouse and rat (see vignette).
    # ---------------------------------------------------------------------
    bw <- fixed(70); label("Body weight, human (kg)") # Supplementary Table S2 Man BW = 70 kg; Table 3 Man (70)
    bw_mouse <- fixed(0.025); label("Body weight, mouse (kg)") # Supplementary Table S2 Mouse BW = 0.025 kg
    bw_rat <- fixed(0.25); label("Body weight, rat (kg)") # Supplementary Table S2 Rat BW = 0.25 kg
    bw_rabbit <- fixed(2); label("Body weight, rabbit (kg)") # Supplementary Table S2 Rabbit BW = 2 kg
    bw_cat <- fixed(5); label("Body weight, cat (kg)") # Supplementary Table S2 Cat BW = 5 kg
    bw_monkey <- fixed(7); label("Body weight, cynomolgus monkey (kg)") # Supplementary Table S2 Monkey BW = 7 kg
    bw_minipig <- fixed(14); label("Body weight, minipig (kg)") # Supplementary Table S2 Minipig BW = 14 kg
    bw_dog <- fixed(28); label("Body weight, dog (kg)") # Supplementary Table S2 Dog BW = 28 kg
    bw_horse <- fixed(530); label("Body weight, horse (kg)") # Supplementary Table S2 Horse BW = 530 kg

    v_blood <- fixed(5200); label("Blood volume VB, human (mL)") # Supplementary Table S2 Man VB = 5200 mL
    v_blood_mouse <- fixed(1.64); label("Blood volume VB, mouse (mL)") # Supplementary Table S2 Mouse VB = 1.64 mL
    v_blood_rat <- fixed(15.3); label("Blood volume VB, rat (mL)") # Supplementary Table S2 Rat VB = 15.3 mL
    v_blood_rabbit <- fixed(120); label("Blood volume VB, rabbit (mL)") # Supplementary Table S2 Rabbit VB = 120 mL
    v_blood_cat <- fixed(300); label("Blood volume VB, cat (mL)") # Supplementary Table S2 Cat VB = 300 mL
    v_blood_monkey <- fixed(420); label("Blood volume VB, cynomolgus monkey (mL)") # Supplementary Table S2 Monkey VB = 420 mL
    v_blood_minipig <- fixed(875); label("Blood volume VB, minipig (mL)") # Supplementary Table S2 Minipig VB = 875 mL
    v_blood_dog <- fixed(2520); label("Blood volume VB, dog (mL)") # Supplementary Table S2 Dog VB = 2520 mL
    v_blood_horse <- fixed(39800); label("Blood volume VB, horse (mL)") # Supplementary Table S2 Horse VB = 39800 mL

    q_co <- fixed(5690); label("Cardiac output QCO, human (mL/min)") # Supplementary Table S2 Man QCO = 5690 mL/min
    q_co_mouse <- fixed(14.0); label("Cardiac output QCO, mouse (mL/min)") # Supplementary Table S2 Mouse QCO = 14.0 mL/min
    q_co_rat <- fixed(80.0); label("Cardiac output QCO, rat (mL/min)") # Supplementary Table S2 Rat QCO = 80.0 mL/min
    q_co_rabbit <- fixed(395); label("Cardiac output QCO, rabbit (mL/min)") # Supplementary Table S2 Rabbit QCO = 395 mL/min
    q_co_cat <- fixed(786); label("Cardiac output QCO, cat (mL/min)") # Supplementary Table S2 Cat QCO = 786 mL/min
    q_co_monkey <- fixed(1010); label("Cardiac output QCO, cynomolgus monkey (mL/min)") # Supplementary Table S2 Monkey QCO = 1010 mL/min
    q_co_minipig <- fixed(1700); label("Cardiac output QCO, minipig (mL/min)") # Supplementary Table S2 Minipig QCO = 1700 mL/min
    q_co_dog <- fixed(2860); label("Cardiac output QCO, dog (mL/min)") # Supplementary Table S2 Dog QCO = 2860 mL/min
    q_co_horse <- fixed(26000); label("Cardiac output QCO, horse (mL/min)") # Supplementary Table S2 Horse QCO = 26000 mL/min

    # ---------------------------------------------------------------------
    # Residual error. ADAPT variance model V = (sigma1 + sigma2 * Y)^2
    # (Eq. 15), i.e. additive plus proportional on the SD scale. Neither
    # variance parameter is reported, so the form is kept and both
    # magnitudes are fixed at zero; see the vignette Errata.
    # ---------------------------------------------------------------------
    addSd <- fixed(0); label("Additive residual error, sigma1; not published (ug/mL)")
    propSd <- fixed(0); label("Proportional residual error, sigma2; not published (fraction)")
  })

  model({
    # 1. Species selection. The indicators are mutually exclusive; all 0
    #    selects human. A record with two indicators set to 1 makes isHuman
    #    negative and gives nonsense rather than an error.
    isMouse <- SPECIES_MOUSE
    isRat <- SPECIES_RAT
    isRabbit <- SPECIES_RABBIT
    isCat <- SPECIES_CAT
    isMonkey <- SPECIES_MACAQUE
    isMinipig <- SPECIES_PIG
    isDog <- SPECIES_DOG
    isHorse <- SPECIES_HORSE
    isHuman <- 1 - isMouse - isRat - isRabbit - isCat - isMonkey - isMinipig - isDog - isHorse

    bwSpecies <-
      isMouse * bw_mouse + isRat * bw_rat + isRabbit * bw_rabbit + isCat * bw_cat +
      isMonkey * bw_monkey + isMinipig * bw_minipig + isDog * bw_dog + isHorse * bw_horse +
      isHuman * bw
    vb <-
      isMouse * v_blood_mouse + isRat * v_blood_rat + isRabbit * v_blood_rabbit +
      isCat * v_blood_cat + isMonkey * v_blood_monkey + isMinipig * v_blood_minipig +
      isDog * v_blood_dog + isHorse * v_blood_horse + isHuman * v_blood
    qcoMin <-
      isMouse * q_co_mouse + isRat * q_co_rat + isRabbit * q_co_rabbit + isCat * q_co_cat +
      isMonkey * q_co_monkey + isMinipig * q_co_minipig + isDog * q_co_dog +
      isHorse * q_co_horse + isHuman * q_co
    clPerKg <-
      isMouse * exp(lcl_mouse) + isRat * exp(lcl_rat) + isRabbit * exp(lcl_rabbit) +
      isCat * exp(lcl_cat) + isMonkey * exp(lcl_monkey) + isMinipig * exp(lcl_minipig) +
      isDog * exp(lcl_dog) + isHorse * exp(lcl_horse) + isHuman * exp(lcl)

    # 2. Physiology. Flows and clearance are tabulated in mL/min and are
    #    converted to mL/h (x 60) because model time is in hours. Tissue
    #    volumes follow Eqs. 5-6 with unit tissue density, so body weight in kg
    #    becomes mL by x 1000.
    kp <- exp(lkp)
    cl <- clPerKg * bwSpecies * 60
    qco <- qcoMin * 60
    fd1 <- frac_qco_tissue1
    fd2 <- fd_total - fd1
    ft <- frac_tissue1
    v1 <- (bwSpecies * 1000 - vb) * ft
    v2 <- (bwSpecies * 1000 - vb) * (1 - ft)

    # 3. ODEs, Eqs. 2-4 on the amount scale (mg). Blood amount = VB*Rb*Cp, so
    #    an intravenous bolus into `central` reproduces Cp(0) = Dose/(VB*Rb).
    cp <- central / (vb * bpr)
    c1 <- peripheral1 / v1
    c2 <- peripheral2 / v2

    d/dt(central) <- qco * fd1 * bpr * (c1 / kp - cp) + qco * fd2 * bpr * (c2 / kp - cp) - cl * cp
    d/dt(peripheral1) <- qco * fd1 * bpr * (cp - c1 / kp)
    d/dt(peripheral2) <- qco * fd2 * bpr * (cp - c2 / kp)

    # Plasma concentration in ug/mL (dose in mg, volumes in mL: 1 mg/mL = 1000 ug/mL).
    Cc <- cp * 1000

    Cc ~ add(addSd) + prop(propSd) + combined1()
  })
}
