Personne_2021_permethrin_rat_pbpk <- function() {
  description <- paste(
    "Preclinical (rat). PBPK (whole-body, gestational, hybrid flow- and",
    "diffusion-limited; original implementation in MCSim). Maternal and",
    "fetal toxicokinetics of cis- and trans-permethrin in pregnant",
    "Sprague-Dawley rats and their litters throughout gestation following",
    "repeated daily oral gavage of technical permethrin (50 mg/kg, 40:60",
    "cis:trans; Personne 2021, Front Pediatr). Both isomers share one",
    "dynamic gestational rat and litter physiology (time-varying fat,",
    "mammary gland, placenta, maternal body weight, cardiac output, blood",
    "flows, and fetal brain, liver, blood and body growth as functions of",
    "gestational day GD = time/24 h). The maternal sub-model has two",
    "luminal GI compartments (stomach and intestinal lumen with gastric",
    "emptying, absorption and faecal excretion), four flow-limited tissues",
    "(GI tissue, liver, rapidly perfused tissues, placenta), six",
    "diffusion-limited tissues split into vascular/extracellular and",
    "intracellular spaces (kidney, fat, mammary gland, brain, slowly",
    "perfused tissues, muscle), and arterial blood; metabolism occurs in",
    "maternal GI tissue, liver and blood. The fetal sub-model lumps the",
    "litter (13.5 fetuses) into fetal blood, flow-limited liver and rest",
    "of body, and diffusion-limited brain, linked to maternal placenta by",
    "bidirectional transfer (negligible fetal metabolism). Parameterised",
    "with the GD15/GD20 Bayesian posterior means and fixed constants from",
    "Table 2; deterministic structural kinetics with the paper's 15%",
    "lognormal observation error and no inter-individual random effects."
  )
  reference <- paste(
    "Personne S, Brochot C, Marcelo P, Corona A, Desmots S, Robidel F,",
    "Lecomte A, Bach V, Zeman F. Evaluation of Placental Transfer and",
    "Tissue Distribution of cis- and Trans-Permethrin in Pregnant Rats",
    "and Fetuses Using a Physiological-Based Pharmacokinetic Model.",
    "Front Pediatr. 2021;9:730383. doi:10.3389/fped.2021.730383.",
    "PMID: 34631627. PMCID: PMC8495120. Physiological parameters: Table 1",
    "and Supplementary Table S1; chemical-specific parameters (GD15/GD20",
    "Bayesian calibration): Table 2; authoritative ODE structure:",
    "Supplementary Material Section 3 MCSim model code."
  )
  vignette <- "Personne_2021_permethrin_rat_pbpk"
  units <- list(
    time = "h",
    dosing = "ug",
    concentration = "ug/L"
  )
  dosing <- c("stomach_cis", "stomach_trans")

  # All 52 ODE states carry isomer-suffixed gestational PBPK names matching
  # the authors' Supplement 1 MCSim model code (26 states per isomer).
  paper_specific_compartments <- c(
    "stomach_cis",
    "gut_lumen_cis",
    "gut_cis",
    "liver_cis",
    "rp_cis",
    "placenta_cis",
    "ext_kidney_cis",
    "int_kidney_cis",
    "ext_fat_cis",
    "int_fat_cis",
    "ext_mammary_cis",
    "int_mammary_cis",
    "ext_brain_cis",
    "int_brain_cis",
    "ext_sp_cis",
    "int_sp_cis",
    "ext_muscle_cis",
    "int_muscle_cis",
    "blood_cis",
    "blood_fet_cis",
    "liver_fet_cis",
    "rb_fet_cis",
    "ext_brain_fet_cis",
    "int_brain_fet_cis",
    "feces_cis",
    "metab_cis",
    "stomach_trans",
    "gut_lumen_trans",
    "gut_trans",
    "liver_trans",
    "rp_trans",
    "placenta_trans",
    "ext_kidney_trans",
    "int_kidney_trans",
    "ext_fat_trans",
    "int_fat_trans",
    "ext_mammary_trans",
    "int_mammary_trans",
    "ext_brain_trans",
    "int_brain_trans",
    "ext_sp_trans",
    "int_sp_trans",
    "ext_muscle_trans",
    "int_muscle_trans",
    "blood_trans",
    "blood_fet_trans",
    "liver_fet_trans",
    "rb_fet_trans",
    "ext_brain_fet_trans",
    "int_brain_fet_trans",
    "feces_trans",
    "metab_trans"
  )

  # Issue #482: every ODE state holds an amount in ug (Supplement 1 MCSim
  # code header: 'Amount: microg').
  compartmentData <- list(
    # cis-permethrin maternal absorption and tissues
    stomach_cis       = list(analyte = "cis-permethrin", units = "ug", specimen = "administration site", verified = TRUE),
    gut_lumen_cis     = list(analyte = "cis-permethrin", units = "ug", specimen = "administration site", verified = TRUE),
    gut_cis           = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    liver_cis         = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    rp_cis            = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    placenta_cis      = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_kidney_cis    = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_kidney_cis    = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_fat_cis       = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_fat_cis       = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_mammary_cis   = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_mammary_cis   = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_brain_cis     = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_brain_cis     = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_sp_cis        = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_sp_cis        = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_muscle_cis    = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_muscle_cis    = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    blood_cis         = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    # cis-permethrin fetal tissues (whole litter) and elimination sinks
    blood_fet_cis     = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    liver_fet_cis     = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    rb_fet_cis        = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_brain_fet_cis = list(analyte = "cis-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_brain_fet_cis = list(analyte = "cis-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    feces_cis         = list(analyte = "cis-permethrin", units = "ug", specimen = "faeces", verified = TRUE),
    metab_cis         = list(analyte = "cis-permethrin", units = "ug", specimen = "not applicable", verified = TRUE),
    # trans-permethrin maternal absorption and tissues
    stomach_trans       = list(analyte = "trans-permethrin", units = "ug", specimen = "administration site", verified = TRUE),
    gut_lumen_trans     = list(analyte = "trans-permethrin", units = "ug", specimen = "administration site", verified = TRUE),
    gut_trans           = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    liver_trans         = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    rp_trans            = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    placenta_trans      = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_kidney_trans    = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_kidney_trans    = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_fat_trans       = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_fat_trans       = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_mammary_trans   = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_mammary_trans   = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_brain_trans     = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_brain_trans     = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_sp_trans        = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_sp_trans        = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_muscle_trans    = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_muscle_trans    = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    blood_trans         = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    # trans-permethrin fetal tissues (whole litter) and elimination sinks
    blood_fet_trans     = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    liver_fet_trans     = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    rb_fet_trans        = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    ext_brain_fet_trans = list(analyte = "trans-permethrin", units = "ug", specimen = "whole blood", verified = TRUE),
    int_brain_fet_trans = list(analyte = "trans-permethrin", units = "ug", specimen = "tissue", verified = TRUE),
    feces_trans         = list(analyte = "trans-permethrin", units = "ug", specimen = "faeces", verified = TRUE),
    metab_trans         = list(analyte = "trans-permethrin", units = "ug", specimen = "not applicable", verified = TRUE)
  )

  covariateData <- list(
    WT = list(
      description = "Body weight",
      units = "kg",
      type = "continuous",
      reference_category = NULL,
      notes = paste(
        "Maternal body weight at gestational day 0 (BW0, mean 0.277 +/-",
        "0.027 kg in Personne 2021 Methods and Table 1). Constant maternal",
        "organ volumes and GD0 cardiac output scale with WT; time-varying",
        "pregnant body weight BW(GD) is computed internally from WT plus",
        "gestational increments in fat, mammary gland, placenta and fetus",
        "(Supplementary Table S1 and MCSim code)."
      ),
      source_name = "BW0"
    )
  )

  population <- list(
    species = "rat (Sprague-Dawley, pregnant dams and fetuses)",
    n_subjects = 84L,
    n_studies = 1L,
    age_range = "adult pregnant females, gestational day (GD) 0 to GD20",
    weight_range = "0.277 +/- 0.027 kg at GD0; 0.356 +/- 0.024 kg at GD15; 0.422 +/- 0.028 kg at GD20",
    sex_female_pct = 100,
    disease_state = "Healthy pregnant Sprague-Dawley rats (Janvier Labs); mean litter size 13.5 +/- 2 fetuses",
    dose_range = paste(
      "Daily oral gavage of 50 mg/kg permethrin (40:60 cis:trans, i.e.",
      "20 mg/kg cis-permethrin and 30 mg/kg trans-permethrin) in corn oil",
      "(2 mL/kg) from GD1 to GD1, GD15 or GD20; n = 4 dams sacrificed per",
      "time point (1, 2, 3, 4, 6, 10 and 24 h post-dose; 3 x 7 x 4 = 84",
      "dams)."
    ),
    regions = "France (INERIS / Universite de Picardie Jules Verne)",
    notes = paste(
      "Materials and Methods ('Animals and Experimental Design') and",
      "Tables 1-2. Placenta and fetal blood, liver and brain samples were",
      "pooled by litter at GD15 (placenta) and GD20 (placenta and fetus).",
      "Bayesian MCMC calibration (MCSim v5.6.6) was performed separately",
      "for GD1 (single dose) and GD15/GD20 (repeated daily dosing); this",
      "packaged model carries the full GD15/GD20 gestational calibration",
      "(both isomers, maternal + placental + fetal)."
    )
  )

  ini({
    # ---------------------------------------------------------------------
    # Litter size (Methods: 'mean number of fetuses per litter was 13.5 +/- 2')
    # ---------------------------------------------------------------------
    n_fet <- fixed(13.5); label("Mean number of fetuses per litter (unitless)") # Methods 'Animals and Experimental Design': 13.5 +/- 2

    # ---------------------------------------------------------------------
    # Tissue:blood partition coefficients -- cis-permethrin (Table 2, GD15/20)
    # GI:blood partition coefficient equals kidney:blood (Table 2: 'Equal to PCKid').
    # ---------------------------------------------------------------------
    lkp_liver_cis    <- log(1.48);        label("cis-Permethrin maternal liver:blood partition coefficient (unitless)")         # Table 2 PCLiv GD15/20 posterior mean = 1.48 (95% CI 1.37-1.61)
    lkp_fat_cis      <- log(545);         label("cis-Permethrin maternal fat:blood partition coefficient (unitless)")           # Table 2 PCFat GD15/20 posterior mean = 545 (95% CI 414-744)
    lkp_mammary_cis  <- log(436);         label("cis-Permethrin maternal mammary gland:blood partition coefficient (unitless)") # Table 2 PCMam GD15/20 posterior mean = 436 (95% CI 312-654)
    lkp_muscle_cis   <- fixed(log(1.2));  label("cis-Permethrin maternal muscle:blood partition coefficient (unitless)")        # Table 2 PCMusc cis 'Fixed to 1.2'
    lkp_brain_cis    <- log(1.15);        label("cis-Permethrin maternal brain:blood partition coefficient (unitless)")         # Table 2 PCBrain GD15/20 posterior mean = 1.15 (95% CI 1.08-1.26)
    lkp_kidney_cis   <- log(3.00);        label("cis-Permethrin maternal kidney:blood partition coefficient (unitless)")        # Table 2 PCKid GD15/20 posterior mean = 3.00 (95% CI 2.78-3.32); also used for PCGI
    lkp_placenta_cis <- log(3.52);        label("cis-Permethrin placenta:blood partition coefficient (unitless)")               # Table 2 PCPla GD15/20 posterior mean = 3.52 (95% CI 3.14-4.03)
    lkp_sp_cis       <- log(4.55);        label("cis-Permethrin slowly perfused:blood partition coefficient (unitless)")        # Table 2 PCSp GD15/20 posterior mean = 4.55 (95% CI 3.42-6.21)
    lkp_rp_cis       <- fixed(log(1.1));  label("cis-Permethrin rapidly perfused:blood partition coefficient (unitless)")       # Table 2 PCRp cis 'Fixed to 1.1'

    # ---------------------------------------------------------------------
    # Tissue:blood partition coefficients -- trans-permethrin (Table 2, GD15/20)
    # ---------------------------------------------------------------------
    lkp_liver_trans    <- log(1.36);        label("trans-Permethrin maternal liver:blood partition coefficient (unitless)")         # Table 2 PCLiv GD15/20 posterior mean = 1.36 (95% CI 1.19-1.61)
    lkp_fat_trans      <- log(165);         label("trans-Permethrin maternal fat:blood partition coefficient (unitless)")           # Table 2 PCFat GD15/20 posterior mean = 165 (95% CI 119-234)
    lkp_mammary_trans  <- log(46.7);        label("trans-Permethrin maternal mammary gland:blood partition coefficient (unitless)") # Table 2 PCMam GD15/20 posterior mean = 46.7 (95% CI 42.9-52.1)
    lkp_muscle_trans   <- fixed(log(0.82)); label("trans-Permethrin maternal muscle:blood partition coefficient (unitless)")        # Table 2 PCMusc trans 'Fixed to 0.82'
    lkp_brain_trans    <- log(0.64);        label("trans-Permethrin maternal brain:blood partition coefficient (unitless)")         # Table 2 PCBrain GD15/20 posterior mean = 0.64 (95% CI 0.58-0.73)
    lkp_kidney_trans   <- fixed(log(0.21)); label("trans-Permethrin maternal kidney:blood partition coefficient (unitless)")        # Table 2 PCKid trans 'Fixed to 0.21'; also used for PCGI
    lkp_placenta_trans <- log(3.00);        label("trans-Permethrin placenta:blood partition coefficient (unitless)")               # Table 2 PCPla GD15/20 posterior mean = 3.00 (95% CI 2.67-3.47)
    lkp_sp_trans       <- log(1.55);        label("trans-Permethrin slowly perfused:blood partition coefficient (unitless)")        # Table 2 PCSp GD15/20 posterior mean = 1.55 (95% CI 0.35-12.8)
    lkp_rp_trans       <- fixed(log(0.21)); label("trans-Permethrin rapidly perfused:blood partition coefficient (unitless)")       # Table 2 PCRp trans 'Fixed to 0.21'

    # ---------------------------------------------------------------------
    # Permeability coefficients (dimensionless fraction of tissue blood flow,
    # scF_PS_* in Supplement 1 MCSim code; multiplied by tissue blood flow Q
    # to obtain PS in L/h). Table 2 header prints '(L/h)' but the MCSim code
    # multiplies every parameter by Q and bounds priors on (1e-5, 1).
    # ---------------------------------------------------------------------
    lps_kidney        <- log(0.24);        label("Kidney permeability coefficient; fraction of kidney blood flow, shared across isomers (fraction)") # Table 2 PSKid GD15/20 = 0.24 (0.14-0.3); MCSim scF_PS_Kid
    lps_brain_cis     <- log(3.5e-3);      label("cis-Permethrin maternal brain permeability; fraction of brain blood flow (fraction)")             # Table 2 PSBrain cis GD15/20 = 3.5e-3 (3.1-4.1e-3); MCSim scF_PS_Brain_CisPerm
    lps_fat_cis       <- log(4.5e-2);      label("cis-Permethrin fat permeability; fraction of fat blood flow (fraction)")                          # Table 2 PSFat cis GD15/20 = 4.5e-2 (4-5.4e-2); MCSim scF_PS_Fat_CisPerm
    lps_mammary_cis   <- log(0.125);       label("cis-Permethrin mammary permeability; fraction of mammary blood flow (fraction)")                  # Table 2 PSMam cis GD15/20 = 0.125 (0.112-0.147); MCSim scF_PS_Mam_CisPerm
    lps_muscle_cis    <- fixed(log(0.32)); label("cis-Permethrin muscle permeability; fraction of muscle blood flow (fraction)")                    # Table 2 PSMusc cis 'Fixed to 0.32'; MCSim scF_PS_Musc_CisPerm
    lps_sp_cis        <- log(0.79);        label("cis-Permethrin slowly perfused permeability; fraction of tissue blood flow (fraction)")           # Table 2 PSSp cis GD15/20 = 0.79 (0.58-0.99); MCSim scF_PS_Sp_CisPerm

    lps_brain_trans   <- log(2.2e-3);      label("trans-Permethrin maternal brain permeability; fraction of brain blood flow (fraction)")           # Table 2 PSBrain trans GD15/20 = 2.2e-3 (1.8-2.8e-3); MCSim scF_PS_Brain_TransPerm
    lps_fat_trans     <- log(9.2e-3);      label("trans-Permethrin fat permeability; fraction of fat blood flow (fraction)")                        # Table 2 PSFat trans GD15/20 = 9.2e-3 (8.3-10.6e-3); MCSim scF_PS_Fat_TransPerm
    lps_mammary_trans <- log(0.253);       label("trans-Permethrin mammary permeability; fraction of mammary blood flow (fraction)")                # Table 2 PSMam trans GD15/20 = 0.253 (0.172-0.368); MCSim scF_PS_Mam_TransPerm
    lps_muscle_trans  <- fixed(log(0.48)); label("trans-Permethrin muscle permeability; fraction of muscle blood flow (fraction)")                  # Table 2 PSMusc trans 'Fixed to 0.48'; MCSim scF_PS_Musc_TransPerm
    lps_sp_trans      <- log(0.11);        label("trans-Permethrin slowly perfused permeability; fraction of tissue blood flow (fraction)")         # Table 2 PSSp trans GD15/20 = 0.11 (0.03-0.19); MCSim scF_PS_Sp_TransPerm

    # ---------------------------------------------------------------------
    # GI transit, intestinal absorption and faecal excretion rate constants (Table 2)
    # ---------------------------------------------------------------------
    lkst_cis    <- log(0.18);        label("cis-Permethrin stomach-to-intestine transfer rate constant Ksi (1/h)")   # Table 2 Ksi cis GD15/20 = 0.18 (0.17-0.19)
    lka_cis     <- fixed(log(0.52)); label("cis-Permethrin intestinal absorption rate constant Kai (1/h)")           # Table 2 Kai cis 'Fixed to 0.52' (from Willemin 2016)
    lkfec_cis   <- log(0.020);       label("cis-Permethrin faecal excretion rate constant KFec (1/h)")               # Table 2 KFec cis GD15/20 = 0.020 (0.018-0.024)

    lkst_trans  <- log(0.084);       label("trans-Permethrin stomach-to-intestine transfer rate constant Ksi (1/h)") # Table 2 Ksi trans GD15/20 = 0.084 (0.075-0.096)
    lka_trans   <- fixed(log(1.30)); label("trans-Permethrin intestinal absorption rate constant Kai (1/h)")         # Table 2 Kai trans 'Fixed to 1.30' (from Willemin 2016)
    lkfec_trans <- log(0.033);       label("trans-Permethrin faecal excretion rate constant KFec (1/h)")             # Table 2 KFec trans GD15/20 = 0.033 (0.028-0.040)

    # ---------------------------------------------------------------------
    # Maternal metabolic clearances scaled by BW (L/h/kg; Table 2)
    # ---------------------------------------------------------------------
    lcl_gi_cis      <- fixed(log(0.04)); label("cis-Permethrin intestinal metabolic clearance per kg BW (L/h/kg)")   # Table 2 CLGI cis 'Fixed to 0.04' (from Willemin 2016)
    lcl_blood_cis   <- fixed(log(0.07)); label("cis-Permethrin blood metabolic clearance per kg BW (L/h/kg)")        # Table 2 CLBlood cis 'Fixed to 0.07' (from Willemin 2016)
    lcl_liver_cis   <- log(2.40);        label("cis-Permethrin hepatic metabolic clearance per kg BW (L/h/kg)")      # Table 2 CLLiv cis GD15/20 = 2.40 (2.3-2.6)

    lcl_gi_trans    <- fixed(log(0.3));  label("trans-Permethrin intestinal metabolic clearance per kg BW (L/h/kg)") # Table 2 CLGI trans 'Fixed to 0.3' (from Willemin 2016)
    lcl_blood_trans <- fixed(log(0.29)); label("trans-Permethrin blood metabolic clearance per kg BW (L/h/kg)")      # Table 2 CLBlood trans 'Fixed to 0.29' (from Willemin 2016)
    lcl_liver_trans <- log(20.5);        label("trans-Permethrin hepatic metabolic clearance per kg BW (L/h/kg)")    # Table 2 CLLiv trans GD15/20 = 20.5 (19.3-22.2)

    # ---------------------------------------------------------------------
    # Placental transfer and fetal distribution parameters (Table 2; shared
    # across cis- and trans-permethrin in Supplement 1 MCSim code)
    # ---------------------------------------------------------------------
    lktrans1      <- log(1.91);   label("Dam-to-fetus placental transfer clearance scKtrans1 (L/h/kg^0.75)")             # Table 2 scKtrans1 = 1.91 (1.39-2.65)
    lktrans2      <- log(2.52);   label("Fetus-to-dam placental transfer clearance scKtrans2 (L/h/kg^0.75)")             # Table 2 scKtrans2 = 2.52 (1.85-3.22)
    lkp_liver_fet <- log(5.41);   label("Fetal liver:blood partition coefficient PCLiv_F (unitless)")                    # Table 2 PCLiv_F = 5.41 (4.97-6.11)
    lkp_brain_fet <- log(2.01);   label("Fetal brain:blood partition coefficient PCBrain_F (unitless)")                  # Table 2 PCBrain_F = 2.01 (1.84-2.24)
    lkp_rest_fet  <- log(57.20);  label("Fetal rest-of-body:blood partition coefficient PCRB_F (unitless)")              # Table 2 PCRB_F = 57.20 (45-75.5); absorbed 1/VRB_F in MCSim code
    lps_brain_fet <- log(7.9e-3); label("Fetal brain permeability; fraction of fetal brain blood flow (fraction)")       # Table 2 PSBrain_F = 7.9e-3 (5.9-14.2e-3); MCSim scF_PS_Brain_F

    # ---------------------------------------------------------------------
    # Observation error (Methods 'Chemical Specific Parameters': 'The
    # likelihood of the data was assumed to follow a lognormal distribution
    # with 15% of error.')
    # ---------------------------------------------------------------------
    propSd <- fixed(0.15); label("Proportional observation error SD approximating 15% lognormal likelihood error (fraction)") # Methods: 'lognormal distribution with 15% of error'
  })

  model({
    # =====================================================================
    # 1. Back-transform chemical-specific parameters
    # =====================================================================
    kp_liver_cis    <- exp(lkp_liver_cis)
    kp_fat_cis      <- exp(lkp_fat_cis)
    kp_mammary_cis  <- exp(lkp_mammary_cis)
    kp_muscle_cis   <- exp(lkp_muscle_cis)
    kp_brain_cis    <- exp(lkp_brain_cis)
    kp_kidney_cis   <- exp(lkp_kidney_cis)
    kp_gi_cis       <- kp_kidney_cis  # Table 2: 'GI: blood (PCGI): Equal to PCKid'
    kp_placenta_cis <- exp(lkp_placenta_cis)
    kp_sp_cis       <- exp(lkp_sp_cis)
    kp_rp_cis       <- exp(lkp_rp_cis)

    kp_liver_trans    <- exp(lkp_liver_trans)
    kp_fat_trans      <- exp(lkp_fat_trans)
    kp_mammary_trans  <- exp(lkp_mammary_trans)
    kp_muscle_trans   <- exp(lkp_muscle_trans)
    kp_brain_trans    <- exp(lkp_brain_trans)
    kp_kidney_trans   <- exp(lkp_kidney_trans)
    kp_gi_trans       <- kp_kidney_trans # Table 2: 'GI: blood (PCGI): Equal to PCKid'
    kp_placenta_trans <- exp(lkp_placenta_trans)
    kp_sp_trans       <- exp(lkp_sp_trans)
    kp_rp_trans       <- exp(lkp_rp_trans)

    scf_ps_kidney        <- exp(lps_kidney)
    scf_ps_brain_cis     <- exp(lps_brain_cis)
    scf_ps_fat_cis       <- exp(lps_fat_cis)
    scf_ps_mammary_cis   <- exp(lps_mammary_cis)
    scf_ps_muscle_cis    <- exp(lps_muscle_cis)
    scf_ps_sp_cis        <- exp(lps_sp_cis)

    scf_ps_brain_trans   <- exp(lps_brain_trans)
    scf_ps_fat_trans     <- exp(lps_fat_trans)
    scf_ps_mammary_trans <- exp(lps_mammary_trans)
    scf_ps_muscle_trans  <- exp(lps_muscle_trans)
    scf_ps_sp_trans      <- exp(lps_sp_trans)

    kst_cis    <- exp(lkst_cis)
    ka_cis     <- exp(lka_cis)
    kfec_cis   <- exp(lkfec_cis)
    kst_trans  <- exp(lkst_trans)
    ka_trans   <- exp(lka_trans)
    kfec_trans <- exp(lkfec_trans)

    sc_cl_gi_cis      <- exp(lcl_gi_cis)
    sc_cl_blood_cis   <- exp(lcl_blood_cis)
    sc_cl_liver_cis   <- exp(lcl_liver_cis)
    sc_cl_gi_trans    <- exp(lcl_gi_trans)
    sc_cl_blood_trans <- exp(lcl_blood_trans)
    sc_cl_liver_trans <- exp(lcl_liver_trans)

    sc_ktrans1    <- exp(lktrans1)
    sc_ktrans2    <- exp(lktrans2)
    kp_liver_fet  <- exp(lkp_liver_fet)
    kp_brain_fet  <- exp(lkp_brain_fet)
    kp_rest_fet   <- exp(lkp_rest_fet)
    scf_ps_brain_fet <- exp(lps_brain_fet)

    # =====================================================================
    # 2. Rat gestational physiology constants (Table 1 and Supplement 1)
    #    WT = BW0 (maternal body weight at GD0, kg; study mean 0.277 kg).
    # =====================================================================
    qci0          <- 24.56       # Table 1 QCI at GD0 (L/h/kg); Dowell & Kauer 1997
    scf_vblood    <- 0.06        # Table 1 VBlood (fraction of BW0)
    scf_vgi       <- 0.027       # Table 1 VGI (fraction of BW0)
    scf_vliv      <- 0.0351      # Table 1 VLiv (fraction of BW0; measured in this study)
    scf_vmusc     <- 0.404       # Table 1 VMusc (fraction of BW0)
    scf_vbrain    <- 0.0073      # Table 1 VBrain (fraction of BW0)
    scf_vkid      <- 0.0076      # Table 1 VKid (fraction of BW0)
    scf_vnp       <- 0.05        # Table 1 VNP non-perfused (fraction of BW0)
    scf_vrp       <- 0.046       # Table 1 VRP rapidly perfused (fraction of BW0)
    # GD0 fat and mammary fractions from Table 1 GD0 volumes (0.017 L and
    # 0.0024 L) divided by Table 1 GD0 body weight (0.277 kg):
    scf_vfat0     <- 0.017 / 0.277
    scf_vmam0     <- 0.0024 / 0.277

    # Vascular (extracellular) blood volume fraction of diffusion-limited tissues (Table 1)
    scf_v_ext_brain <- 0.03      # Table 1 BVBrain
    scf_v_ext_musc  <- 0.04      # Table 1 BVMusc
    scf_v_ext_kid   <- 0.16      # Table 1 BVKid
    scf_v_ext_fat   <- 0.02      # Table 1 BVFat
    scf_v_ext_mam   <- 0.02      # Table 1 BVMam (assimilated to fat)
    scf_v_ext_sp    <- 0.05      # Table 1 adult value 0.05 from Willemin 2016 (printed on BVRB_1F row; fetal RB is flow-limited)

    # Maternal tissue blood flow fractions of GD0 cardiac output QC0 (Table 1)
    scf_qgi       <- 0.151       # Table 1 QGI (portal / GI tract)
    scf_qliv      <- 0.024       # Table 1 QLiv (hepatic artery)
    scf_qmusc     <- 0.278       # Table 1 QMusc
    scf_qbrain    <- 0.02        # Table 1 QBrain
    scf_qkid      <- 0.141       # Table 1 QKid
    scf_qsp       <- 0.063       # Table 1 'Slowly perfused' (0.063; mislabelled QRp in Table 1)
    # GD0 fat and mammary blood flow fractions from Table 1 GD0 flows
    # (0.21 L/h and 0.012 L/h) divided by QC0 = 24.56 * 0.277 L/h:
    scf_qfat0     <- 0.21 / (24.56 * 0.277)
    scf_qmam0     <- 0.012 / (24.56 * 0.277)

    # Fetal physiological constants (Table 1)
    qci_1f            <- 22.8    # Table 1 QCI1F (L/h/kg)
    scf_vblood_f      <- 0.0676  # Table 1 VBlood_1F (fraction of fetal BW)
    scf_qbrain_f      <- 0.1055  # Table 1 QBrain_1F (fraction of fetal QC)
    scf_qliv_f        <- 0.061   # Table 1 QLiv_1F (fraction of fetal QC)
    scf_v_ext_brain_f <- 0.03    # Table 1 BVBrain_1F

    # =====================================================================
    # 3. Constant maternal tissue volumes (L) and blood flows (L/h) (MCSim Scale)
    # =====================================================================
    v_fat0        <- scf_vfat0 * WT
    v_mam0        <- scf_vmam0 * WT
    v_gi          <- scf_vgi * WT
    v_liv         <- scf_vliv * WT
    v_rp          <- scf_vrp * WT
    v_kid         <- scf_vkid * WT
    v_ext_kid     <- v_kid * scf_v_ext_kid
    v_int_kid     <- v_kid * (1 - scf_v_ext_kid)
    v_blood       <- scf_vblood * WT
    v_musc        <- scf_vmusc * WT
    v_ext_musc    <- v_musc * scf_v_ext_musc
    v_int_musc    <- v_musc * (1 - scf_v_ext_musc)
    v_brain       <- scf_vbrain * WT
    v_ext_brain   <- v_brain * scf_v_ext_brain
    v_int_brain   <- v_brain * (1 - scf_v_ext_brain)
    v_sp          <- WT * (1 - scf_vgi - scf_vliv - scf_vmusc - scf_vbrain -
                           scf_vrp - scf_vkid - scf_vblood - scf_vfat0 -
                           scf_vmam0 - scf_vnp)
    v_ext_sp      <- v_sp * scf_v_ext_sp
    v_int_sp      <- v_sp * (1 - scf_v_ext_sp)

    qc0           <- qci0 * WT
    q_gi          <- qc0 * scf_qgi
    q_liv         <- qc0 * scf_qliv
    q_liv_out     <- q_gi + q_liv
    q_musc        <- qc0 * scf_qmusc
    q_brain       <- qc0 * scf_qbrain
    q_sp          <- qc0 * scf_qsp
    q_kid         <- qc0 * scf_qkid
    q_mam0        <- qc0 * scf_qmam0
    q_fat0        <- qc0 * scf_qfat0

    # Constant permeability-area products (L/h; MCSim Scale)
    ps_kid_val       <- scf_ps_kidney * q_kid
    ps_brain_cis     <- scf_ps_brain_cis * q_brain
    ps_brain_trans   <- scf_ps_brain_trans * q_brain
    ps_sp_cis        <- scf_ps_sp_cis * q_sp
    ps_sp_trans      <- scf_ps_sp_trans * q_sp
    ps_muscle_cis    <- scf_ps_muscle_cis * q_musc
    ps_muscle_trans  <- scf_ps_muscle_trans * q_musc

    # =====================================================================
    # 4. Dynamic gestational physiology (GD = time / 24 h; Table S1 / MCSim)
    # =====================================================================
    gd <- time / 24

    # Maternal growing volumes (L)
    v_mam         <- v_mam0 * (1 + 0.201 * gd)
    v_ext_mam     <- v_mam * scf_v_ext_mam
    v_int_mam     <- v_mam * (1 - scf_v_ext_mam)
    v_fat         <- v_fat0 * (1 + 0.044 * gd)
    v_ext_fat     <- v_fat * scf_v_ext_fat
    v_int_fat     <- v_fat * (1 - scf_v_ext_fat)
    v_pla_1f      <- (0.6 / (1 + 5000 * exp(-0.0240 * gd * 24))) / 1000
    v_pla         <- v_pla_1f * n_fet

    # Fetal growth (whole litter; L or kg)
    v_1fet        <- (0.1089 + 16 * exp(-exp(5.515 - 0.2565 * gd))) / 1000
    v_fet         <- v_1fet * n_fet
    v_brain_1f    <- (4.191 * exp(-exp(2.554 - 0.06726 * gd))) / 1000
    v_brain_f     <- v_brain_1f * n_fet
    v_ext_brain_f <- v_brain_f * scf_v_ext_brain_f
    v_int_brain_f <- v_brain_f * (1 - scf_v_ext_brain_f)
    v_liv_1f      <- (0.3152 * exp(-exp(11.49 - 0.649 * gd))) / 1000
    v_liv_1f_16   <- (0.3152 * exp(-exp(11.49 - 0.649 * 16))) / 1000
    if (gd < 16) {
      v_liv_f <- v_liv_1f_16 * n_fet
    } else {
      v_liv_f <- v_liv_1f * n_fet
    }
    v_blood_f     <- v_fet * scf_vblood_f
    v_rb_f        <- v_fet - (v_brain_f + v_liv_f + v_blood_f)

    # Maternal body weight and cardiac output (kg, L/h)
    bw  <- WT + (v_fat - v_fat0) + (v_mam - v_mam0) + v_pla + v_fet
    qci <- 24.56 - 0.1323 * gd
    qc  <- qci * bw

    # Maternal changing blood flows (L/h)
    q_mam <- q_mam0 * (v_mam / v_mam0)
    q_fat <- q_fat0 * (v_fat / v_fat0)
    if (gd < 6) {
      qdec <- 0
    } else if (gd < 10) {
      qdec <- 0.55 * (gd - 6)
    } else {
      qdec <- 2.2 * exp(-0.23 * (gd - 10))
    }
    if (gd < 12) {
      qcap <- 0
    } else {
      qcap <- (0.1207 * (gd - 12))^4.36
    }
    q_pla_1f <- ((0.02 * qdec) + qcap) / 24
    q_pla    <- q_pla_1f * n_fet
    q_rp     <- qc - q_mam - q_fat - q_gi - q_liv - q_musc - q_brain - q_sp - q_kid - q_pla

    # Fetal blood flows (whole litter; L/h)
    qc_f      <- qci_1f * v_1fet * n_fet
    q_brain_f <- qc_f * scf_qbrain_f
    q_liv_f   <- qc_f * scf_qliv_f
    q_rb_f    <- qc_f - q_brain_f - q_liv_f

    # Time-varying permeability-area products (L/h)
    ps_fat_cis       <- scf_ps_fat_cis * q_fat
    ps_fat_trans     <- scf_ps_fat_trans * q_fat
    ps_mammary_cis   <- scf_ps_mammary_cis * q_mam
    ps_mammary_trans <- scf_ps_mammary_trans * q_mam
    ps_brain_f       <- scf_ps_brain_fet * q_brain_f

    # Maternal clearances (L/h) and bidirectional placental transfer (L/h)
    cl_gi_cis      <- sc_cl_gi_cis * bw
    cl_blood_cis   <- sc_cl_blood_cis * bw
    cl_liver_cis   <- sc_cl_liver_cis * bw
    cl_gi_trans    <- sc_cl_gi_trans * bw
    cl_blood_trans <- sc_cl_blood_trans * bw
    cl_liver_trans <- sc_cl_liver_trans * bw

    ktrans1 <- sc_ktrans1 * (v_1fet^0.75 * n_fet)
    ktrans2 <- sc_ktrans2 * (v_1fet^0.75 * n_fet)

    # =====================================================================
    # 5. cis-Permethrin concentrations (ug/L) and ODEs (Supplement 1 MCSim)
    # =====================================================================
    c_ext_kid_cis   <- ext_kidney_cis / v_ext_kid
    c_ext_fat_cis   <- ext_fat_cis / v_ext_fat
    c_ext_mam_cis   <- ext_mammary_cis / v_ext_mam
    c_ext_brain_cis <- ext_brain_cis / v_ext_brain
    c_ext_sp_cis    <- ext_sp_cis / v_ext_sp
    c_ext_musc_cis  <- ext_muscle_cis / v_ext_musc

    c_int_kid_cis   <- int_kidney_cis / v_int_kid
    c_int_fat_cis   <- int_fat_cis / v_int_fat
    c_int_mam_cis   <- int_mammary_cis / v_int_mam
    c_int_brain_cis <- int_brain_cis / v_int_brain
    c_int_sp_cis    <- int_sp_cis / v_int_sp
    c_int_musc_cis  <- int_muscle_cis / v_int_musc

    cout_gi_cis     <- gut_cis / (v_gi * kp_gi_cis)
    cout_liv_cis    <- liver_cis / (v_liv * kp_liver_cis)
    cout_rp_cis     <- rp_cis / (v_rp * kp_rp_cis)
    cout_pla_cis    <- placenta_cis / (v_pla * kp_placenta_cis)
    cout_kid_cis    <- c_int_kid_cis / kp_kidney_cis
    cout_fat_cis    <- c_int_fat_cis / kp_fat_cis
    cout_mam_cis    <- c_int_mam_cis / kp_mammary_cis
    cout_brain_cis  <- c_int_brain_cis / kp_brain_cis
    cout_sp_cis     <- c_int_sp_cis / kp_sp_cis
    cout_musc_cis   <- c_int_musc_cis / kp_muscle_cis
    ca_cis          <- blood_cis / v_blood

    c_ext_brain_f_cis <- ext_brain_fet_cis / v_ext_brain_f
    c_int_brain_f_cis <- int_brain_fet_cis / v_int_brain_f
    cout_brain_f_cis  <- c_int_brain_f_cis / kp_brain_fet
    cout_liv_f_cis    <- liver_fet_cis / (v_liv_f * kp_liver_fet)
    # Authoritative MCSim code line: `Cout_CisPerm_RB_F = A_CisPerm_RB_F / PC_RB_F;`
    # (omits VRB_F, absorbed into calibrated PC_RB_F = 57.20; see vignette Errata).
    cout_rb_f_cis     <- rb_fet_cis / kp_rest_fet
    ca_f_cis          <- blood_fet_cis / v_blood_f

    r_abs_cis       <- ka_cis * gut_lumen_cis
    r_fec_cis       <- kfec_cis * gut_lumen_cis
    r_met_gi_cis    <- cl_gi_cis * cout_gi_cis
    r_met_blood_cis <- cl_blood_cis * ca_cis
    r_met_liv_cis   <- cl_liver_cis * cout_liv_cis
    r_to_fet_cis    <- ktrans1 * cout_pla_cis
    r_to_pla_cis    <- ktrans2 * ca_f_cis

    d/dt(stomach_cis)     <- -kst_cis * stomach_cis
    d/dt(gut_lumen_cis)   <- kst_cis * stomach_cis - r_abs_cis - r_fec_cis
    d/dt(gut_cis)         <- q_gi * (ca_cis - cout_gi_cis) + r_abs_cis - r_met_gi_cis
    d/dt(liver_cis)       <- q_liv * ca_cis + q_gi * cout_gi_cis - q_liv_out * cout_liv_cis - r_met_liv_cis
    d/dt(rp_cis)          <- q_rp * (ca_cis - cout_rp_cis)
    d/dt(placenta_cis)    <- q_pla * (ca_cis - cout_pla_cis) - r_to_fet_cis + r_to_pla_cis

    d/dt(int_kidney_cis)  <- ps_kid_val * (c_ext_kid_cis - cout_kid_cis)
    d/dt(ext_kidney_cis)  <- q_kid * (ca_cis - c_ext_kid_cis) + ps_kid_val * (cout_kid_cis - c_ext_kid_cis)
    d/dt(int_muscle_cis)  <- ps_muscle_cis * (c_ext_musc_cis - cout_musc_cis)
    d/dt(ext_muscle_cis)  <- q_musc * (ca_cis - c_ext_musc_cis) + ps_muscle_cis * (cout_musc_cis - c_ext_musc_cis)
    d/dt(int_fat_cis)     <- ps_fat_cis * (c_ext_fat_cis - cout_fat_cis)
    d/dt(ext_fat_cis)     <- q_fat * (ca_cis - c_ext_fat_cis) + ps_fat_cis * (cout_fat_cis - c_ext_fat_cis)
    d/dt(int_mammary_cis) <- ps_mammary_cis * (c_ext_mam_cis - cout_mam_cis)
    d/dt(ext_mammary_cis) <- q_mam * (ca_cis - c_ext_mam_cis) + ps_mammary_cis * (cout_mam_cis - c_ext_mam_cis)
    d/dt(int_brain_cis)   <- ps_brain_cis * (c_ext_brain_cis - cout_brain_cis)
    d/dt(ext_brain_cis)   <- q_brain * (ca_cis - c_ext_brain_cis) + ps_brain_cis * (cout_brain_cis - c_ext_brain_cis)
    d/dt(int_sp_cis)      <- ps_sp_cis * (c_ext_sp_cis - cout_sp_cis)
    d/dt(ext_sp_cis)      <- q_sp * (ca_cis - c_ext_sp_cis) + ps_sp_cis * (cout_sp_cis - c_ext_sp_cis)

    cv_cis <- (q_liv_out * cout_liv_cis + q_musc * c_ext_musc_cis +
               q_kid * c_ext_kid_cis + q_fat * c_ext_fat_cis +
               q_mam * c_ext_mam_cis + q_brain * c_ext_brain_cis +
               q_sp * c_ext_sp_cis + q_rp * cout_rp_cis +
               q_pla * cout_pla_cis) / qc
    d/dt(blood_cis) <- qc * (cv_cis - ca_cis) - r_met_blood_cis

    # Fetal ODEs -- cis-permethrin (negligible fetal metabolism)
    d/dt(liver_fet_cis)     <- q_liv_f * (ca_f_cis - cout_liv_f_cis)
    d/dt(rb_fet_cis)        <- q_rb_f * (ca_f_cis - cout_rb_f_cis)
    d/dt(int_brain_fet_cis) <- ps_brain_f * (c_ext_brain_f_cis - cout_brain_f_cis)
    d/dt(ext_brain_fet_cis) <- q_brain_f * (ca_f_cis - c_ext_brain_f_cis) +
                               ps_brain_f * (cout_brain_f_cis - c_ext_brain_f_cis)
    cv_f_cis <- (q_brain_f * c_ext_brain_f_cis + q_liv_f * cout_liv_f_cis +
                 q_rb_f * cout_rb_f_cis) / qc_f
    d/dt(blood_fet_cis) <- qc_f * (cv_f_cis - ca_f_cis) + r_to_fet_cis - r_to_pla_cis

    # Elimination integrators -- cis-permethrin
    d/dt(feces_cis) <- r_fec_cis
    d/dt(metab_cis) <- r_met_gi_cis + r_met_blood_cis + r_met_liv_cis

    # =====================================================================
    # 6. trans-Permethrin concentrations (ug/L) and ODEs (Supplement 1 MCSim)
    # =====================================================================
    c_ext_kid_trans   <- ext_kidney_trans / v_ext_kid
    c_ext_fat_trans   <- ext_fat_trans / v_ext_fat
    c_ext_mam_trans   <- ext_mammary_trans / v_ext_mam
    c_ext_brain_trans <- ext_brain_trans / v_ext_brain
    c_ext_sp_trans    <- ext_sp_trans / v_ext_sp
    c_ext_musc_trans  <- ext_muscle_trans / v_ext_musc

    c_int_kid_trans   <- int_kidney_trans / v_int_kid
    c_int_fat_trans   <- int_fat_trans / v_int_fat
    c_int_mam_trans   <- int_mammary_trans / v_int_mam
    c_int_brain_trans <- int_brain_trans / v_int_brain
    c_int_sp_trans    <- int_sp_trans / v_int_sp
    c_int_musc_trans  <- int_muscle_trans / v_int_musc

    cout_gi_trans     <- gut_trans / (v_gi * kp_gi_trans)
    cout_liv_trans    <- liver_trans / (v_liv * kp_liver_trans)
    cout_rp_trans     <- rp_trans / (v_rp * kp_rp_trans)
    cout_pla_trans    <- placenta_trans / (v_pla * kp_placenta_trans)
    cout_kid_trans    <- c_int_kid_trans / kp_kidney_trans
    cout_fat_trans    <- c_int_fat_trans / kp_fat_trans
    cout_mam_trans    <- c_int_mam_trans / kp_mammary_trans
    cout_brain_trans  <- c_int_brain_trans / kp_brain_trans
    cout_sp_trans     <- c_int_sp_trans / kp_sp_trans
    cout_musc_trans   <- c_int_musc_trans / kp_muscle_trans
    ca_trans          <- blood_trans / v_blood

    c_ext_brain_f_trans <- ext_brain_fet_trans / v_ext_brain_f
    c_int_brain_f_trans <- int_brain_fet_trans / v_int_brain_f
    cout_brain_f_trans  <- c_int_brain_f_trans / kp_brain_fet
    cout_liv_f_trans    <- liver_fet_trans / (v_liv_f * kp_liver_fet)
    # Authoritative MCSim code line: `Cout_TransPerm_RB_F = A_TransPerm_RB_F / PC_RB_F;`
    cout_rb_f_trans     <- rb_fet_trans / kp_rest_fet
    ca_f_trans          <- blood_fet_trans / v_blood_f

    r_abs_trans       <- ka_trans * gut_lumen_trans
    r_fec_trans       <- kfec_trans * gut_lumen_trans
    r_met_gi_trans    <- cl_gi_trans * cout_gi_trans
    r_met_blood_trans <- cl_blood_trans * ca_trans
    r_met_liv_trans   <- cl_liver_trans * cout_liv_trans
    r_to_fet_trans    <- ktrans1 * cout_pla_trans
    r_to_pla_trans    <- ktrans2 * ca_f_trans

    d/dt(stomach_trans)     <- -kst_trans * stomach_trans
    d/dt(gut_lumen_trans)   <- kst_trans * stomach_trans - r_abs_trans - r_fec_trans
    d/dt(gut_trans)         <- q_gi * (ca_trans - cout_gi_trans) + r_abs_trans - r_met_gi_trans
    d/dt(liver_trans)       <- q_liv * ca_trans + q_gi * cout_gi_trans - q_liv_out * cout_liv_trans - r_met_liv_trans
    d/dt(rp_trans)          <- q_rp * (ca_trans - cout_rp_trans)
    d/dt(placenta_trans)    <- q_pla * (ca_trans - cout_pla_trans) - r_to_fet_trans + r_to_pla_trans

    d/dt(int_kidney_trans)  <- ps_kid_val * (c_ext_kid_trans - cout_kid_trans)
    d/dt(ext_kidney_trans)  <- q_kid * (ca_trans - c_ext_kid_trans) + ps_kid_val * (cout_kid_trans - c_ext_kid_trans)
    d/dt(int_muscle_trans)  <- ps_muscle_trans * (c_ext_musc_trans - cout_musc_trans)
    d/dt(ext_muscle_trans)  <- q_musc * (ca_trans - c_ext_musc_trans) + ps_muscle_trans * (cout_musc_trans - c_ext_musc_trans)
    d/dt(int_fat_trans)     <- ps_fat_trans * (c_ext_fat_trans - cout_fat_trans)
    d/dt(ext_fat_trans)     <- q_fat * (ca_trans - c_ext_fat_trans) + ps_fat_trans * (cout_fat_trans - c_ext_fat_trans)
    d/dt(int_mammary_trans) <- ps_mammary_trans * (c_ext_mam_trans - cout_mam_trans)
    d/dt(ext_mammary_trans) <- q_mam * (ca_trans - c_ext_mam_trans) + ps_mammary_trans * (cout_mam_trans - c_ext_mam_trans)
    d/dt(int_brain_trans)   <- ps_brain_trans * (c_ext_brain_trans - cout_brain_trans)
    d/dt(ext_brain_trans)   <- q_brain * (ca_trans - c_ext_brain_trans) + ps_brain_trans * (cout_brain_trans - c_ext_brain_trans)
    d/dt(int_sp_trans)      <- ps_sp_trans * (c_ext_sp_trans - cout_sp_trans)
    d/dt(ext_sp_trans)      <- q_sp * (ca_trans - c_ext_sp_trans) + ps_sp_trans * (cout_sp_trans - c_ext_sp_trans)

    cv_trans <- (q_liv_out * cout_liv_trans + q_musc * c_ext_musc_trans +
                 q_kid * c_ext_kid_trans + q_fat * c_ext_fat_trans +
                 q_mam * c_ext_mam_trans + q_brain * c_ext_brain_trans +
                 q_sp * c_ext_sp_trans + q_rp * cout_rp_trans +
                 q_pla * cout_pla_trans) / qc
    d/dt(blood_trans) <- qc * (cv_trans - ca_trans) - r_met_blood_trans

    # Fetal ODEs -- trans-permethrin (negligible fetal metabolism)
    d/dt(liver_fet_trans)     <- q_liv_f * (ca_f_trans - cout_liv_f_trans)
    d/dt(rb_fet_trans)        <- q_rb_f * (ca_f_trans - cout_rb_f_trans)
    d/dt(int_brain_fet_trans) <- ps_brain_f * (c_ext_brain_f_trans - cout_brain_f_trans)
    d/dt(ext_brain_fet_trans) <- q_brain_f * (ca_f_trans - c_ext_brain_f_trans) +
                                 ps_brain_f * (cout_brain_f_trans - c_ext_brain_f_trans)
    cv_f_trans <- (q_brain_f * c_ext_brain_f_trans + q_liv_f * cout_liv_f_trans +
                   q_rb_f * cout_rb_f_trans) / qc_f
    d/dt(blood_fet_trans) <- qc_f * (cv_f_trans - ca_f_trans) + r_to_fet_trans - r_to_pla_trans

    # Elimination integrators -- trans-permethrin
    d/dt(feces_trans) <- r_fec_trans
    d/dt(metab_trans) <- r_met_gi_trans + r_met_blood_trans + r_met_liv_trans

    # =====================================================================
    # 7. Output concentrations (ug/L; divide by 1000 for ug/mL or ug/g)
    # =====================================================================
    Cc               <- ca_cis
    Cliver_cis       <- liver_cis / v_liv
    Cbrain_cis       <- (int_brain_cis + ext_brain_cis) / v_brain
    Ckidney_cis      <- (int_kidney_cis + ext_kidney_cis) / v_kid
    Cfat_cis         <- (int_fat_cis + ext_fat_cis) / v_fat
    Cmammary_cis     <- (int_mammary_cis + ext_mammary_cis) / v_mam
    Cplacenta_cis    <- placenta_cis / v_pla
    Cblood_fet_cis   <- ca_f_cis
    Cliver_fet_cis   <- liver_fet_cis / v_liv_f
    Cbrain_fet_cis   <- (int_brain_fet_cis + ext_brain_fet_cis) / v_brain_f

    Cblood_trans     <- ca_trans
    Cliver_trans     <- liver_trans / v_liv
    Cbrain_trans     <- (int_brain_trans + ext_brain_trans) / v_brain
    Ckidney_trans    <- (int_kidney_trans + ext_kidney_trans) / v_kid
    Cfat_trans       <- (int_fat_trans + ext_fat_trans) / v_fat
    Cmammary_trans   <- (int_mammary_trans + ext_mammary_trans) / v_mam
    Cplacenta_trans  <- placenta_trans / v_pla
    Cblood_fet_trans <- ca_f_trans
    Cliver_fet_trans <- liver_fet_trans / v_liv_f
    Cbrain_fet_trans <- (int_brain_fet_trans + ext_brain_fet_trans) / v_brain_f

    Cc ~ prop(propSd)
  })
}
