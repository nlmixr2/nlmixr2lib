SanchoAraiz_2021_e7peptide_polyic_antipd1_mouse_qsp <- function() {
  description <- paste(
    "Preclinical (mouse, female C57BL/6J with subcutaneous TC-1/A9 cold tumor).",
    "QSP. Semi-mechanistic K-PD immuno-oncology model of a three-agent",
    "combination cocktail -- HPV E7 long-peptide antigen (Ag), TLR-3 agonist",
    "polyinosinic-polycytidylic acid (Poly(I:C), PIC), and anti-PD-1 monoclonal",
    "antibody (clone RMP1-14) -- in non-inflamed (cold) tumors. Unperturbed",
    "tumor volume grows exponentially; Ag enters a K-PD compartment feeding",
    "antigen-presenting cells (APC) that activate cytolytic CD8+ T cells",
    "driving second-order tumor cell kill; PIC (1-transit K-PD) inhibits APC",
    "and CD8+ T-cell turnover to sustain expansion; and anti-PD-1 (2-transit",
    "K-PD) inhibits constant tumor resistance to reduce CD8+ T-cell exhaustion",
    "and enhance killing efficiency."
  )
  reference <- paste(
    "Sancho-Araiz A, Zalba S, Garrido MJ, Berraondo P, Topp B, de Alwis D,",
    "Parra-Guillen ZP, Mangas-Sanjuan V, Troconiz IF. Semi-Mechanistic Model",
    "for the Antitumor Response of a Combination Cocktail of Immuno-Modulators",
    "in Non-Inflamed (Cold) Tumors. Cancers (Basel). 2021;13(20):5049.",
    "doi:10.3390/cancers13205049. PMID 34680196; PMCID PMC8534053."
  )
  vignette <- "SanchoAraiz_2021_e7peptide_polyic_antipd1_mouse_qsp"

  # Paper-mechanistic K-PD treatment/transit cascades and immune-cell pools
  # (Equations 3, 4, 7, 8, and Figure 2); tumor_size is a registered canonical.
  paper_specific_compartments <- c(
    "trt_ag",
    "apc",
    "trt_pic",
    "tr_pic",
    "trt_apd1",
    "tr1_apd1",
    "tr2_apd1",
    "cd8_act"
  )

  paper_specific_parameters <- c("lk_antigen_presentation", "lk_pic", "lk_apd1", "resistance")

  units <- list(
    time = "day",
    dosing = "au (unit bolus amt = 1 per administration into trt_ag, trt_pic, or trt_apd1)",
    concentration = "mm^3 (tumor volume; K-PD model with no measured drug PK)"
  )
  dosing <- c("trt_ag", "trt_pic", "trt_apd1")

  compartmentData <- list(
    trt_ag = list(
      analyte = "E7 long-peptide antigen (Ag)",
      units = "au",
      specimen = "administration site",
      verified = TRUE
    ),
    apc = list(
      analyte = "activated antigen-presenting cells (APC / TR_Ag)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    trt_pic = list(
      analyte = "polyinosinic-polycytidylic acid (Poly(I:C), PIC)",
      units = "au",
      specimen = "administration site",
      verified = TRUE
    ),
    tr_pic = list(
      analyte = "Poly(I:C) transit signal (TR_PIC)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    trt_apd1 = list(
      analyte = "anti-PD-1 monoclonal antibody (clone RMP1-14)",
      units = "au",
      specimen = "administration site",
      verified = TRUE
    ),
    tr1_apd1 = list(
      analyte = "anti-PD-1 first transit signal (TR1_aPD1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    tr2_apd1 = list(
      analyte = "anti-PD-1 second transit signal (TR2_aPD1)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    cd8_act = list(
      analyte = "activated CD8+ T cells (CD8_act)",
      units = "au",
      specimen = "not applicable",
      verified = TRUE
    ),
    tumor_size = list(
      analyte = "TC-1/A9 tumor volume (TS)",
      units = "mm^3",
      specimen = "not applicable",
      verified = TRUE
    )
  )

  covariateData <- list()

  population <- list(
    species = "mouse (female immunocompetent C57BL/6J, 5 weeks old; subcutaneous TC-1/A9 cold tumor)",
    n_subjects = 121L,
    n_studies = 1L,
    age_range = "5 weeks at tumor cell inoculation",
    weight_range = NA_character_,
    sex_female_pct = 100,
    disease_state = paste(
      "Subcutaneous TC-1/A9 non-inflamed (cold) tumor (1 x 10^5 cells",
      "expressing HPV E7 protein inoculated on the right flank on day 0;",
      "low MHC-I, very low TILs, low PD-L1). Tumor volume calculated as",
      "Length * Width^2 / 2; LLOQ = 4 mm^3 (~33% BQL, M3 censoring)."
    ),
    dose_range = paste(
      "Eight treatment arms (Table 1): Control (n = 27), Ag monotherapy",
      "(100 ug intratumoral on days 7 and 14; n = 6), PIC monotherapy",
      "(50 ug intratumoral on days 7 and 14; n = 6), anti-PD-1 monotherapy",
      "(200 ug IV bolus on days 7, 10, and 14, with an additional day-17 dose",
      "in one group; n = 12), Ag + PIC (n = 12), Ag + anti-PD-1 (n = 12),",
      "PIC + anti-PD-1 (n = 12; external validation), and triple therapy",
      "Ag + PIC + anti-PD-1 (n = 34; external validation). Each dose enters",
      "its K-PD compartment as a unit bolus (amt = 1 au)."
    ),
    regions = "Preclinical (CIMA / University of Navarra, Pamplona, Spain; Zalba et al. 2021 dataset)",
    notes = paste(
      "Total 1964 tumor-volume observations across 121 mice (Table 1). Model",
      "fitted in Monolix Suite 2019R2 (SAEM) on log-transformed tumor volume",
      "with M3 censoring for observations <= 4 mm^3. Control, monotherapy,",
      "Ag + PIC, and Ag + anti-PD-1 arms informed parameter estimation;",
      "PIC + anti-PD-1 and triple-therapy arms served as external validation.",
      "Animals showing tumor shrinkage were monitored for 3 months for relapse."
    )
  )

  ini({
    # Structural parameters (Table 3; Equations 2-4, 7-9)
    lrbase <- log(19.5)
    label("Initial tumor volume TS0 at cell inoculation (mm^3)") # Table 3 row 'TS0 (mm3)' = 19.5 (RSE 6.88%, 90% bootstrap CI 16.03-22.74)

    lkgrow <- log(0.194)
    label("Exponential unperturbed tumor growth rate constant lambda (1/day)") # Table 3 row 'lambda (day-1)' = 0.194 (RSE 3.32%, 90% CI 0.183-0.209); doubling time 3.6 days

    lk_antigen_presentation <- fixed(log(4.93))
    label("First-order rate constant for Ag kinetics, APC transit, and CD8 activation K_Ag = K_CD8 (1/day)") # Table 3 row 'KAg (day-1)' = 4.93 (NE); calibrated by fine-tuning in Section 3.1

    lkkill_cd8 <- log(1.63)
    label("Second-order tumor cell killing rate constant by activated CD8+ T cells theta_CD8; 1/(au*day) (1/day)") # Table 3 row 'theta_CD8' = 1.63 (RSE 17.2%, 90% CI 1.27-2.27); Table 3 prints 'au x day-1' but Eq. 6/9 require 1/(au*day)

    lk_pic <- log(0.721)
    label("First-order K-PD and transit rate constant for Poly(I:C) K_PIC (1/day)") # Table 3 row 'KPIC (day-1)' = 0.721 (RSE 42.4%, 90% CI 0.347-4.194)

    lslope_inhibition_pic <- log(1200)
    label("Linear inhibitory potency of Poly(I:C) on APC and CD8 turnover theta_PIC; 1/au (unitless)") # Table 3 row 'theta_PIC (au-1)' = 1200 (RSE 4.48%, 90% CI 601.8-1765)

    lk_apd1 <- log(2.3e-3)
    label("First-order K-PD and transit rate constant for anti-PD-1 K_aPD1 (1/day)") # Table 3 row 'KaPD1 (day-1)' = 2.3 x 10^-3 (RSE 79.1%, 90% CI 6.43e-5 to 9.09e-3)

    lslope_inhibition_apd1 <- log(821)
    label("Linear inhibitory potency of anti-PD-1 on tumor resistance theta_aPD1; 1/au (unitless)") # Table 3 row 'theta_aPD1 (au-1)' = 821 (RSE 2.17%, 90% CI 548.2-913.3)

    resistance <- fixed(1)
    label("Constant tumor resistance factor (unitless)") # Section 2.3.7: assumed arbitrary value of 1 for all mice throughout the study

    # Inter-animal variability (Table 3; footnote defines IAV as CV = sqrt(exp(omega^2) - 1),
    # so log-scale variance omega^2 = log(CV^2 + 1))
    etalkgrow ~ log(0.557^2 + 1) # Table 3 row 'lambda' IAV = 0.557 (RSE 15.8%, 90% CI 0.483-0.603); omega^2 = 0.2702
    etalkkill_cd8 ~ log(1.24^2 + 1) # Table 3 row 'theta_CD8' IAV = 1.24 (RSE 43.2%, 90% CI 0.607-1.36); omega^2 = 0.9312
    etalk_pic ~ log(3.17^2 + 1) # Table 3 row 'KPIC' IAV = 3.17 (RSE 67.7%, 90% CI 1.44-953); omega^2 = 2.4023
    etalk_apd1 ~ log(5.16^2 + 1) # Table 3 row 'KaPD1' IAV = 5.16 (RSE 42.5%, 90% CI 1.67-214); omega^2 = 3.3187

    # Residual error: additive on log-transformed tumor volume (Section 2.3, Table 3)
    expSd <- 0.597
    label("Additive residual error SD on log tumor volume; Log(mm^3) (unitless)") # Table 3 row 'Residual error (Log (mm3))' = 0.597 (RSE 4.12%, 90% CI 0.513-0.678)
  })

  model({
    # 1. Individual parameters (exponential IAV; Section 2.3)
    rbase <- exp(lrbase)
    kgrow <- exp(lkgrow + etalkgrow)
    k_antigen_presentation <- exp(lk_antigen_presentation)
    k_cd8 <- k_antigen_presentation # Section 2.3.6: K_CD8 constrained equal to K_Ag for identifiability
    kkill_cd8 <- exp(lkkill_cd8 + etalkkill_cd8)
    k_pic <- exp(lk_pic + etalk_pic)
    slope_inhibition_pic <- exp(lslope_inhibition_pic)
    k_apd1 <- exp(lk_apd1 + etalk_apd1)
    slope_inhibition_apd1 <- exp(lslope_inhibition_apd1)

    # 2. Drug-effect functions (Section 3.1)
    e_pic <- 1 / (1 + slope_inhibition_pic * tr_pic)
    e_apd1 <- 1 + slope_inhibition_apd1 * tr2_apd1
    res_eff <- resistance / e_apd1

    # 3. K-PD treatment and transit compartments (Equations 3, 4, and 7; Section 3.1)
    # Ag: 1 transit compartment (APC); PIC: 1 transit compartment (tr_pic);
    # anti-PD-1: 2 transit compartments (tr1_apd1 -> tr2_apd1; Section 3.1 dAIC = -91.71 vs 1 transit)
    d/dt(trt_ag) <- -k_antigen_presentation * trt_ag
    d/dt(apc) <- k_antigen_presentation * trt_ag - k_antigen_presentation * apc * e_pic
    d/dt(trt_pic) <- -k_pic * trt_pic
    d/dt(tr_pic) <- k_pic * trt_pic - k_pic * tr_pic
    d/dt(trt_apd1) <- -k_apd1 * trt_apd1
    d/dt(tr1_apd1) <- k_apd1 * trt_apd1 - k_apd1 * tr1_apd1
    d/dt(tr2_apd1) <- k_apd1 * tr1_apd1 - k_apd1 * tr2_apd1

    # 4. Activated CD8+ T cells and tumor volume dynamics (Equations 8 and 9)
    d/dt(cd8_act) <- k_cd8 * apc * e_pic - k_cd8 * cd8_act * e_pic * res_eff
    d/dt(tumor_size) <- kgrow * tumor_size - kkill_cd8 * (cd8_act / res_eff) * tumor_size

    # 5. Initial conditions at tumor inoculation (day 0; Sections 2.3.4-2.3.6)
    tumor_size(0) <- rbase

    # 6. Observation and log-additive residual error (Section 2.3)
    tumor_size ~ lnorm(expSd)
  })
}
attr(SanchoAraiz_2021_e7peptide_polyic_antipd1_mouse_qsp, "message") <- paste(
  "K-PD immuno-oncology model: administer each dose as a unit bolus (amt = 1 au)",
  "into trt_ag (Ag, days 7 and 14), trt_pic (Poly(I:C), days 7 and 14), and/or",
  "trt_apd1 (anti-PD-1, days 7, 10, and 14; optional day 17). Observation",
  "tumor_size is tumor volume (mm^3) with log-additive residual error."
)
SanchoAraiz_2021_e7peptide_polyic_antipd1_mouse_qsp
