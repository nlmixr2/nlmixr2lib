Yu_2017_cefquinome_mouse_aucmic <- function() {
  description <- paste(
    "Preclinical (mouse, lactating female CD-1; Escherichia coli",
    "environmental mastitis). Cefquinome mammary-gland tissue PK/PD model",
    "of Yu 2017 driven by AUC0-24/MIC. A one-compartment model with bolus",
    "input describes cefquinome in mammary gland tissue after",
    "intramammary infusion (Yu 2017 Methods 'Pharmacokinetics' and",
    "Results 'PK, PK/PD integration, and modeling analysis'); kel and V/F",
    "are the single parameter set the authors used to simulate multiple",
    "dosing (Table 2, Figure 6), back-solved from the 54 trough",
    "concentrations of Table 2, which they reproduce to 0.07 percent. The",
    "gland-tissue AUC over the first 24 h of treatment (auc_0_24) divided",
    "by the MIC gives the PK/PD index, and the inhibitory sigmoid Emax",
    "model of Yu 2017 equation 2 gives the change in gland E. coli count",
    "over those 24 h (dlog10cfu, log10 CFU per gland, positive = net",
    "growth). log_cfu adds that change to the pre-treatment burden of 7.3",
    "log10 CFU per gland (Figure 3). Both PD outputs are the paper's 24 h",
    "endpoint and are meant to be read at t = 24 h after the first dose.",
    "The paper's own parameter names are inverted relative to the usual",
    "convention (its 'Emax' is the drug-free growth, its 'E0' the maximal",
    "kill); this file maps them onto the canonical e0 = +3.68 and emax =",
    "-8.73 log10 CFU per gland without changing any value. The Hill",
    "coefficient is not printed and was read back from the fitted curve",
    "drawn in Figure 7. Doses are per gland in ug (each of the two",
    "fourth abdominal glands receives the stated dose). MIC 0.25 ug/mL",
    "(E. coli strain 8, a bovine clinical mastitis isolate). No",
    "between-animal variability or residual error was reported, so the",
    "model is typical-value only and addSd is held at 0."
  )
  reference <- paste(
    "Yu Y, Fang JT, Sun J, Zheng M, Zhang Q, He JS, Liao XP, Liu YH. (2017).",
    "Efficacy of Cefquinome against Escherichia coli Environmental",
    "Mastitis Assessed by Pharmacokinetic and Pharmacodynamic Integration",
    "in Lactating Mouse Model. Front Microbiol 8:1445.",
    "doi:10.3389/fmicb.2017.01445.",
    sep = " "
  )
  vignette <- "Yu_2017_cefquinome"
  units <- list(
    time = "h",
    dosing = "ug (cefquinome per mammary gland)",
    concentration = "ug/mL (mammary gland tissue cefquinome, Cc); log10 CFU per gland (log_cfu, dlog10cfu)"
  )

  paper_specific_compartments <- c("auc_0_24")

  compartmentData <- list(
    central = list(analyte = "cefquinome", units = "ug", specimen = "tissue", verified = TRUE),
    auc_0_24 = list(analyte = "cefquinome", units = "ug*h/mL", specimen = "tissue", verified = TRUE)
  )

  population <- list(
    species = "mouse (CD-1, lactating female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    weight_range = "35-45 g",
    sex_female_pct = 100,
    organism = paste(
      "Escherichia coli strain 8, isolated from the milk of a cow with",
      "clinical mastitis; phylogenetic group B1, blaTEM positive (blaCTX",
      "and blaSHV negative); cefquinome MIC 0.25 ug/mL by CLSI methods"
    ),
    disease_state = paste(
      "Mouse model of E. coli mastitis: lactating CD-1 mice 10-12 days",
      "post partum, offspring removed 1-2 h before infusing 100 uL of a",
      "5,000 CFU/mL culture (about 500 CFU) into each fourth abdominal",
      "gland through the teat canal; treatment started 9 h later at about",
      "7 log10 CFU per gland. PK was measured in healthy lactating mice;",
      "mammary gland tissue was homogenised for both drug and bacterial",
      "counts."
    ),
    dose_range = paste(
      "PK: single intramammary doses of 12.5, 50, 200 and 800 ug per gland",
      "into both fourth abdominal glands (144 mice, 3 per time point). PD:",
      "daily doses of 25-400 ug per gland once daily or split into two",
      "doses 12 h apart, for 3 days (12 mice per regimen; 4 mice, 8",
      "glands, per sampling time)"
    ),
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = paste(
      "PK fitted per dose group in WinNonlin 5.2.1 (one-compartment,",
      "IV-bolus-type input into the gland; Table 1). Multiple-dose",
      "concentrations were simulated by the authors from the single-dose",
      "PK (equation 1; Table 2, Figure 6) and the AUC0-24/MIC of each",
      "regimen tabulated (Table 3). The sigmoid Emax fit of the 24 h change",
      "against AUC0-24/MIC had a correlation of 0.9889 (Figure 7). The",
      "authors proposed AUC0-24/MIC = 13492.40 h (200 ug per gland once",
      "daily) as the efficacy target."
    )
  )

  ini({
    # -----------------------------------------------------------------
    # Mammary gland tissue PK: one compartment, bolus input
    # -----------------------------------------------------------------
    # Table 1 reports one fit per dose group (T1/2Kel 11.56-13.00 h, C0
    # 11.69-587.20 ug/mL). The multiple-dose simulation of Table 2 and
    # Figure 6 uses one parameter set that is not any single group's; it
    # is recovered exactly from Table 2's 54 trough concentrations (see the
    # vignette) and packaged here.
    lkel <- log(0.0530)
    label("Elimination rate constant from mammary gland tissue kel (1/h)") # back-solved: Table 2 day-2/day-1 trough ratio 1 + exp(-24*kel) = 1.2802 (once daily) and 1 + exp(-12*kel) = 1.5294 (twice daily) -> kel = 0.0530 (T1/2 13.08 h); joint fit to all 54 Table 2 cells
    lvc <- log(0.9738)
    label("Apparent volume of mammary gland tissue V/F, per gland (mL)") # back-solved: Table 2 first trough 7.19 ug/g after 25 ug once daily = (F/V) * 25 * exp(-24*kel) -> F/V = 1.0269 /mL; joint fit to all 54 Table 2 cells gives V/F = 0.9738 mL

    # Isolate MIC, a measured input to the index.
    mic <- fixed(0.25)
    label("Cefquinome MIC of E. coli strain 8 (ug/mL)") # Results 'Phylogenetic Typing and MIC Determinations': MIC of cefquinome was 0.25 ug/mL

    # -----------------------------------------------------------------
    # Inhibitory sigmoid Emax on AUC0-24/MIC (equation 2, Figure 7)
    # -----------------------------------------------------------------
    # Printed form: E = Emax - (Emax - E0) * Ce^N / (EC50^N + Ce^N), with
    # the paper's Emax the 24 h change in drug-free glands (+3.68) and its
    # E0 the change at maximal drug effect (-8.73). Canonical roles:
    #   e0   <- paper 'Emax' (effect at zero exposure)
    #   emax <- paper 'E0'   (maximal drug effect)
    # Both are signed log10 changes and stay on the natural scale.
    e0 <- 3.68
    label("Change in gland E. coli count over 24 h without drug; per gland (log10 CFU)") # Results 'PK, PK/PD integration, and modeling analysis': Emax = 3.68 +/- 0.62
    emax <- -8.73
    label("Change in gland E. coli count over 24 h at maximal drug effect; per gland (log10 CFU)") # Results 'PK, PK/PD integration, and modeling analysis': E0 = -8.73 +/- 1.30
    lec50 <- log(9343.80)
    label("AUC0-24/MIC producing half the maximal effect EC50 (h)") # Results 'PK, PK/PD integration, and modeling analysis': EC50 = 9343.80 +/- 2024.65
    hill <- 1.25
    label("Hill coefficient N of the AUC0-24/MIC effect curve (unitless)") # not printed; read back from the fitted curve drawn in Figure 7 with the printed Emax, E0 and EC50 held: N = 1.246, RMSE 0.011 log10 CFU over 391 traced points

    # Pre-treatment burden, a design input.
    log10_cfu0 <- fixed(7.3)
    label("Gland E. coli burden at the start of treatment; per gland (log10 CFU)") # Figure 3A/3B, common t = 0 point read at 7.3 log10 CFU/gland; Results 'Therapeutic Effectiveness': initial density 'was 7-log-unit per gland approximately'

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu; per gland (log10 CFU)") # not reported (correlation only, Figure 7)
  })

  model({
    kel <- exp(lkel)
    vc <- exp(lvc)
    ec50 <- exp(lec50)

    d/dt(central) <- -kel * central
    # Mammary gland tissue cefquinome (ug/mL of homogenate).
    Cc <- central / vc

    # Gland-tissue AUC over the first 24 h after the first dose; constant
    # after 24 h, so the index holds its 24 h value from then on.
    d/dt(auc_0_24) <- Cc * (t < 24)
    aucmic <- auc_0_24 / mic

    # Signed change in log10 CFU per gland over the 24 h of treatment:
    # e0 at zero exposure, approaching emax at high exposure.
    dlog10cfu <- e0 - (e0 - emax) * aucmic^hill / (aucmic^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
