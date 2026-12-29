Zhou_2015_cefquinome_biofilm_aucmbic <- function() {
  description <- paste(
    "Preclinical (mouse, female ICR; subcutaneous catheter-associated",
    "Staphylococcus aureus biofilm infection). Inhibitory sigmoid Emax",
    "PK/PD-index model of Zhou 2015 for cefquinome against S. aureus",
    "biofilm on the subcutaneous catheter segment, driven by AUC0-24h/MBIC",
    "and fitted to the pooled data of all four isolates (MRSA M4 and M21,",
    "MSSA S45 and F27; Table 6 and Supplementary Figure 2). This is the",
    "index the paper recommends for computing anti-biofilm dosing",
    "regimens. E = E0 + Emax * Ce^N / (EC50^N + Ce^N) (Methods, 'PK/PD",
    "Modeling and Data Analysis'), where E is the change in biofilm log10",
    "CFU over 24 h of once- or twice-daily intramuscular treatment",
    "(positive = net growth), E0 the change in untreated mice and Emax the",
    "(negative) maximal drug effect added to it. Values from Table 6 (mean",
    "of the per-isolate fits): E0 = 1.95, Emax = -3.31 log10 CFU, EC50 =",
    "20.3 h, N = 3.92. The fitted curve reaches stasis at an index of 22.3",
    "h and a 1-log10 kill at 34.7 h, against the Table 6 means of 22.8 and",
    "35.6 h, which average the per-isolate targets rather than evaluate",
    "the mean curve. The index is supplied as the already-formed ratio",
    "AUCMBIC_CEFQ (h); MBIC = 16 ug/mL for all four isolates (Table 1).",
    "log_cfu adds the change to a starting burden of log10(5 x 10^5) =",
    "5.70 (Methods: about 5 x 10^5 CFU per infected catheter). Table 6",
    "reports SDs of the per-isolate estimates, not between-animal",
    "variability, and no residual error was reported, so the model is",
    "typical-value only and addSd is fixed at 0. Sibling models:",
    "Zhou_2015_cefquinome_mouse_pk and the twelve per-isolate T > MIC /",
    "T > MBIC fits Zhou_2015_cefquinome_<isolate>_<cell>_<index>."
  )
  reference <- paste(
    "Zhou YF, Shi W, Yu Y, Tao MT, Xiong YQ, Sun J, Liu YH. (2015).",
    "Pharmacokinetic/pharmacodynamic correlation of cefquinome against",
    "experimental catheter-associated biofilm infection due to",
    "Staphylococcus aureus. Frontiers in Microbiology 6:1513.",
    "doi:10.3389/fmicb.2015.01513. PMCID: PMC4703793.",
    sep = " "
  )
  vignette <- "Zhou_2015_cefquinome"
  units <- list(
    time = "h",
    dosing = "none (exposure enters as the AUCMBIC_CEFQ covariate, h)",
    concentration = "log10 CFU per catheter, printed as log10 CFU/mL in the tables (log_cfu, dlog10cfu)"
  )

  depends <- c("AUCMBIC_CEFQ")

  covariateData <- list(
    AUCMBIC_CEFQ = list(
      description = "Cefquinome plasma AUC over the 24 h treatment period divided by the minimal biofilm inhibitory concentration (MBIC) of the challenge isolate (AUC24h/MBIC)",
      units = "h",
      type = "continuous",
      reference_category = NULL,
      notes = "One value per regimen, as an already-formed ratio. MBIC = 16 ug/mL for all four isolates (Zhou 2015 Table 1). Zhou 2015 Table 4 tabulates single-dose values of 0.11-20.7 h for 2-256 mg/kg (computed from the total-drug AUC of Table 2, e.g. 331.1 / 16 = 20.7); a twice-daily regimen doubles the per-dose value, which is why Supplementary Figure 2 extends to about 41 h (256 mg/kg every 12 h). Set to 0 for untreated controls so the effect reduces to e0.",
      source_name = "AUC24h/MBIC (Zhou 2015 Table 4 'AUC/MBIC', Table 6, Figure 3F, Supplementary Figure 2)"
    )
  )

  population <- list(
    species = "mouse (ICR, female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "24-27 g",
    sex_female_pct = 100,
    organism = "Four S. aureus isolates pooled: MRSA M4 and M21 and MSSA S45 (veterinary endocarditis isolates) and MSSA F27 (non-clinical). Cefquinome MIC 0.5 and MBIC 16 ug/mL for all four (Zhou 2015 Table 1).",
    disease_state = "Experimental catheter-associated biofilm infection: 1 cm segments of 14-gauge Teflon catheter pre-colonised in vitro (about 5 x 10^5 CFU per catheter) and implanted subcutaneously on each flank; treatment started 24 h after implantation.",
    dose_range = "Total intramuscular doses of 2-512 mg/kg/day given once or twice daily for 24 h; mice sacrificed 24 h after the start of therapy",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Each point of Supplementary Figure 2 is the mean of four catheter segments from two mice. R^2 = 93.1 percent. Table 6 SDs of the per-isolate estimates: Emax 0.17, E0 0.09, EC50 0.15, N 0.79, stasis target 1.46, 1-log10 target 5.74."
  )

  ini({
    # Zhou 2015 Table 6 (all isolates pooled). Printed form
    # E = E0 + Emax * Ce^N / (EC50^N + Ce^N). Both e0 and emax are signed
    # log10 changes and stay on the natural scale.
    e0 <- 1.95
    label("Change in biofilm count over 24 h in untreated mice (log10 CFU)") # Table 6 'E0 (log10 CFU/mL)' = 1.95 +/- 0.09
    emax <- -3.31
    label("Maximal additional change in biofilm count at saturating AUC24h/MBIC; negative = kill (log10 CFU)") # Table 6 'Emax (log10 CFU/mL)' = -3.31 +/- 0.17
    lec50 <- log(20.3)
    label("AUC24h/MBIC producing half the maximal effect EC50 (h)") # Table 6 'EC50 (h)' = 20.3 +/- 0.15
    lhill <- log(3.92)
    label("Hill coefficient N of the AUC24h/MBIC effect curve (unitless)") # Table 6 'Slope (N)' = 3.92 +/- 0.79

    # Starting burden, a design input.
    log10_cfu0 <- fixed(5.70)
    label("Burden at the start of treatment (log10 CFU)") # Methods: infected catheter contained ~5 x 10^5 CFU/catheter; log10(5e5) = 5.70

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu (log10 CFU)") # not reported (R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    ce <- AUCMBIC_CEFQ

    # Signed change in biofilm log10 CFU over the 24 h of treatment.
    dlog10cfu <- e0 + emax * ce^hill / (ce^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
