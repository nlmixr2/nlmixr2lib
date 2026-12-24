Zhou_2015_cefquinome_m21_biofilm_tmic <- function() {
  description <- paste(
    "Preclinical (mouse, female ICR; subcutaneous catheter-associated",
    "Staphylococcus aureus biofilm infection). Inhibitory sigmoid Emax",
    "PK/PD-index model of Zhou 2015 for cefquinome against MRSA M21, S.",
    "aureus biofilm on the subcutaneous catheter segment (recovered by",
    "sonication), driven by the time the plasma cefquinome concentration",
    "exceeds the MIC (T > MIC) during 24 h of once- or twice-daily",
    "intramuscular treatment. E = E0 + Emax * Ce^N / (EC50^N + Ce^N) (Zhou",
    "2015 Methods, 'PK/PD Modeling and Data Analysis'), where E is the",
    "change in log10 CFU over the 24 h of treatment (positive = net",
    "growth), E0 the change in untreated mice and Emax the (negative)",
    "maximal drug effect added to it. Values from Zhou 2015 Supplementary",
    "Table 1, MRSA - M21 block, row 'Biofilm (T > MIC)': E0 = 2.06, Emax =",
    "-4.07 log10 CFU, EC50 = 16.3 h. The Hill coefficient N is NOT printed",
    "for this fit; N = 4.48 was back-solved by the maintainers from the",
    "three exposure targets printed in the same row (stasis 16.4 h,",
    "0.5-log10 drop 18.3 h, 1-log10 drop 20.9 h) by least squares on the",
    "effect scale (see the vignette). The index is supplied as the",
    "covariate FTMIC_CEFQ on the percent-of-24-h scale (0-100) and",
    "converted to hours (x 24 / 100) inside the model, because the paper's",
    "EC50 is in hours of a 24 h treatment period. MIC = 0.5 ug/mL (Table",
    "1; the same for all four isolates). log_cfu adds the change to a",
    "starting burden of log10(5 x 10^5) = 5.70 (Methods: about 5 x 10^5",
    "CFU per infected catheter). No between-animal variability or residual",
    "error was reported, so the model is typical-value only and addSd is",
    "fixed at 0. Sibling models from the same paper:",
    "Zhou_2015_cefquinome_mouse_pk (plasma PK),",
    "Zhou_2015_cefquinome_biofilm_aucmbic (pooled AUC24h/MBIC fit) and the",
    "eleven other per-isolate fits named",
    "Zhou_2015_cefquinome_<isolate>_<planktonic|biofilm>_<tmic|tmbic>",
    "(isolates m4, m21, s45, f27)."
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
    dosing = "none (exposure enters as the FTMIC_CEFQ covariate, percent of 24 h)",
    concentration = "log10 CFU per catheter, printed as log10 CFU/mL in the tables (log_cfu, dlog10cfu)"
  )

  depends <- c("FTMIC_CEFQ")

  covariateData <- list(
    FTMIC_CEFQ = list(
      description = "Percentage of the 24 h treatment period during which the plasma cefquinome concentration exceeds the MIC of the challenge isolate (%T > MIC)",
      units = "percent",
      type = "continuous",
      reference_category = NULL,
      notes = "Percent of the 24 h treatment period during which plasma cefquinome exceeds the MIC (0.5 ug/mL), one value per regimen. Zhou 2015 reports the index in hours (Table 3, Table 4 'T > MIC', Table 5 and Figure 3A, 0-24 h); multiply hours by 100 / 24 to supply it here. The paper tabulates single-dose values of 1.2-11.5 h for 2-256 mg/kg; a twice-daily regimen accumulates both doses (Figure 3A reaches about 23 h for 256 mg/kg every 12 h). Methods describe the index as free-drug based (protein binding 7.4 percent). Set to 0 for untreated controls so the effect reduces to e0.",
      source_name = "T > MIC (Zhou 2015 Tables 3-5, Figure 3A; in hours)"
    )
  )

  population <- list(
    species = "mouse (ICR, female)",
    n_subjects = NA_integer_,
    n_studies = 1L,
    age_range = "6 weeks",
    weight_range = "24-27 g",
    sex_female_pct = 100,
    organism = "methicillin-resistant S. aureus M21 (mecA positive; veterinary endocarditis isolate; oxacillin MIC 16 ug/mL). Cefquinome MIC 0.5, MBIC 16, BBC 32, MBEC 64 and BPC 1 ug/mL (Zhou 2015 Table 1).",
    disease_state = "Experimental catheter-associated biofilm infection: 1 cm segments of 14-gauge Teflon catheter pre-colonised in vitro (about 5 x 10^5 CFU per catheter) and implanted subcutaneously on each flank; treatment started 24 h after implantation.",
    dose_range = "PD: total intramuscular doses of 2-512 mg/kg/day given once or twice daily for 24 h; mice sacrificed 24 h after the start of therapy. PK: single intramuscular doses of 2-256 mg/kg (Zhou_2015_cefquinome_mouse_pk).",
    regions = "China (South China Agricultural University, Guangzhou)",
    notes = "Each PD regimen used four catheter segments from two mice (Supplementary Figure 2 caption). Inhibitory sigmoid Emax fitted in WinNonlin 6.1. The paper reports R^2 values for each index in Figure 3 and the main text (T > MIC planktonic 96.2 percent, T > MIC biofilm 91.9 percent, T > MBIC biofilm 94.7 percent, for MRSA M4)."
  )

  ini({
    # Zhou 2015 Supplementary Table 1, MRSA - M21 block, row 'Biofilm (T > MIC)'. Printed form E = E0 + Emax * Ce^N / (EC50^N + Ce^N):
    # E0 is the untreated 24 h change and Emax the additional (negative)
    # maximal drug effect, so the effect runs from e0 to e0 + emax. Both
    # are signed log10 changes and stay on the natural scale.
    e0 <- 2.06
    label("Change in biofilm count over 24 h in untreated mice (log10 CFU)") # Supplementary Table 1, MRSA - M21 block, row 'Biofilm (T > MIC)', 'E0 (log10 CFU/mL)' = 2.06
    emax <- -4.07
    label("Maximal additional change in biofilm count at saturating T > MIC; negative = kill (log10 CFU)") # Supplementary Table 1, MRSA - M21 block, row 'Biofilm (T > MIC)', 'Emax (log10 CFU/mL)' = -4.07
    lec50 <- log(16.3)
    label("T > MIC during the 24 h treatment period producing half the maximal effect EC50 (h)") # Supplementary Table 1, MRSA - M21 block, row 'Biofilm (T > MIC)', 'EC50 (h)' = 16.3
    lhill <- log(4.48)
    label("Hill coefficient N of the T > MIC effect curve (unitless)") # not printed; back-solved from Supplementary Table 1 targets 'Static' 16.4 h, '0.5-log10 drop' 18.3 h, '1.0-log10 drop' 20.9 h (least squares on E; vignette)

    # Starting burden, a design input.
    log10_cfu0 <- fixed(5.70)
    label("Burden at the start of treatment (log10 CFU)") # Methods: infected catheter contained ~5 x 10^5 CFU/catheter; log10(5e5) = 5.70

    addSd <- fixed(0)
    label("Additive residual SD on log_cfu (log10 CFU)") # not reported (R^2 only)
  })

  model({
    ec50 <- exp(lec50)
    hill <- exp(lhill)

    # Index in hours of the 24 h treatment period (FTMIC_CEFQ is in percent).
    ce <- FTMIC_CEFQ * 24 / 100

    # Signed change in log10 CFU over the 24 h of treatment.
    dlog10cfu <- e0 + emax * ce^hill / (ce^hill + ec50^hill)
    log_cfu <- log10_cfu0 + dlog10cfu
    log_cfu ~ add(addSd)
  })
}
