Baaz_2022_binimetinib_encorafenib_ribociclib_mouse <- function() {
  description <- "Preclinical (mouse, cutaneous melanoma patient-derived xenografts). Baaz 2022 tumor growth inhibition model for binimetinib, encorafenib, ribociclib and the binimetinib + encorafenib and binimetinib + ribociclib combinations in cutaneous melanoma PDXs (Gao 2015 PDX panel). Exponential net tumor growth with additive linear drug-kill terms driven by constant unbound exposure (CMAX_BINIMETINIB_UNBOUND, AUC_ENCORAFENIB_UNBOUND, AUC_RIBOCICLIB_UNBOUND); the encorafenib effect applies to BRAF-mutant PDXs only (TUM_BRAF_MUT) and no interaction term was needed. Log-normal IIV on the net growth rate, the initial tumor volume and the binimetinib potency; proportional residual error (magnitude not reported)."
  reference <- "Baaz M, Cardilin T, Lignet F, Jirstrand M. Optimized scaling of translational factors in oncology: from xenografts to RECIST. Cancer Chemother Pharmacol. 2022;90(3):239-250. doi:10.1007/s00280-022-04458-8"
  vignette <- "Baaz_2022_xenograft_tgi_translation"
  paper_specific_parameters <- c(
    "lkdrug_encorafenib",
    "lkdrug_ribociclib",
    "lkdrug_binimetinib"
  )

  units <- list(
    time = "day",
    dosing = "(none; exposure-driven)",
    concentration = "ug*h/mL (unbound daily AUC); ug/mL for CMAX_BINIMETINIB_UNBOUND",
    tumor = "mm^3"
  )

  compartmentData <- list(
    tumor = list(
      analyte = "cutaneous melanoma PDX tumor volume (proliferating tumor cells, caliper-measured)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    CMAX_BINIMETINIB_UNBOUND = list(
      description = "Unbound binimetinib peak plasma concentration, held constant over the treatment period",
      units = "ug/mL",
      type = "continuous",
      notes = paste(
        "Baaz 2022 Table 1: 0.02 ug/mL for 10 mg/kg twice daily in mouse (total 1.2 x fu 0.015) and for the clinical 45 mg twice-daily regimen (total 0.6 x fu 0.03).",
        "Reference: n/a (set to 0 for records without binimetinib).",
        sep = " "
      ),
      source_name = "Cmax,u (C_Bini)"
    ),
    AUC_ENCORAFENIB_UNBOUND = list(
      description = "Unbound encorafenib daily AUC, held constant over the treatment period",
      units = "ug*h/mL",
      type = "continuous",
      notes = paste(
        "Baaz 2022 Table 1: 0.6 for 20 mg/kg once daily in mouse (total 14 x fu 0.042); 0.92 and 1.15 for the clinical 300 mg and 450 mg once-daily regimens (fu 0.14). Table 1 prints these with units ug/mL, but the Supplementary Information derives them as daily AUCs (ug*h/mL).",
        "Reference: n/a (set to 0 for records without encorafenib).",
        sep = " "
      ),
      source_name = "Cavg,u (C_Enco)"
    ),
    AUC_RIBOCICLIB_UNBOUND = list(
      description = "Unbound ribociclib daily AUC, held constant over the treatment period",
      units = "ug*h/mL",
      type = "continuous",
      notes = paste(
        "Baaz 2022 Table 1: 3.2 for 250 mg/kg once daily in mouse (total 16 x fu 0.2); 1.2 for the clinical 200 mg once-daily regimen (total 4 x fu 0.3). Table 1 prints these with units ug/mL, but the Supplementary Information derives them as daily AUCs (ug*h/mL).",
        "Reference: n/a (set to 0 for records without ribociclib).",
        sep = " "
      ),
      source_name = "Cavg,u (C_Ribo)"
    ),
    TUM_BRAF_MUT = list(
      description = "Tumor (PDX) BRAF mutation indicator",
      units = "(binary)",
      type = "binary",
      reference_category = "0 (BRAF wild type: NRAS-mutant or other)",
      notes = "Results: the encorafenib potency was 0.12 mL/(ug day) in BRAF-mutated CM PDXs, whereas no effect could be estimated for non-BRAF-mutated CM PDXs; the encorafenib kill term is therefore multiplied by TUM_BRAF_MUT. Net growth rate and initial volume did not differ by mutation.",
      source_name = "BRAF-mutant stratum"
    )
  )

  population <- list(
    species = "mouse (cutaneous melanoma patient-derived xenografts)",
    n_subjects = 195,
    n_studies = 1,
    disease_state = "cutaneous melanoma patient-derived xenografts (PDXs); 13 BRAF-mutant and 9 NRAS-mutant PDXs in most treatment groups, 5 BRAF and 5 NRAS in the binimetinib + ribociclib group",
    dose_range = "binimetinib 10 mg/kg twice daily; encorafenib 20 mg/kg once daily; ribociclib 250 mg/kg once daily; binimetinib + encorafenib; binimetinib + ribociclib; vehicle",
    regions = "not applicable (Gao 2015 Novartis PDX encyclopedia data)",
    notes = "Baaz 2022 Supplementary Table S1: vehicle n = 45, binimetinib n = 33, encorafenib n = 33, ribociclib n = 33, binimetinib + encorafenib n = 33, binimetinib + ribociclib n = 18 PDX models (one mouse per PDX per arm, Gao 2015 design); all time series truncated at day 60; outliers removed from the encorafenib group (Results: two outliers in total across the CRC cetuximab and CM encorafenib groups). Fitted jointly (FOCE, Fraunhofer-Chalmers NLME framework) to all CM treatment groups."
  )

  ini({
    # Baaz 2022 Table 2, cutaneous melanoma rows. Log-normal BSV; Table 2
    # 'BSV' column read as CV%: omega^2 = log(1 + CV^2).
    lkgrow <- log(0.06)
    label("Net tumor growth rate constant kng (1/day)") # Table 2 CM: kng = 0.06 1/day (RSE 6%)
    lrbase <- log(200)
    label("Initial tumor volume V0 (mm^3)") # Table 2 CM: Vo = 200 mm3 (RSE 2%)
    lkdrug_encorafenib <- log(0.12)
    label("Encorafenib potency aEnco in BRAF-mutant PDXs, kill rate per unit unbound daily AUC (mL/(ug*h*day))") # Table 2 CM: aEnco = 0.12 mL/(ug day) (RSE 10%)
    lkdrug_ribociclib <- log(0.013)
    label("Ribociclib potency aRibo, kill rate per unit unbound daily AUC (mL/(ug*h*day))") # Table 2 CM: aRibo = 0.013 mL/(ug day) (RSE 9%)
    lkdrug_binimetinib <- log(1.7)
    label("Binimetinib potency aBini, kill rate per unit unbound Cmax (mL/(ug*day))") # Table 2 CM: aBini = 1.7 mL/(ug day) (RSE 19%)

    etalkgrow ~ 0.24761 # Table 2 CM: BSV kng = 53% (RSE 15%) -> log(1 + 0.53^2)
    etalrbase ~ 0.04727 # Table 2 CM: BSV Vo = 22% (RSE 14%) -> log(1 + 0.22^2)
    etalkdrug_binimetinib ~ 0.31634 # Table 2 CM: BSV aBini = 61% (RSE 35%) -> log(1 + 0.61^2)

    # Methods: 'a proportional observation error was used'; its magnitude is
    # not reported anywhere in the paper or supplement.
    propSd <- fixed(0)
    label("Proportional residual error on tumor volume; magnitude not reported (fraction)")
  })
  model({
    kgrow <- exp(lkgrow + etalkgrow)
    rbase <- exp(lrbase + etalrbase)
    kdrug_encorafenib <- exp(lkdrug_encorafenib)
    kdrug_ribociclib <- exp(lkdrug_ribociclib)
    kdrug_binimetinib <- exp(lkdrug_binimetinib + etalkdrug_binimetinib)

    # Eqs 2-3 with no interaction term (Results: only the cetuximab +
    # encorafenib CRC model required one).
    kkill <- kdrug_encorafenib * TUM_BRAF_MUT * AUC_ENCORAFENIB_UNBOUND +
      kdrug_ribociclib * AUC_RIBOCICLIB_UNBOUND + kdrug_binimetinib * CMAX_BINIMETINIB_UNBOUND
    d/dt(tumor) <- (kgrow - kkill) * tumor
    tumor(0) <- rbase

    tumor ~ prop(propSd)
  })
}
