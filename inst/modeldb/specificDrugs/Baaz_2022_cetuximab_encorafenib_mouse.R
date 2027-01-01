Baaz_2022_cetuximab_encorafenib_mouse <- function() {
  description <- "Preclinical (mouse, colorectal cancer patient-derived xenografts). Baaz 2022 tumor growth inhibition model for cetuximab, encorafenib and their combination in colorectal cancer PDXs (Gao 2015 PDX panel). Exponential net tumor growth with linear drug-kill terms driven by constant unbound daily exposure (AUC_CETUXIMAB_UNBOUND, AUC_ENCORAFENIB_UNBOUND) and a cetuximab x encorafenib interaction term; encorafenib alone has no effect (potency fixed to 0). Log-normal IIV on the net growth rate and the initial tumor volume; proportional residual error (magnitude not reported)."
  reference <- "Baaz M, Cardilin T, Lignet F, Jirstrand M. Optimized scaling of translational factors in oncology: from xenografts to RECIST. Cancer Chemother Pharmacol. 2022;90(3):239-250. doi:10.1007/s00280-022-04458-8"
  vignette <- "Baaz_2022_xenograft_tgi_translation"
  paper_specific_parameters <- c(
    "lkdrug_cetuximab",
    "kdrug_encorafenib",
    "lkdrug_cetuximab_encorafenib"
  )

  units <- list(
    time = "day",
    dosing = "(none; exposure-driven)",
    concentration = "ug*h/mL (unbound daily AUC)",
    tumor = "mm^3"
  )

  compartmentData <- list(
    tumor = list(
      analyte = "colorectal cancer PDX tumor volume (proliferating tumor cells, caliper-measured)",
      units = "mm^3",
      specimen = "tumor",
      verified = TRUE
    )
  )

  covariateData <- list(
    AUC_CETUXIMAB_UNBOUND = list(
      description = "Unbound cetuximab daily AUC (unbound fraction taken as 1), held constant over the treatment period",
      units = "ug*h/mL",
      type = "continuous",
      notes = paste(
        "Baaz 2022 Table 1: 3235 for 20 mg/kg twice weekly (cetuximab monotherapy xenograft group), 893 for 20 mg/kg every 2 weeks (combination xenograft group), 3236 for the clinical 400/250 mg/m^2 weekly regimen. Table 1 prints these with units ug/mL, but the Supplementary Information derives them as daily AUCs (ug*h/mL); the potencies are calibrated to these numbers.",
        "Reference: n/a (set to 0 for records without cetuximab).",
        sep = " "
      ),
      source_name = "Cavg,u (C_Cetu)"
    ),
    AUC_ENCORAFENIB_UNBOUND = list(
      description = "Unbound encorafenib daily AUC, held constant over the treatment period",
      units = "ug*h/mL",
      type = "continuous",
      notes = paste(
        "Baaz 2022 Table 1: 1.2 for 20 mg/kg twice daily in mouse (total 28 x fu 0.042); 0.92 for the clinical 300 mg once-daily regimen (total 6.6 x fu 0.14). Table 1 prints these with units ug/mL, but the Supplementary Information derives them as daily AUCs (ug*h/mL).",
        "Reference: n/a (set to 0 for records without encorafenib).",
        sep = " "
      ),
      source_name = "Cavg,u (C_Enco)"
    )
  )

  population <- list(
    species = "mouse (colorectal cancer patient-derived xenografts)",
    n_subjects = 173,
    n_studies = 1,
    disease_state = "colorectal cancer patient-derived xenografts (PDXs); 6 BRAF-mutant and 1 NRAS-mutant PDX among the treated models",
    dose_range = "cetuximab 20 mg/kg twice weekly (monotherapy) or every 2 weeks (with encorafenib); encorafenib 20 mg/kg twice daily; vehicle",
    regions = "not applicable (Gao 2015 Novartis PDX encyclopedia data)",
    notes = "Baaz 2022 Supplementary Table S1: vehicle n = 45, encorafenib n = 43, cetuximab n = 43, cetuximab + encorafenib n = 42 PDX models (one mouse per PDX per arm, Gao 2015 design); all time series truncated at day 60; outliers removed from the cetuximab group (Results: two outliers in total across the CRC cetuximab and CM encorafenib groups). Fitted jointly (FOCE, Fraunhofer-Chalmers NLME framework) to all CRC treatment groups."
  )

  ini({
    # Baaz 2022 Table 2, colorectal cancer rows. Log-normal BSV; Table 2 'BSV'
    # column read as CV%: omega^2 = log(1 + CV^2).
    lkgrow <- log(0.05)
    label("Net tumor growth rate constant kng (1/day)") # Table 2 CRC: kng = 0.05 1/day (RSE 6%)
    lrbase <- log(235)
    label("Initial tumor volume V0 (mm^3)") # Table 2 CRC: Vo = 235 mm3 (RSE 2%)
    lkdrug_cetuximab <- log(9.4e-6)
    label("Cetuximab potency aCetu, kill rate per unit unbound daily AUC (mL/(ug*h*day))") # Table 2 CRC: aCetu = 9.4e-6 mL/(ug day) (RSE 9%)
    kdrug_encorafenib <- fixed(0)
    label("Encorafenib monotherapy potency aEnco; no effect estimable in CRC (mL/(ug*h*day))") # Table 2 CRC: aEnco = 0 (-); Results: no encorafenib potency estimable in CRC
    lkdrug_cetuximab_encorafenib <- log(2.6e-5)
    label("Cetuximab x encorafenib interaction potency gamma (mL^2/(ug^2*h^2*day))") # Table 2 CRC: gamma Cetu,Enco = 2.6e-5 mL2/(ug2 day) (RSE 9%)

    etalkgrow ~ 0.40820 # Table 2 CRC: BSV kng = 71% (RSE 12%) -> log(1 + 0.71^2)
    etalrbase ~ 0.05600 # Table 2 CRC: BSV Vo = 24% (RSE 12%) -> log(1 + 0.24^2)

    # Methods: 'a proportional observation error was used'; its magnitude is
    # not reported anywhere in the paper or supplement.
    propSd <- fixed(0)
    label("Proportional residual error on tumor volume; magnitude not reported (fraction)")
  })
  model({
    kgrow <- exp(lkgrow + etalkgrow)
    rbase <- exp(lrbase + etalrbase)
    kdrug_cetuximab <- exp(lkdrug_cetuximab)
    kdrug_cetuximab_encorafenib <- exp(lkdrug_cetuximab_encorafenib)

    # Eq. 3: dV/dt = (kng - a_i C_i - a_j C_j - gamma_ij C_i C_j) V
    kkill <- kdrug_cetuximab * AUC_CETUXIMAB_UNBOUND + kdrug_encorafenib * AUC_ENCORAFENIB_UNBOUND +
      kdrug_cetuximab_encorafenib * AUC_CETUXIMAB_UNBOUND * AUC_ENCORAFENIB_UNBOUND
    d/dt(tumor) <- (kgrow - kkill) * tumor
    tumor(0) <- rbase

    tumor ~ prop(propSd)
  })
}
