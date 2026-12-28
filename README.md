# Combination effects of hypoxia and low temperature in Drosophila

This repository contains the raw data and code for:

- Rivera-Rincón N, EC Saurette, AE May, AG Appel, and LS Stevison. 2027. Effects of hypoxia and low temperature on female physiology and reproduction of *Drosophila melanogaster*. *Journal of Insect Physiology*. https://doi.org/10.1016/j.jinsphys.2026.105115

 - The archived repository release is at Zenodo: https://doi.org/10.5281/zenodo.25698196. 

 - Raw ovary images are archived in AURORA at Auburn University: https://doi.org/10.35099/g77v-tb42.

## Abstract

Because hypoxia and low temperature can independently alter metabolism and reproductive investment, their interaction provides a tractable framework for testing how multiple stressors shape physiological and reproductive effects. Here, we investigated the single and combined effects of developmental hypoxia and low temperature in *Drosophila melanogaster* across multiple genetic backgrounds. We quantified respiratory exchange ratio (RER), rates of CO₂ production (V̇CO₂) and O₂ consumption (V̇O₂), critical thermal maximum (CTmax), body mass at eclosion, F₁ reproductive output, F₂ reproductive output following parental treatment, oogenesis progression, and oocyte apoptosis. RER was significantly affected by oxygen availability and differed among genetic backgrounds, with significant oxygen-by-temperature, temperature-by-genetic-background, and three-way interactions. V̇CO₂ differed among genetic backgrounds and showed a significant oxygen-by-genetic-background interaction, whereas V̇O₂ showed no statistically supported treatment effects. CTmax and body mass showed genotype-dependent responses to the developmental treatments, including significant higher order interactions. F₁ reproductive output was significantly affected by oxygen availability, rearing temperature, genetic background, and all two- and three-way interactions; rearing in hypoxia significantly reduced F₁ output in all five genetic backgrounds at 18°C and in three genetic backgrounds at 25°C. F₂ reproductive output differed among genetic backgrounds but showed no significant effects of parental oxygen, parental rearing temperature, or their interactions. Oocyte number and cell death depended strongly on developmental stage and showed context-dependent interactions with oxygen, temperature, time point, and genetic background. Together, these results show that genetic background can substantially modify physiological and reproductive responses to interacting environmental stressors, while also emphasizing that responses observed for one trait or genotype do not necessarily predict responses for another.

## Running the analysis

Open R in the repository folder and run the driver script:

    source("Hypoxia_Driver.R")

The driver loads the packages, merges the phenotype data with the cross and treatment data, and then runs each analysis in turn:

1. `scripts/merge-data.R` merges the cross records, virgin collections, fecundity counts and backcross phenotyping into `rawdata/merged.csv`.
2. `scripts/Physiology.R` fits the models for RER, V̇CO₂, V̇O₂, CTmax and body mass, and makes Figure 3.
3. `scripts/Fertility.R` fits the F₁ and F₂ reproductive output models, and makes Figure 4.
4. `scripts/Ovaries.R` fits the oocyte count and TUNEL models, and makes Figures 5 and 6.

`scripts/DGRP_Lines.R` is run on its own. It plots the published DGRP paraquat and chill-coma phenotypes we used to choose the five lines (Figure S1).

All paths are relative to the repository folder. Model tables are written to `output/` and figures to `figures/`.

## Data

| File | Contents |
|---|---|
| `rawdata/F1_Crosses.csv`, `rawdata/F1_Virgin_Collections.csv` | F₁ cross set-up and virgin female collections |
| `rawdata/F1_Fecundity_Dup_rem.csv` | Daily F₁ offspring counts |
| `rawdata/BackCrosses.csv`, `rawdata/Hypoxia_Phenotyping_9_2_no_email_ALL.csv` | Backcross set-up and offspring phenotypes (F₂ reproductive output) |
| `rawdata/RQ.csv` | Closed-system respirometry (CO₂ and O₂) |
| `rawdata/CTmax.csv` | Critical thermal maximum |
| `rawdata/Weight.csv` | Body mass at eclosion |
| `rawdata/Ovarioles.csv` | Oocyte counts and TUNEL scores per ovary |
| `rawdata/Stressors_DGRP_Hypoxia.csv` | Published DGRP paraquat and chill-coma values |

Flies recorded as dead during respirometry or CTmax assays are excluded, as are contaminated vials. Offspring are counted over seven calendar days from the first count, for each F₁ cross vial and for each F₂ brood (transfer) vial. Reproductive output is modeled as offspring counts with the number of mothers as an offset, so estimates are adult offspring per female (per brood for F₂). DGRP-391 is excluded from the gas-exchange and CTmax models because it lacks control measurements.

Ovary images are archived in Auburn University's AURORA repository; the link is in the paper's Data Availability statement.

## Companion work

The same crosses were used to measure meiotic recombination. That paper is Rivera-Rincón N, EC Saurette, LG Havard, and LS Stevison. Interaction of combined stressors and genetic background on recombination rate plasticity in *Drosophila melanogaster*. bioRxiv, https://doi.org/10.64898/2026.10.16.759659. Its code is in [Recombination_Hypoxia_LowTemp_in_DMEL](https://github.com/StevisonLab/Recombination_Hypoxia_LowTemp_in_DMEL).

## Use of AI tools

We used Claude (Anthropic) to check the code and outputs against the published results and to help draft this README. We reviewed and tested all changes. 