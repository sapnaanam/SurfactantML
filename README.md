# SurfactantML v1.0.0

**Computational research report • Researcher-approved 13 December 2026 • Not peer reviewed**

Sapna Anam (corresponding author) and Rubina Ghulam Akbar  
Colloidal and Computational Laboratory, Government College University Faisalabad, Pakistan  
Contact sapnaanam46@gmail.com

[Read the report](FINAL_MANUSCRIPT.pdf) · [Markdown](FINAL_MANUSCRIPT.md) · [Word](FINAL_MANUSCRIPT.docx) · [Verification](FINAL_VERIFICATION_REPORT.md)

## Research question

How well do estimates of critical micelle concentration transfer across surfactant families and literature sources? Do CMC-derived features help classify aqueous phases?

The forest gave R² of 0.6641 when parents were held out and 0.5435 under family holdout. An empirical 25 °C equation selection procedure achieved nested R² of 0.6223. Neither a derived energy target nor adding CMC to phase models gave a consistent practical advantage. These estimates apply to internal grouped validation. The temperature term does not identify a within-compound thermal response.

## Using the report

- See regression.csv, phase.csv and classes.csv for pooled estimates and coefficients.csv for family bootstrap summaries. MAE is in pCMC units. Phase accuracy and recall are proportions.
- The group, family, source and similarity rows identify holdout schemes. RF denotes random forest, ET Extra Trees and FP Extra Trees with Morgan features. The restricted phase task uses measured CMC. Other phase tasks use predicted CMC. The ratio model includes both CMC and a concentration proxy.
- Run `python verify.py` on the unaltered extracted package. For a fresh rebuild follow [reproduction instructions](REPRODUCIBILITY_REPORT.md). Use the pinned versions and the exact external inputs. Keep the sibling private folder out of version control.
- See [dataset credits](DATASET_ATTRIBUTION.md), [rights review](LICENSE_ASSESSMENT.md), [citation metadata](CITATION.cff) and [researcher approval](RESEARCHER_APPROVAL.md). No DOI has been assigned to this report.

AI assistance and author contributions are disclosed in the manuscript.

## Licensing

Original research code is licensed under [MIT](LICENSE-CODE.txt). Original manuscript prose is licensed under [CC BY 4.0](LICENSE-MANUSCRIPT.md). Copyright © 2026 Sapna Anam. Figures, aggregate results and third-party materials are outside both grants. See [component rights](LICENSE_ASSESSMENT.md) and [dataset credits](DATASET_ATTRIBUTION.md).
