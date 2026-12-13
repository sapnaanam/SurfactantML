# Molecular and Thermodynamic Descriptors for Surfactant Micellization and Aqueous Phase Prediction: A Chemical-Family Generalizability Study

Sapna Anam (corresponding author) and Rubina Ghulam Akbar

Colloidal and Computational Laboratory, Government College University Faisalabad, Pakistan

Sapna Anam • ORCID 0009-0000-2861-7481 • sapnaanam46@gmail.com

Rubina Ghulam Akbar • ORCID 0009-0005-6723-0390

SurfactantML v1.0.0 • Computational research report • Not peer reviewed

## Abstract

We asked whether estimates of critical micelle concentration (CMC) transfer to new surfactant families and whether they improve prediction of aqueous phase behaviour. For 1,343 literature observations, random forest R² fell from 0.6641 under parent holdout to 0.5435 under family holdout and 0.5265 under literature-source holdout. Nested family validation of nonionic equations at 25 °C yielded R² of 0.6223. Transforming CMC to a dilute-solution free energy made little difference to prediction. Across 22,249 sampled phase points, a structure model reached 48.48% accuracy. Adding predicted CMC and a concentration ratio gave 47.61%, with a paired interval spanning zero difference. The evidence supports evaluating transfer by chemical and literature groups and gives no consistent advantage for CMC augmentation.

Keywords include micellization, surfactants, QSPR, phase diagrams and grouped validation.

<!-- page -->

## Background and aims

Micellization in dilute solution and phase ordering at higher concentration involve different constraints. A low CMC alone cannot specify the preferred packing of aggregates. Hödl and colleagues made surfactant properties available for molecular prediction. Brozos and colleagues examined temperature-dependent prediction. Thacker and colleagues distinguished interpolation from transfer to new diagrams. Rummel and colleagues subsequently published a collection of digitized aqueous phase diagrams.

For formulation screening, the practical question is whether a model remains useful when both the candidate structure and its supporting literature differ from those used for training. A parent-only holdout cannot establish this. Published CMC estimates or phase interpolation results alone also leave open whether adding CMC improves classification across chemical families.

We therefore compare transfer across four grouping strategies. We test whether simple nonionic equations retain predictive value, whether expressing CMC as a derived energy helps regression and whether CMC adds information beyond structure and conditions. Each analysis uses internal validation. The source and family tests address separate kinds of dependence.

## Study design

We use published observations with computed descriptors. Our primary comparisons change the grouping unit for the same CMC estimator or change the feature set within the same phase folds. The restricted and expanded phase samples have different labels, chemistry and CMC availability. Their accuracy gap cannot measure the cost of replacing measured CMC with predictions.

For regression we report pooled held-out R² and mean absolute error (MAE) in pCMC units. For phase classification we report accuracy, balanced accuracy (mean recall over classes) and macro F1 (the unweighted mean of class F1 scores). We retain classification failures on uncommon phases.

<!-- page -->

## Data and molecular representation

The SurfPro V2 literature snapshot at commit 35b8906 contains 1,503 rows. An upstream duplicate removal explains the difference from the README. All structures parsed. We excluded 144 rows without pCMC and 16 further rows lacking temperature. We retained reported pCMC, using molar concentration c and the reference c° = 1 mol/L.

(1)   pCMC = −log10(c / c°).

Recalculation differed by at most 0.00025.

RDKit retained the fragment with most heavy atoms, using the first on ties. The 1,282 canonical parents supplied average molecular weight, Crippen logP, topological polar surface area (TPSA), hydrogen bond donor and acceptor counts, rotatable bonds, total carbon count, charge and rings. Temperature was included for CMC. Parent selection loses counterions and may discard a second active component.

A family signature is a coarse proxy for chemical similarity. It can group structurally different tails together and separate molecules that differ by only one ethoxylate unit. The primary citation field and its subreferences can also represent different levels of literature aggregation.

## Grouped evaluation

Five folds held out entire parents, approximate families, citation keys or structural components. Family signatures count noncarbon environments including element, charge, aromaticity and adjacent elements and bonds. The 287 groups can split homologues or merge different tails. Citation keys use SubRef_CMC with Ref_CMC fallback. Components connect parents transitively at Tanimoto similarity ≥ 0.80 using 2,048-bit radius-two Morgan fingerprints.

Rows sort by stable identifiers. We assign larger groups first to the smallest fold, resolving group ties by hash and load ties by fold index. We pool held-out predictions. The CMC forest uses 100 trees and leaf minimum three. Baselines use training means and training-fold standardized ridge with penalty 10. Extra Trees uses 35 trees with and without 128-bit Morgan features. Stochastic models use seed 42.

<!-- page -->

## Equation selection and evaluation

We used the five isothermal and ten mixed-temperature expressions from the earlier analysis without expanding the candidate lists. Each outer training partition was split into four grouped folds to choose terms. Refitting the selected expression on the outer training set produced the held-out estimates. Full-data fits provide the displayed coefficients. This separation limits selection bias within the specified library, although previous exploration informed the choice of library.

## Thermodynamic comparison

For explicitly nonionic neutral parents we approximate mole fraction by c divided by 55.5 mol/L. In the dilute pseudophase approximation we use T in kelvin and R in J/(mol K). The resulting energy in kJ/mol is

(2)   G = −RT ln(10) [pCMC + log10(55.5)] / 1000.

We inverted the transformation after ridge fitting on the same folds. Changing the reference concentration shifts the energy. Counterion binding and activities limit extension to ionic systems.

## Table 1. Held-out CMC estimates

| Analysis | Sample size | R² | MAE |
|---|---:|---:|---:|
| Forest, parent | 1,343 | 0.6641 | 0.4574 |
| Forest, family | 1,343 | 0.5435 | 0.5494 |
| Forest, source | 1,343 | 0.5265 | 0.5581 |
| Forest, similarity | 1,343 | 0.5097 | 0.5505 |
| 25 °C, nested | 236 | 0.6223 | 0.6016 |
| Mixed T, nested | 298 | 0.6530 | 0.5873 |

<!-- page -->

## Transfer across chemicals and sources

The mean baseline gave parent-held-out mean absolute error (MAE) 0.8501 pCMC, compared with 0.6661 for ridge and 0.4574 for the forest. Under family holdout the forest gave MAE 0.5494. Source holdout yielded 0.5581 and similarity blocking 0.5505, with respective R² of 0.5265 and 0.5097. Distinct source keys can still refer to related experimental work. The separate splits do not jointly eliminate all dependence.

![Transfer comparisons](figures/transfer.png)

Figure 1. Forest performance by holdout and phase accuracy by sample. Screen omits two charge anomalies and temperatures outside 0–100 °C. Range also requires positive concentration and 20–40 °C. Only the restricted analysis uses measured CMC.

Omitting 15 mixture records and one incompletely represented phosphonium salt gave family R² 0.5592. Adding full formula mass without exclusions gave 0.5367. Neither sensitivity removes the transfer penalty. Extra Trees MAE was 0.5197 without fingerprints and 0.5132 with them. These small differences are sensitive to partition choice.

## Energy regression

Among 298 nonionic compounds, direct ridge MAE was 0.5900 and the back-transformed MAE was 0.5897. The corresponding R² values were 0.6530 and 0.6530. At constant temperature this transformation is affine in pCMC. Variable temperature changes scaling without creating independent thermodynamic evidence.

<!-- page -->

## Interpretable equations

Ordinary least-squares terms were selected by mean inner-fold MAE. Candidates included carbon count, logP, TPSA in Å², donor count (HBD), squared logP or polar area per carbon as applicable. The full isothermal fit was

(3)   pCMC = 0.599701 + 0.692951 logP − 0.00386599 TPSA + 0.496637 HBD.

Across 236 records and 100 families, nested R² was 0.6223 and MAE 0.6016. Four folds selected the displayed terms and one omitted TPSA. The nested score evaluates selection. It does not independently validate the full-sample coefficients.

![Binned validation](figures/residuals.png)

Figure 2. Means and within-bin standard deviations in ten nearly equal groups ordered by the horizontal variable. The dashed lines mark agreement and zero error. The bars describe dispersion, not individual prediction intervals.

For 298 records across 117 families all folds selected the following mixed-temperature form, with T in °C.

(4)   pCMC = 0.521481 + 0.687260 logP − 0.00250527 TPSA + 0.473956 HBD − 0.116788 (T − 25).

Nested R² was 0.6530 and MAE 0.5873. Each parent occurs at one temperature. Only five of 23 citation groups span temperatures. Temperature cannot be separated from molecular and literature differences in this design.

<!-- page -->

## Uncertainty and applicability

We resampled whole families with replacement 1,000 times and refitted each fixed specification. The central 95% of fitted isothermal logP slopes lay between 0.592 and 0.809. The mixed temperature slope ranged from −0.176 to −0.040 per °C. These limits condition on the chosen terms and do not address confounding.

![Coefficient estimates](figures/coefficients.png)

Figure 3. Bootstrap percentile limits with full fits marked. Each panel uses its own scale. The final panel uses temperature centered at 25 °C.

Use the isothermal equation only for comparable nonionic parents at 25 °C. The sampled logP range was −4.057 to 8.782, TPSA 27.69 to 389.43 Å² and HBD zero to 14. Marginal coverage does not establish support for new combinations. A positive conditional logP slope is compatible with lower CMC in more hydrophobic compounds. Correlated descriptors preclude causal interpretation of individual slopes.

The mixed fit summarizes observations from 20 to 30 °C. It cannot predict a heating trajectory for a specific compound. Linear extrapolation can imply arbitrarily large concentrations and ignores solubility and phase limits. Neither equation is a physical law.

## Phase methods

PhDat v4 covers 143 diagrams. We required exactly one unit-valued state, removed U and treated coexistence strings as separate categories. Expanded sampling capped each diagram-state at 60 and required at least five families per label. This filters uncertain boundaries and changes class prevalence. Phase forests used minimum leaf five, with 100 trees for measured CMC and 60 for expanded tests.

<!-- page -->

## Measured CMC and phase behaviour

We matched complete canonical structures and required a unique positive CMC at matching temperature, positive mass percent and one of L1 (micellar solution), La (lamellar) or H1 (normal hexagonal). For mass percent w and molecular weight M in g/mol the numerical molarity proxy assumes a density of 1 kg/L.

(5)   log10(c / CMC) ≈ log10(10w/M) + pCMC.

The mole-fraction variant used (w/M) / [(w/M) + (100−w)/18.01528] relative to CMC/55.5. These are concentration proxies.

The training-fold majority was L1 in every fold. This baseline classified 518 of 664 points correctly (78.01%).

Across 664 points in 11 families the ratio forest gave accuracy 83.13%, balanced accuracy 0.4843 and macro F1 0.4929. All five H1 points belonged to one family, so its held-out fold had no H1 examples in training. Full formula mass gave the same accuracy. Mole fraction yielded 83.73%. The paired accuracy difference from the structural model had a 95% interval of −6.78 to +31.98 percentage points.

![Confusion matrices](figures/confusion.png)

Figure 4. Row percentages for ratio models. Blank cells round to zero. Each paired interval uses 1,000 family resamples of fixed predictions, without retraining. Grid observations within a diagram are dependent.

<!-- page -->

## Expanded prediction and sensitivity

We retained 22,249 points across 142 diagrams, 64 families and 13 states. An auxiliary 60-tree CMC forest trained on 1,139 observations outside the retained phase families. The expanded ratio floors mass percent at 0.000001 inside the logarithm. The conditions model gave 43.22% accuracy. Structure and conditions gave 48.48%, balanced accuracy 0.3162 and macro F1 0.3403.

Adding predicted CMC alone raised accuracy slightly to 48.96% while lowering macro F1 to 0.3147. Including the ratio gave 47.61% accuracy, balanced accuracy 0.3056 and macro F1 0.3151. The paired accuracy difference from structure alone ranged from −3.76 to +2.25 percentage points. Under diagram-source holdout the respective structure and ratio accuracies were 51.93% and 51.75%. Source splits permit related structures on both sides.

The full grid spans −50 to 420 °C. The original pressure and interpretation of extreme grid limits remain uncertain. Omitting two charge anomalies and restricting to 0–100 °C left 16,625 points. Structure and ratio accuracy were 40.82% and 40.12%. Requiring positive concentration within the 20–40 °C CMC training envelope left 3,457 points and gave 48.63% and 44.08%. These checks change sampling and folds as well as chemistry.

## Table 2. Phase classification

| Phase model | Accuracy | Balanced | Macro F1 |
|---|---:|---:|---:|
| Restricted ratio | 83.13% | 0.4843 | 0.4929 |
| Expanded structure | 48.48% | 0.3162 | 0.3403 |
| Expanded + CMC | 48.96% | 0.3082 | 0.3147 |
| Expanded + ratio | 47.61% | 0.3056 | 0.3151 |

Balanced denotes balanced accuracy. Expanded + ratio includes predicted CMC.

<!-- page -->

## Interpretation of phase performance

The restricted majority benchmark uses training labels only. A minority state represented in only one family is absent from training when that family is held out. Balanced accuracy and macro F1 expose this limitation even when most grid positions are assigned correctly. The broader sample includes coexistence states and uses predicted CMC, so the two tasks cannot isolate the effect of CMC estimation error.

## Discussion and conclusion

The clearest result is the loss of CMC transfer across related groups relative to parent holdout. A derived energy gave negligible additional predictive value. The phase evidence supports no consistent gain from CMC augmentation. It also cannot establish systematic harm. The measured and predicted tasks differ in populations and labels. High accuracy in the restricted sample coexists with failure on a minority phase.

Future studies should evaluate frozen specifications against independent citation groups, repeated-temperature series and probabilistic phase boundaries. Review high-temperature diagrams against primary sources before physical interpretation.

## Data and code availability

The accompanying repository includes analysis code and statistical summaries. REPRODUCIBILITY_REPORT.md identifies the exact SurfPro revision and PhDat v4 (https://doi.org/10.6084/m9.figshare.29071202.v4) and explains independent retrieval. No external validation was performed.

## Declarations

This research received no external funding. The authors declare no competing interests.

## CRediT contributions

Sapna Anam — Conceptualization, Methodology, Investigation (computational), Software, Visualization and Writing – original draft.

Rubina Ghulam Akbar — Formal analysis (statistical analysis) and Validation.

<!-- page -->

## Rights and approval

Approved by the authors on 13 December 2026. Original prose © 2026 Sapna Anam, CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Original research code is licensed under MIT. Figures, result tables and upstream materials have separate terms in LICENSE_ASSESSMENT.md.

## AI assistance and verification

ChatGPT and Codex assisted with computational development, programming, analysis, visualization and manuscript preparation. Automated checks and a fresh local reconstruction are described in FINAL_VERIFICATION_REPORT.md. Re-executing the same analytical code checks computational consistency. It does not independently establish the correctness of AI-generated interpretations, chemical annotations or experimental measurements.

## References

Hödl SL, Hermans L, Dankloff PFJ, Piruska A, Huck WTS, Robinson WE. SurfPro – a curated database and predictive model of experimental properties of surfactants. Digital Discovery 4, 1176–1187 (2025). https://doi.org/10.1039/D4DD00393D

Rummel F, Warren PB, Bray DJ, Sumer Z, Booth J, Shkurti A, Anderson RL. A dataset for aqueous surfactant phase behavior as a function of temperature and composition. Scientific Data 12, 2042 (2025). https://doi.org/10.1038/s41597-025-06306-9

Thacker JCR, Bray DJ, Warren PB, Anderson RL. Can Machine Learning Predict the Phase Behavior of Surfactants? Journal of Physical Chemistry B 127, 3711–3727 (2023). https://doi.org/10.1021/acs.jpcb.2c08232

Brozos C, Rittig JG, Bhattacharya S, Akanny E, Kohlmann C, Mitsos A. Predicting the Temperature Dependence of Surfactant CMCs Using Graph Neural Networks. Journal of Chemical Theory and Computation 20, 5695–5707 (2024). https://doi.org/10.1021/acs.jctc.4c00314

## Dataset citations

Hödl SL and colleagues. SurfPro V2, BigChemistry-RobotLab, revision 35b8906bec72b4f792267c5713d7ec393fbe0122 (20 May 2026). https://github.com/BigChemistry-RobotLab/SurfPro

Rummel F, Warren PB, Bray DJ, Sumer Z, Booth J, Shkurti A, Anderson RL. PhDat, version 4. Figshare. https://doi.org/10.6084/m9.figshare.29071202.v4
