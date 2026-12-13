# Prior correction record

## Provenance resolved

The analyzed data are a post-publication SurfPro V2 snapshot, commit [35b8906bec72b4f792267c5713d7ec393fbe0122](https://github.com/BigChemistry-RobotLab/SurfPro/commit/35b8906bec72b4f792267c5713d7ec393fbe0122), 20 May 2026. Its raw literature CSV matched the archive member and both extracted copies byte for byte. The [parent](https://github.com/BigChemistry-RobotLab/SurfPro/commit/eb9a1ac331414287db1d7da6884cde8bbac0bbea) contained 1,504 rows with 1,360 pCMC entries. The commit removing a duplicate dodecyl β-maltoside entry associated with 10.1021/la980519x changed these to 1,503 and 1,359. This resolves the lagging README counts. The article's 1,624 entries describe a different snapshot.

- Original ZIP SHA256 9e82d99b56f28869d346cc85621512d7ca94144f52647c1b375d5a8e8141aa74
- [CSV](https://raw.githubusercontent.com/BigChemistry-RobotLab/SurfPro/35b8906bec72b4f792267c5713d7ec393fbe0122/data/surfpro_literature.csv) SHA256 8aef8b25aa0e6b1568c4edacd1c75263b71c8518000f2fcb8d0daec406fce400
- [PhDat v4](https://doi.org/10.6084/m9.figshare.29071202.v4) file 58907242, 112738787 bytes. Figshare MD5 cbad98c7b20313586fb4183a4e88e539 matched locally. Local SHA256 748a29d08341bd8e868247d609401301495e24b3c1d88ed3b0ec065e2cdb12f3. This identifies a matching version without assuming the bytes were unique to that revision.

## Chemical review

All three anomalies are present in the input strings. RDKit reproduced their specified charges. No source string was changed.

- SurfPro CSV line 446 contains tetradecyltriphenylphosphonium (+1) without an explicit anion, linked to https://doi.org/10.1016/j.tca.2004.11.009. This is an incomplete salt representation. Do not infer a counterion from the cation.
- PhDat 68 (Laughlin F10.17) names an amidate but encodes a neutral amide with a positive ammonium. The intended protonation or missing ion remains ambiguous. PhDat 83 (F10.9 upper) specifies two [Cl+] with a dication despite the chloride name. The +4 total is consistent with a metadata sign error. Largest-fragment modelling drops those chlorine fragments but exact matching is compromised.
- Fifteen retained mixture rows include organic ion pairs. These can be valid materials, although the largest fragment discards potentially active partners. The family forest after withholding mixtures and the unbalanced salt gave R² 0.5592 (1,327 records), versus 0.5435 for all. Adding complete formula mass to the full model gave 0.5367. The exclusion test regenerates folds and cannot separate chemistry from sample change.
- PhDat explicitly stores −50 to 420 °C. For example, potassium myristate references figure 6 of [McBain et al.](https://doi.org/10.1007/BF02645899). A grid limit need not be an observed transition. Elevated pressure, concentrated material and digitization may matter. The available metadata do not establish which applies to each point. There is no basis for globally converting to kelvin or truncating the original. The 0–100 °C screen is a sensitivity window only. Both screened and narrower tests omit records 68 and 83, change fold allocations and retain the original auxiliary model. See phase.csv.

## Numerical changes

The deterministic partition replaced historical GroupKFold tie handling. No historical score was targeted. See REPRODUCIBILITY_REPORT.md for the 27 discrepancies. Prior audit to corrected R² changed from 0.6799 to 0.6641 for parent forest, 0.5525 to 0.5435 for family forest, 0.5964 to 0.6223 for isothermal nested selection and 0.6557 to 0.6530 for mixed selection. Full-data equation coefficients remain unchanged at displayed precision.

Expanded ratio minus structure accuracy moved from −4.68 to −0.87 percentage points. The revised paired interval crosses zero. Predicted CMC without the ratio slightly improves pooled accuracy but worsens macro F1. The manuscript therefore withdraws any implication of consistent deterioration. No chemical observations were overwritten.

## Verification boundary

The first correction pass used the existing hash-matched preparation outputs. The subsequent publication reconstruction started from original inputs and is documented separately in FINAL_VERIFICATION_REPORT.md. Every final model was refit. All 23 fold maps, including ten inner assignments, remain private. The checks reconstruct held-out scores, verify membership of inner folds, match equation coefficients and headline scores to manuscript text and compare embedded DOCX figures with generated PNGs. The original archive and first audit remain separate. Researcher approval was confirmed on 13 December 2026.
