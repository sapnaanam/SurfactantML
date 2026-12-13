# Reproducing the corrected analyses

## Provenance resolved

The analyzed data are a post-publication SurfPro V2 snapshot, commit [35b8906bec72b4f792267c5713d7ec393fbe0122](https://github.com/BigChemistry-RobotLab/SurfPro/commit/35b8906bec72b4f792267c5713d7ec393fbe0122), 20 May 2026. Its raw literature CSV matched the archive member and both extracted copies byte for byte. The [parent](https://github.com/BigChemistry-RobotLab/SurfPro/commit/eb9a1ac331414287db1d7da6884cde8bbac0bbea) contained 1,504 rows with 1,360 pCMC entries. The commit removing a duplicate dodecyl β-maltoside entry associated with 10.1021/la980519x changed these to 1,503 and 1,359. This resolves the lagging README counts. The article's 1,624 entries describe a different snapshot.

- Original ZIP SHA256 9e82d99b56f28869d346cc85621512d7ca94144f52647c1b375d5a8e8141aa74
- [CSV](https://raw.githubusercontent.com/BigChemistry-RobotLab/SurfPro/35b8906bec72b4f792267c5713d7ec393fbe0122/data/surfpro_literature.csv) SHA256 8aef8b25aa0e6b1568c4edacd1c75263b71c8518000f2fcb8d0daec406fce400
- [PhDat v4](https://doi.org/10.6084/m9.figshare.29071202.v4) file 58907242, 112738787 bytes. Figshare MD5 cbad98c7b20313586fb4183a4e88e539 matched locally. Local SHA256 748a29d08341bd8e868247d609401301495e24b3c1d88ed3b0ec065e2cdb12f3. This identifies a matching version without assuming the bytes were unique to that revision.

## Execution

Work in a copy of the extracted package with write access to its parent. Use Python 3.12.14 and the supplied requirements. Obtain the exact CSV and [JSON](https://ndownloader.figshare.com/files/58907242) independently. Keep the original bytes and pass absolute paths. Save the shipped manifest and tables for comparison before regeneration.

```
python -m pip install -r requirements.txt
python verify.py
python prepare.py PATH_TO_CSV PATH_TO_JSON
python verify.py --private
```

The wrapper checks input hashes, creates a local ZIP and rebuilds all preparation tables. The two small CSV files under preparation contain only the prespecified term lists. Historical fitting steps run to recreate inputs. Their scores are ignored. The corrected analysis uses only features, observations, grouping information and candidate terms. Keep the generated sibling private directory out of version control. To avoid stale output, always reconstruct in a fresh directory.

For exact comparison retain the shipped archive. The figures require access to the generated private outputs. Plot rendering may differ by font or operating system. Test the unaltered package before rebuilding. Use python verify.py --private to check the reconstructed data. See FINAL_VERIFICATION_REPORT.md for tested scope.

## Stable assignments

SHA256 of the complete canonical structure identifies each CMC row. Phase IDs hash the Python tuple representation of integer diagram ID and floating temperature and wt%. Uniqueness is asserted. Input hashes fix the initial label-conditioned sampling order. Rows sort by ID before fitting. Order groups by decreasing size then SHA256 of their string key, then key. Assign to the lowest-index least-loaded fold. Component IDs come from a graph on ID-sorted parents. Each partition was checked against reversed input and for group disjointness. The private .folds files record each row and its zero-based assignment. iso0–4 and mixed0–4 are inner partitions of the indicated outer training sets. All models within each comparison share folds. Hashes in folds.sha256 provide an independent check after reconstruction. No row IDs are shipped.

Tree seeds and bootstrap seed are 42. Floating-point and library changes may still change model fits. Use the recorded versions and compare fold hashes before scores. The fixed-expression and nested scores describe different estimands.

## Historical reconciliation

Of 259 previous comparisons, 27 differed. Nine were mean, ridge and forest MAE, RMSE and R² under parent grouping. Six were ridge and forest equivalents under family grouping. Twelve were the duplicated or extended ensemble, ridge and forest statistics including bootstrap limits. The saved first-audit folds reconstructed every training mean prediction with maximum absolute difference zero. Disabling AVX2 and AVX512F previously moved mean MAE from 0.848968 to 0.849103, while the historical value was 0.848863. Alternative group ties alone moved family forest R² across 0.504–0.567. These results implicate split sensitivity independently of tree fitting. They cannot identify the historical permutation because historical fold vectors and the original machine state were never supplied. Numerical tree and solver effects remain possible. No target was edited to restore agreement.
