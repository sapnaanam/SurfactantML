# Final verification • SurfactantML v1.0.0

## Release checks • 13 December 2026

The following reconstruction occurred during publication preparation. Finalization updated licensing, approval records, metadata and manuscript presentation. No scientific experiments were rerun. The approved numerical tables, figures and Python scripts are byte-identical to the publication candidate. The existing verify.py checks were run against the final package and retained private outputs.

## Scope and timing

A new Windows x64 Python 3.12.14 virtual environment with system site packages excluded was created in a separate working directory. All 19 installed dependency versions matched the recorded stack. Package wheel caching was permitted. No previous intermediate data tables, predictions, model objects or fold assignments were inputs. Only the audited preparation and analysis scripts, two fixed term lists and the original hash-checked data were used.

The complete prepare.py invocation started 2026-12-13T08:43:55.6379364+05:00 and exited with code 0 after 433.53 seconds (7.23 minutes). This wall time includes input verification, reconstruction of the local ZIP, eight preparation stages, corrected analysis and initial plotting. It excludes dependency installation, publication styling, manuscript rendering and packaging. The research code was unchanged. The publication figure script was subsequently restyled and run on the fresh predictions.

## Reference and inputs

Reference candidate ZIP SHA256 f4c59548cfafddd7f39b9921b2ffea0f656cc7f4a48b06fd21bf1188aae69d72. The prior candidate manifest was checked before use. The input checks in prepare.py required these SHA256 values.

- SurfPro CSV, commit 35b8906bec72b4f792267c5713d7ec393fbe0122 — 8aef8b25aa0e6b1568c4edacd1c75263b71c8518000f2fcb8d0daec406fce400
- PhDat v4 JSON — 748a29d08341bd8e868247d609401301495e24b3c1d88ed3b0ec065e2cdb12f3

## Results

All 23 reconstructed fold hashes matched after CRLF normalization, including ten inner maps. Each table below was checked against the audited candidate in row order. Text fields and column names had to match. Numeric differences were evaluated before manuscript rounding. The final column compares file hashes with normalized newlines.

| Output | Rows | Numeric fields | Unequal numbers | Max absolute difference | Same hash |
|---|---:|---:|---:|---:|---|
| regression.csv | 18 | 54 | 3 | 2.22045e-16 | No |
| phase.csv | 22 | 110 | 0 | 0 | Yes |
| classes.csv | 222 | 888 | 0 | 0 | Yes |
| coefficients.csv | 9 | 41 | 0 | 0 | Yes |

The three differences were family_RF R² (0.5435196183897498 to 0.5435196183897497), clean_RF MAE (0.539525985154618 to 0.5395259851546179) and clean_RF R² (0.5591537250521037 to 0.5591537250521039). These are consistent with floating-point accumulation differences. Exact cause was not isolated. None changes a displayed result. The comparison threshold was 1e-10 absolute and all nonzero differences were counted. The release retains the audited tables without replacing historical observations. The separate private verification recalculated held-out regression errors and classification scores and checked inner fold membership. The majority class in each restricted training fold was L1. Constant majority prediction recovered 518 of 664 points (78.01%), compared with 83.13% for the ratio model. H1 recall remained zero. This benchmark is strongly imbalanced.

The manuscript has five numbered equations and two tables. Checks cover coefficient values, highlighted scores, figure embedding, authors, declarations and identifiers across exports. SHA256SUMS covers all package files except itself. The ZIP is checked after creation. The local repository and archive are compared against the manifest.

## Interpretation

This is a fresh local computational reconstruction by the same assistant on the same computer. It does not test another operating system, an independent implementation, external chemical generalization, laboratory accuracy or a separate researcher's review. It does not retrospectively establish why the original pre-audit estimates differed. Temperature confounding, limited minority coverage and imperfect grouping remain. See FINAL_CORRECTION_REPORT.md for prior sensitivity analyses.

The citation file passed the official CFF 1.2.0 JSON schema check using separate metadata tooling. Crossref records were consulted for all four papers. The SurfPro license and Figshare file metadata were checked against the analyzed versions. The ORCID strings passed check-digit validation. Researcher approval and copyright ownership are documented separately in RESEARCHER_APPROVAL.md. No publication or DOI assignment occurred.
