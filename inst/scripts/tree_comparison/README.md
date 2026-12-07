# LTP vs GTDB as the tree for bugphyzz ASR

Evidence for bugphyzzExports ADR 0008. That ADR replaces the 2023 Living Tree Project (LTP) tree, bundled in taxPPro 1.0.2, with the GTDB R226 trees (waldronlab/taxPPro#19).

Why R226 rather than the newer R232: curatedMetagenomicData 4 profiles use MetaPhlAn index `mpa_vJan26_CHOCOPhlAnSGB_202605`, and MetaPhlAn's SGB-to-GTDB table for that index (`mpa_vJan26_CHOCOPhlAnSGB_202605_SGB2GTDB_r226.tsv`) maps to R226 (waldronlab/bugphyzzExports#125).

R232 was run too, as a check (`results/r232/`). Both were run on 26 and 27 November 2026.

## Inputs

| Input | Version |
|---|---|
| LTP tree and tip table | `taxPPro::ltp()`, taxPPro 1.0.2 (`LTP_all_08_2023`, 23,501 tips) |
| GTDB | R226 (April 2025), or R232 for the check. Uses `bac120_r<release>.tree`, `ar53_r<release>.tree` and the metadata of all genomes, checked against the release's `MD5SUM.txt` |
| NCBI taxonomy | taxoniq from lwaldron/taxoniq (`cdaf0eb`; PyPI 1.0.3 rejects the `domain` rank), with `ncbi-taxon-db` 2026.10.22 |
| Curated annotations | bugphyzz export of 22 November 2026 (bugphyzzExports `349852f`), rows with `Evidence != "asr"` |
| BugSigDB | BugSigDBExports `9058070` (26 November 2026), signatures with NCBI ids |

## Method

**NCBI species on the trees.**
- LTP: each tip's taxid is brought to its species with taxoniq.
- GTDB: each genome's `ncbi_taxid` is brought to its species, using `ncbi_species_taxid` when taxoniq doesn't know the taxid.
  - An NCBI species goes to the GTDB species cluster holding most of its genomes, type material first.
  - A cluster's tip takes the NCBI species with the most genomes among those assigned to it.

**Paired cross-validation** (`cv.R`).
- Data: bacteria only, curated species-level annotations. Strain rows count for their species when the species has no row of its own. Genus rows aren't used.
- Folds: the curated species present on both trees are split into 5 folds, the same folds on both trees. Each tree trains on every other curated species it holds.
- Methods, as in bugphyzzExports `export_bugphyzz.R`:
  - discrete attributes: `phytools::fitMk` (ER, `pi = "equal"`), then `ancr`;
  - numeric attributes: `castor::hsp_squared_change_parsimony` (`weighted = TRUE`).
- Tips without data are pruned, which leaves the likelihoods unchanged.

**Distance-matched scores** (`nsti.R`). As in ADR 0006: held-out species are weighted so that their distance to the nearest curated tip matches that of the tree's imputation targets (tips with no curated value). Bins are at the targets' quintiles, so each tree is scored in its own units.

**Accuracy by distance** (`tables.R`). Each tree's held-out species are binned by their distance to the nearest curated training tip, at ADR 0006's bins.

## Results (R226)

`results/r226/coverage.tsv`. "On the tree" means assigned to a tip, bacteria and archaea; several NCBI species can share a GTDB tip and get its state. The cross-validation uses bacterial tips only, one species per tip.


| | LTP | GTDB R226 |
|---|---|---|
| NCBI species on the tree | 19,332 | 77,108 (on 43,336 tips) |
| Bacterial tips in the cross-validation | 18,682 | 41,448 |
| Median branch length | 0.0071 | 0.0275 |
| Curated species (of 83,076) | 18,977 | 53,606 |
| Curated genera (of 2,417) | 2,205 | 2,239 |
| BugSigDB species (of 5,819) | 2,733 | 4,751 |
| BugSigDB genera (of 1,985) | 1,415 | 1,602 |
| Curated species, one per bacterial tip | 18,343 | 29,463 |
| BugSigDB species, one per bacterial tip | 2,717 | 3,705 |

The last two rows count only the tips the cross-validation uses (bacteria, one NCBI species per tip). GTDB's lead is smaller on that definition but still there.

- Of the 2,103 BugSigDB species that only GTDB places, 1,660 have names like "sp.", "bacterium", "CAG:" or "oral taxon".
- GTDB's lead in curated species is in genome-derived attributes (G+C content, genome size, coding genes). For phenotypes, both trees hold about as many curated species (`results/r226/curated_species_per_attribute.tsv`).

`results/r226/cross_validation.tsv`:

| Attribute | Held out | Same species, LTP | GTDB | Distance-matched, LTP | GTDB |
|---|---|---|---|---|---|
| aerophilicity (kappa) | 10,215 | 0.672 | 0.679 | 0.667 | 0.707 |
| biosafety level | 9,648 | 0.534 | 0.574 | 0.530 | 0.558 |
| gram stain | 11,208 | 0.958 | 0.958 | 0.957 | 0.925 |
| motility | 8,930 | 0.645 | 0.647 | 0.642 | 0.588 |
| shape | 9,143 | 0.574 | 0.577 | 0.572 | 0.560 |
| spore formation | 5,897 | 0.890 | 0.894 | 0.889 | 0.851 |
| growth temperature (R²) | 12,399 | 0.611 | 0.588 | 0.611 | 0.481 |
| optimal pH (R²) | 2,978 | 0.312 | 0.311 | 0.306 | 0.253 |

**Same species.** The trees are equally accurate on the species both hold. The one exception is growth temperature, about 0.02 R² better on LTP, as on R232.

**Imputation targets.** GTDB imputes 27,600 to 38,400 bacterial species per attribute, against 3,700 to 15,100 on LTP.
- GTDB's targets are farther from curated taxa: their median distance is 1.4 to 1.9 times that of the held-out species, against about 1.0 on LTP. So its imputations score lower for most attributes.
- ADR 0006's gate applies to them as to any imputation.

**Branch lengths differ between releases.**
- R226 branches are much longer than LTP's and R232's: median 0.028, against 0.007 on LTP and 0.009 on R232 (R232 removed compositional bias from its alignment).
- On R226, held-out species have a median distance of 0.08 to the nearest curated tip, against 0.02 on R232 and 0.03 on LTP.
- So for R226, the ADR 0006 bins and the `nsti2Freq()` cut-offs, which are in LTP units, have to be recalibrated.
- For the same reason, `cross_validation_by_distance.tsv` compares the trees at equal distance only for R232.

**R232 check** (`results/r232/`):
- Same-species and distance-matched scores are within 0.03 of R226's.
- At equal distance (`results/r232/cross_validation_by_distance.tsv`), GTDB and LTP score about the same, with differences going both ways. So GTDB's lower distance-matched scores come from its targets being farther from curated taxa, not from a less accurate tree.

## Limitations

- Species-level annotations only. Genus rows and genus nodes aren't tested.
- One fold split. Kappa is unweighted, not linearly weighted for ordered attributes.
- Archaea aren't cross-validated: 1,888 R226 tips with an NCBI species, and about 400 curated species per attribute on either tree.
- A species split across GTDB clusters (`_A`, `_B`) is placed on one tip only.

## Running it

```sh
inst/scripts/tree_comparison/run.sh ~/tree_comparison_r226        # GTDB R226
inst/scripts/tree_comparison/run.sh ~/tree_comparison_r232 232    # the check
```

Requirements:
- R with data.table, ape, phytools, castor, and taxPPro 1.0.2 (`remotes::install_github("waldronlab/taxPPro@1ad0dbb")`);
- Python 3;
- about 1.5 GB of disk per release.

Each run takes about 30 to 40 minutes on 8 cores.
