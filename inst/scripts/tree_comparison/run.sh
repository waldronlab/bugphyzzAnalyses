#!/usr/bin/env bash
## LTP (2023, bundled in taxPPro 1.0.2) vs GTDB for bugphyzz ASR.
## Usage: run.sh <work_dir> [gtdb_release], release 226 by default (the one MetaPhlAn's
## mpa_vJan26 SGB-to-GTDB table uses). Downloads go to <work_dir>/dl, intermediate files to
## <work_dir>/out; the tables in results/r<release>/ next to this script are rewritten.
## Needs R with data.table, ape, phytools, castor and taxPPro 1.0.2
## (remotes::install_github("waldronlab/taxPPro@1ad0dbb")), and Python 3.
## About 30 minutes on 8 cores, most of it fitMk on the GTDB tree.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
work=${1:?usage: run.sh <work_dir> [gtdb_release]}
rel=${2:-226}
mkdir -p "$work/dl" "$work/out"
cd "$work"

gtdb=https://data.gtdb.ecogenomic.org/releases/release$rel/$rel.0
curl -fsSL -o dl/MD5SUM.txt "$gtdb/MD5SUM.txt"
for f in bac120_r$rel.tree.gz ar53_r$rel.tree.gz bac120_metadata_r$rel.tsv.gz ar53_metadata_r$rel.tsv.gz; do
    [ -f "dl/$f" ] || curl -fsSL -o "dl/$f" "$gtdb/$f"
    expected=$(grep " \./$f\$" dl/MD5SUM.txt | cut -d' ' -f1)
    [ "$(openssl md5 -r "dl/$f" | cut -d' ' -f1)" = "$expected" ] || { echo "md5 mismatch: $f" >&2; exit 1; }
done

## bugphyzz export of 2026-11-22 and BugSigDB of 2026-11-26, pinned by commit
bp=https://media.githubusercontent.com/media/waldronlab/bugphyzzExports/349852f
for k in binary multistate numeric; do
    [ -f "dl/bugphyzz_$k.csv" ] || curl -fsSL -o "dl/bugphyzz_$k.csv" "$bp/bugphyzz_$k.csv"
done
bs=https://raw.githubusercontent.com/waldronlab/BugSigDBExports/9058070
for f in genus_ncbi_exact species_ncbi_exact mixed_ncbi; do
    [ -f "dl/bsdb_$f.gmt" ] || curl -fsSL -o "dl/bsdb_$f.gmt" "$bs/bugsigdb_signatures_$f.gmt"
done

## columns by name: their positions differ between releases
cols=accession,gtdb_genome_representative,gtdb_representative,gtdb_taxonomy,ncbi_species_taxid,ncbi_taxid,ncbi_taxonomy,ncbi_type_material_designation
for d in bac120 ar53; do
    gzip -dc "dl/${d}_metadata_r$rel.tsv.gz" | awk -F'\t' -v OFS='\t' -v cols="$cols" '
        NR == 1 { n = split(cols, want, ","); for (i = 1; i <= NF; i++) pos[$i] = i
                  for (j = 1; j <= n; j++) if (!(want[j] in pos)) { print "missing column " want[j] > "/dev/stderr"; exit 1 } }
        { line = $(pos[want[1]]); for (j = 2; j <= n; j++) line = line OFS $(pos[want[j]]); print line }' > "out/${d}_meta.tsv"
done
ln -sf "${PWD}/dl/bac120_r$rel.tree.gz" dl/bac120.tree.gz

## NCBI taxonomy: taxoniq from lwaldron/taxoniq (PyPI 1.0.3 rejects the "domain" rank NCBI
## introduced in 2025) with the ncbi-taxon-db release of 2026-10-22
[ -d venv ] || { python3 -m venv venv && venv/bin/pip -q install \
    "git+https://github.com/lwaldron/taxoniq.git@cdaf0eb" ncbi-taxon-db==2026.10.22; }

Rscript "$here/collect_ids.R"
venv/bin/python -I "$here/taxa.py" out/all_ids.txt out/taxa.tsv
Rscript "$here/map.R"
Rscript "$here/cv.R"
Rscript "$here/nsti.R"
mkdir -p "$here/results/r$rel"
Rscript "$here/tables.R" "$here/results/r$rel"
