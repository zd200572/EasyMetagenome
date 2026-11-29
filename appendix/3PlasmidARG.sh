#!/usr/bin/env bash
# Optional plasmid / ARG / mobile-element neighborhood screen.
# Run from the EasyMetagenome working directory after the contig-level RGI step:
#   bash appendix/3PlasmidARG.sh temp/megahit/final.contigs.fa result/card/contigs.txt ~/db result/plasmid_arg_context
# This script only reads the assembly and RGI TSV. It never filters contigs or changes binning inputs.
#
# One-time setup (replace ~/db with your database directory):
#   conda create -y -n genomad -c conda-forge -c bioconda genomad
#   mkdir -p ~/db/genomad && cd ~/db/genomad
#   conda activate genomad && genomad download-database . && conda deactivate
#   conda create -y -n mobileog -c conda-forge -c bioconda prodigal diamond
#   mkdir -p ~/db/mobileOG && cd ~/db/mobileOG
#   wget -c https://zenodo.org/records/14725479/files/mobileOGdb_90-2.0.fasta
#   conda activate mobileog
#   diamond makedb --in mobileOGdb_90-2.0.fasta -d mobileOGdb_90-2.0
#   conda deactivate
# mobileOG-db 2.0 is marked pre-release upstream; confirm the current compatible database before use.

set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "Usage: $0 <assembly.fasta> <RGI_contigs.txt> <db_dir> <output_dir>" >&2
  exit 2
fi

assembly=$(realpath "$1")
rgi_tsv=$(realpath "$2")
db_dir=$(realpath "$3")
out_dir=$(realpath -m "$4")
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
helper="${script_dir}/plasmid_arg_context.py"

test -s "$assembly" || { echo "Assembly FASTA missing or empty: $assembly" >&2; exit 1; }
test -s "$rgi_tsv" || { echo "RGI contig TSV missing or empty: $rgi_tsv" >&2; exit 1; }
test -f "$helper" || { echo "Helper script not found: $helper" >&2; exit 1; }
test -d "${db_dir}/genomad/genomad_db" || { echo "geNomad database missing: ${db_dir}/genomad/genomad_db" >&2; exit 1; }
test -f "${db_dir}/mobileOG/mobileOGdb_90-2.0.dmnd" || { echo "mobileOG DIAMOND database missing: ${db_dir}/mobileOG/mobileOGdb_90-2.0.dmnd" >&2; exit 1; }

if ! command -v conda >/dev/null 2>&1; then
  echo "Conda is required to activate the genomad and mobileog environments." >&2
  exit 1
fi
source "$(conda info --base)/etc/profile.d/conda.sh"

work_dir="${out_dir}/temp"
mkdir -p "${work_dir}/mobileog" "$out_dir"
cp "$assembly" "${work_dir}/assembly.fasta"

conda activate genomad
genomad end-to-end --cleanup --splits 8 --enable-score-calibration \
  "${work_dir}/assembly.fasta" \
  "${work_dir}/genomad" \
  "${db_dir}/genomad/genomad_db"
conda deactivate

conda activate mobileog
prodigal -i "${work_dir}/assembly.fasta" -p meta \
  -a "${work_dir}/mobileog/assembly.faa" \
  -o "${work_dir}/mobileog/assembly.gff"
diamond blastp --query "${work_dir}/mobileog/assembly.faa" \
  --db "${db_dir}/mobileOG/mobileOGdb_90-2.0.dmnd" \
  --outfmt 6 stitle qtitle pident bitscore slen evalue qlen sstart send qstart qend \
  --max-target-seqs 1 --evalue 1e-20 --query-cover 60 --id 60 \
  --threads 8 --out "${work_dir}/mobileog/mobileOG_hits.tsv"
python "$helper" \
  --assembly "${work_dir}/assembly.fasta" \
  --rgi "$rgi_tsv" \
  --mobileog "${work_dir}/mobileog/mobileOG_hits.tsv" \
  --plasmid-summary "${work_dir}/genomad/assembly_summary/assembly_plasmid_summary.tsv" \
  --out "${out_dir}/ARG_MGE_neighborhood.tsv" \
  --max-distance 10000
conda deactivate

echo "Results: ${out_dir}/ARG_MGE_neighborhood.tsv"
echo "Note: MGE proximity is a screen for neighborhood context, not proof of transfer or host identity."
