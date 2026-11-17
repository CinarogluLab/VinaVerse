#!/usr/bin/env bash
# PoseBusters benchmark set (428 PDB complexes; Buttenschoen et al., Chem Sci 2024, doi:10.1039/d3sc04185a),
# Zenodo record 8278563 v1, CC BY 4.0. Downloads into benchmarks/data/ (gitignored); nothing is committed.
set -euo pipefail
dest="$(dirname "$0")/../data/posebusters"
mkdir -p "$dest"
cd "$dest"
if [ ! -f posebusters_paper_data.zip ]; then  # download to .part so an interrupted transfer is retried
    curl -fL -o posebusters_paper_data.zip.part \
        "https://zenodo.org/records/8278563/files/posebusters_paper_data.zip?download=1"
    mv posebusters_paper_data.zip.part posebusters_paper_data.zip
fi
echo "f004ac7c4e68317b5348497d2bb6bee6  posebusters_paper_data.zip" | md5sum -c -
[ -f .extracted ] || { unzip -oq posebusters_paper_data.zip && touch .extracted; }  # marker: an interrupted unzip reruns
echo "$(grep -c "" posebusters_benchmark_set_ids.txt) ids in $(pwd)/posebusters_benchmark_set"
