#!/bin/bash
code_dir="$(cd "$(dirname "$0")" && pwd)"
. ${code_dir}/common.sh

merge_domain() {
    local interproscan_results_tsv=$1
    local protein_type=$2
    mkdir -p td
    cd td
    awk -F'\t' '$4 == "CDD" || $4 == "NCBIfam" || $4 == "Pfam" || $4 == "ProSitePatterns" || $4 == "ProSiteProfiles"' ../$interproscan_results_tsv > interproscan_results_td.tsv
    python3 $corrected_interpro_domains interproscan_results_td.tsv interproscan_results_td.correct.tsv
    cd ..
    mkdir -p superfamily
    cd superfamily
    awk -F'\t' '$4 == "SUPERFAMILY"' ../$interproscan_results_tsv > interproscan_results_superfamily.tsv
    python3 $corrected_interpro_domains interproscan_results_superfamily.tsv interproscan_results_superfamily.correct.tsv
    cd ..
    mkdir -p gene3d
    cd gene3d
    awk -F'\t' '$4 == "Gene3D"' ../$interproscan_results_tsv > interproscan_results_gene3d.tsv
    python3 $corrected_interpro_domains interproscan_results_gene3d.tsv interproscan_results_gene3d.correct.tsv
    cd ..
    python3 $merge_interpro_domains ./td/interproscan_results_td.correct.tsv ./gene3d/interproscan_results_gene3d.correct.tsv ./superfamily/interproscan_results_superfamily.correct.tsv  ${protein_type}_interproscan_results_merged.tsv
    python3 $strip_interpro_file ${protein_type}_interproscan_results_merged.tsv ${protein_type}_interproscan_results_merged.stripped.tsv
}

merge_domain $1 $2