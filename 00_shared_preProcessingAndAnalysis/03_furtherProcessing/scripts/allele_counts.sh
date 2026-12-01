#!/usr/bin/env bash
# allele_counts.sh  Per-population allele counts at every site of the mac1_R95 set
# -----------------------------------------------------------------------------
# Split out of 05_selection/scripts/sweepfinder.sh in the 2026-10 reorganization
# (REORG_PROTOCOL.md): the table it produces, <pop>/all_sites_ac.tsv, is read by
# FOUR consumers in three branches -- SweepFinder2 (05_selection), the neutral
# non-coding site list and the folded SFS (00_shared/03_furtherProcessing), and
# the fsc2 allele counts (06_simulations). A basal product cannot live inside a
# terminal branch, so it is computed here and every consumer reads it from here.
#
# NOTE (found during the split): the old sweepfinder.sh computed this table in
# its WSL staging dir but never copied it back; the copies under
# 05_selection/out/sweepfinder/<pop>/ (2026-08-11) were placed there by hand. This
# script is now the reproducible producer. Output format is unchanged:
#   CHROM  POS  AC  AN   (tab-separated, no header; all contigs incl. ScKx7SY_*)
#
# Dataset: 02_populations/populations_mac1_R95_all192/populations.snps.vcf
#   (mac>=1, R>=95%, NO maf filter -- keeps the low-frequency SFS tail).
# Populations: Italy, Australia, USA (popmap_countries_Aus_USA_Italy.txt).
#
# Run from WSL with cwd = the repo root:
#   wsl bash -c "cd /mnt/d/Lican/uni/Doctorado/Workspace/Onthophagus && \
#     bash 00_shared_preProcessingAndAnalysis/03_furtherProcessing/scripts/allele_counts.sh"
#
# PERFORMANCE: /mnt/d is slow through the WSL 9P bridge; the VCF is staged once
# on the native WSL disk (/home/lican/ot_sweepfinder, shared with sweepfinder.sh)
# and only the per-population tables are copied back. Guarded: re-running is
# cheap if the tables already exist.

set -euo pipefail

SH=00_shared_preProcessingAndAnalysis
VCF=${SH}/02_populations/populations_mac1_R95_all192/populations.snps.vcf
POPMAP=${SH}/01_data/popmaps/popmap_countries.txt
# Spain/France added 2026-10-13 (multi-metric selection WP: CLR for the native
# range). Existing Italy/Australia/USA tables are guarded and not recomputed.
POPS="Italy Australia USA Spain France"
OUT=${SH}/03_furtherProcessing/allele_counts
# OT_AC_SET=demes9 (BayPass, D10): the same tables per deme, from popmap_demes9.txt,
# into allele_counts_demes9/. The X is rebuilt by x_haploid_counts.R with the same env.
if [ "${OT_AC_SET:-countries}" = "demes9" ]; then
    POPMAP=${SH}/01_data/popmaps/popmap_demes9.txt
    POPS="Spain France Italy Australia_West Australia_East Australia_Canberra USA_Florida USA_east USA_midWest"
    OUT=${SH}/03_furtherProcessing/allele_counts_demes9
fi
# OT_AC_SET=demes9b (BayPass deme-set check, D14): Italy split in two coancestry clusters (RADpainter),
# Australia as East vs West+Canberra; popmap_demes9b.txt, into allele_counts_demes9b/.
if [ "${OT_AC_SET:-countries}" = "demes9b" ]; then
    POPMAP=${SH}/01_data/popmaps/popmap_demes9b.txt
    POPS="Spain France Italy_A Italy_B Australia_East Australia_WestCanberra USA_Florida USA_east USA_midWest"
    OUT=${SH}/03_furtherProcessing/allele_counts_demes9b
fi
# OT_AC_SET=sitesNA (GEA within North America, D10): one table per North American
# sampling site (popmap_sites.txt) with >= 8 individuals; Blackville (n = 2) and
# Piscataway (n = 1) are dropped. Into allele_counts_sitesNA/.
if [ "${OT_AC_SET:-countries}" = "sitesNA" ]; then
    POPMAP=${SH}/01_data/popmaps/popmap_sites.txt
    POPS="UF_Santa_Fe_River_Ranch Whitehall_Athens Goldsboro Mapleview_farm_27278 Warwick Knoxville Murray Morgantown Marble_Hill_Farm_47403 Adrian"
    OUT=${SH}/03_furtherProcessing/allele_counts_sitesNA
fi

STAGE=/home/lican/ot_sweepfinder     # native WSL fs (NOT /tmp: tmpfs, wiped on VM idle)
STAGE_VCF="${STAGE}/populations.snps.vcf"
mkdir -p "${OUT}" "${STAGE}"

# Stage the VCF on native WSL fs (skip if already staged)
if [ ! -f "${STAGE_VCF}" ]; then
    echo "Staging VCF to native WSL filesystem (one-time; slow /mnt/d read)..."
    cp "${VCF}" "${STAGE_VCF}"
fi
# Sort (Stacks output is NOT coordinate-sorted), compress + index
if [ ! -f "${STAGE_VCF}.gz" ]; then
    mkdir -p "${STAGE}/sort_tmp"
    bcftools sort -T "${STAGE}/sort_tmp" -Oz -o "${STAGE_VCF}.gz" "${STAGE_VCF}"
    rm -rf "${STAGE}/sort_tmp"
fi
[ -f "${STAGE_VCF}.gz.tbi" ] || tabix -p vcf "${STAGE_VCF}.gz"

# Per-population sample lists. 00_shared_preProcessingAndAnalysis/01_data/popmaps are CRLF (Windows-authored): strip \r
# before matching, or "Italy" != "Italy\r" and bcftools -S gets an empty list.
for POP in ${POPS}; do
    awk -F'\t' -v p="${POP}" '{gsub("\r","",$2)} $2==p {print $1}' "${POPMAP}" > "${STAGE}/samples_${POP}.txt"
    echo "${POP}: $(wc -l < "${STAGE}/samples_${POP}.txt") samples"
done

# Single pass over the WHOLE VCF per population (all contigs).
for POP in ${POPS}; do
    mkdir -p "${STAGE}/${POP}" "${OUT}/${POP}"
    ALLFREQ="${STAGE}/${POP}/all_sites_ac.tsv"
    if [ ! -f "${OUT}/${POP}/all_sites_ac.tsv" ]; then
        if [ ! -f "${ALLFREQ}" ]; then
            bcftools view -S "${STAGE}/samples_${POP}.txt" --force-samples -Ou "${STAGE_VCF}.gz" | \
                bcftools +fill-tags -Ou -- -t AC,AN | \
                bcftools query -f '%CHROM\t%POS\t%INFO/AC\t%INFO/AN\n' > "${ALLFREQ}"
        fi
        cp "${ALLFREQ}" "${OUT}/${POP}/all_sites_ac.tsv"
    fi
    echo "  [${POP}] $(wc -l < "${OUT}/${POP}/all_sites_ac.tsv") sites -> ${OUT}/${POP}/all_sites_ac.tsv"
done

# The X (chr8, D6): these tables count every sample as diploid, which is wrong
# for males. Extract chr8 alone so x_haploid_counts.R (R, Windows) can rebuild
# its counts with haploid males from a small file.
CHR8=${SH}/03_furtherProcessing/allele_counts/chr8_mac1.vcf   # one copy, shared by every set
[ -f "${CHR8}" ] || bcftools view -r chr8 "${STAGE_VCF}.gz" > "${CHR8}"
echo "allele_counts.sh done"
