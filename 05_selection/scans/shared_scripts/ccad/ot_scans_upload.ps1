# ot_scans_upload.ps1  Stage the harmonized-scan inputs on Serafín (~/ccad_jobs/ot_scans/)
# Run from the repo root in PowerShell, after clr_inputs.R has written the grids and
# sites_keep for every sigma. Remote dir mirrors the repo root so the R scripts run
# unchanged. Uses the strict-ACL key copy (~/.ssh/ccad_ed25519_win).
#   powershell -File 05_selection/scans/shared_scripts/ccad/ot_scans_upload.ps1
$ErrorActionPreference = "Stop"
$key  = "$HOME\.ssh\ccad_ed25519_win"
$host_ = "limartinez@serafin.ccad.unc.edu.ar"
$main = "D:\Lican\uni\Doctorado\Workspace\Onthophagus"           # ignored data live in the main checkout
$st   = Join-Path $env:TEMP "ot_scans_stage"
if (Test-Path $st) { Remove-Item -Recurse -Force $st }
New-Item -ItemType Directory $st | Out-Null

$gs = "05_selection/scans"
$items = @(
  "project_tools/config.R",
  "$gs/shared_scripts", "$gs/shared_files/grids",
  "$gs/other_metrics/ld/scripts", "$gs/other_metrics/clr/scripts", "$gs/other_metrics/dcms/scripts",
  "$gs/other_metrics/clr/files/sites_keep_maskLowComp.tsv",
  "$gs/other_metrics/clr/files/grid_sigma10", "$gs/other_metrics/clr/files/grid_sigma25", "$gs/other_metrics/clr/files/grid_sigma50", "$gs/other_metrics/clr/files/grid_sigma100",
  "00_shared_preProcessingAndAnalysis/01_data/popmaps/popmap_countries.txt",
  "00_shared_preProcessingAndAnalysis/03_furtherProcessing/repeat_mask/snp_repeat_flags_mac1.tsv",
  "00_shared_preProcessingAndAnalysis/03_furtherProcessing/repeat_mask/snp_repeat_flags_maf5.tsv",
  "01_samples/chr5_sex_check/files/ind_het_chr5.tsv")
foreach ($i in $items) {
  $d = Join-Path $st (Split-Path $i -Parent); New-Item -ItemType Directory -Force $d | Out-Null
  Copy-Item -Recurse $i $d
}
foreach ($p in "Spain","France","Italy","Australia","USA") {
  $d = Join-Path $st "00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts/$p"
  New-Item -ItemType Directory -Force $d | Out-Null
  Copy-Item "00_shared_preProcessingAndAnalysis/03_furtherProcessing/allele_counts/$p/*_ac.tsv" $d
}
# maf5 VCF for LD (294 MB; gzip on the way)
$v = Join-Path $st "00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192"
New-Item -ItemType Directory -Force $v | Out-Null
Copy-Item "$main/00_shared_preProcessingAndAnalysis/02_populations/populations_maf5_R95_all192/populations.snps.vcf" $v
# staged FreqFiles (Xhap_no5) from WSL
$wst = (wsl wslpath -a ($st -replace '\\','/')).Trim()
wsl bash -c "mkdir -p '$wst/stagein' && cd /home/lican/ot_sweepfinder/Xhap_no5 && for p in Spain France Italy Australia USA; do mkdir -p '$wst/stagein/'`$p && cp `$p/freq_*.txt '$wst/stagein/'`$p/; done"
Copy-Item "$gs/shared_scripts/ccad/ot_scans.slurm" $st

$tar = Join-Path $env:TEMP "ot_scans.tgz"
tar -czf $tar -C $st .
"tarball: {0:N0} MB" -f ((Get-Item $tar).Length / 1MB)
ssh -i $key -o BatchMode=yes $host_ "mkdir -p ~/ccad_jobs/ot_scans"
scp -i $key -o BatchMode=yes $tar "${host_}:ccad_jobs/ot_scans/"
ssh -i $key -o BatchMode=yes $host_ "cd ~/ccad_jobs/ot_scans && tar -xzf ot_scans.tgz && rm ot_scans.tgz && find . -name '*.sh' -o -name '*.slurm' | xargs sed -i 's/\r$//' && ls"
