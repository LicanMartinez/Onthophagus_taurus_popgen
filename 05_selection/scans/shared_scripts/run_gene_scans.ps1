# run_gene_scans.ps1  D8-genes chain, local, serial (detached runner; logs in scans/shared_files/logs/local_genes)
# Usage: powershell -File run_gene_scans.ps1 [-Sigmas 10,25,50,100]
param([int[]]$Sigmas = @(10, 25, 50, 100))
$ErrorActionPreference = "Continue"
Set-Location "D:\Lican\uni\Doctorado\Workspace\Onthophagus"
$RS = "C:\Program Files\R\R-4.3.1\bin\Rscript.exe"
$GS = "05_selection/scans"
$L = "05_selection/scans/shared_files/logs/local_genes"; New-Item -ItemType Directory -Force $L | Out-Null
function run($name, $script, $envs) {
  foreach ($k in $envs.Keys) { Set-Item "env:$k" $envs[$k] }
  $t = Get-Date; "$(Get-Date -f s) START $name" | Add-Content "$L/runner.log"
  & $RS $script *> "$L/$name.log"
  "$(Get-Date -f s) END   $name exit=$LASTEXITCODE ($([int]((Get-Date)-$t).TotalMinutes) min)" | Add-Content "$L/runner.log"
  foreach ($k in $envs.Keys) { Remove-Item "env:$k" }
}
foreach ($s in $Sigmas) {
  $e = @{ OT_UNIT = "gene"; OT_SIGMA = "$s" }
  run "af_sigma$s"  "$GS/shared_scripts/af_scan.R" $e
  run "ld_sigma$s"  "$GS/other_metrics/ld/scripts/ld_scan.R" $e
  run "clr_sigma$s" "$GS/other_metrics/clr/scripts/clr_collect.R" $e
  run "manh_sigma$s" "$GS/shared_scripts/plot_manhattans.R" $e
  foreach ($c in "fst,pbs,pi,clr,ld", "fst,pbs") { foreach ($c5 in "0", "1") {
    $e2 = @{ OT_UNIT = "gene"; OT_SIGMA = "$s"; OT_DCMS_COMPS = $c; OT_CHR5_SEP = $c5 }
    run ("dcms_" + $c.Replace(",", "_") + "_sigma$s" + "_chr5sep$c5") "$GS/other_metrics/dcms/scripts/dcms.R" $e2 } }
}
"$(Get-Date -f s) ALL DONE" | Add-Content "$L/runner.log"
