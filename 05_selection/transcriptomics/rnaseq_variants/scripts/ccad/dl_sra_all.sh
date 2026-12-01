#!/bin/bash
# dl_sra_all.sh  download the .sra of every PRJNA594858 run in runs.tsv (72) that is not already in sra/
# (the 26 of runs_sel.tsv were fetched by dl_sra.sh). Run on the login node with nohup:
#   cd ~/ccad_jobs/ot_rnaseq_it && nohup bash dl_sra_all.sh > logs/dl_all.log 2>&1 &
cd ~/ccad_jobs/ot_rnaseq_it
mkdir -p sra
tail -n +2 runs.tsv | cut -f1 | while read r; do [ -s sra/$r.sra ] || echo $r; done |
  xargs -P 4 -I{} sh -c 'curl -s --retry 5 -C - -o sra/{}.sra https://sra-pub-run-odp.s3.amazonaws.com/sra/{}/{} && echo OK {} || echo FAIL {}'
echo "sra files: $(ls sra/*.sra | wc -l)"
echo DONE
