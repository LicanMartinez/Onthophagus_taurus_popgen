set -euo pipefail
eval "$($HOME/miniforge3/bin/conda shell.bash hook)"; conda activate bioinfo
cd ~/ccad_jobs/ot_gone19b; S=src; P=prep; T=$(mktemp -d)
awk -v chroms="chr1 chr2 chr3 chr5 Schr6 chr7 chr8 chr10 chr11" 'BEGIN{n=split(chroms,a," ");for(i=1;i<=n;i++)k[a[i]]=1} $1 in k && $2!="" {print $2}' $S/populations.plink.map > $T/target.txt
awk '{print $1"\t"$2}' $S/populations.plink.ped > $T/fid_iid.txt
for POP in Australia USA; do
  sed 's/\r$//' $S/samples_$POP.txt | awk NF > $T/ids
  awk -v idf=$T/ids 'BEGIN{while((getline l<idf)>0)w[l]=1} $2 in w{print $1" "$2}' $T/fid_iid.txt > $T/keep_$POP
  echo "$POP: $(wc -l < $T/keep_$POP) diploids"
  plink --file $S/populations.plink --keep $T/keep_$POP --extract $T/target.txt --exclude range $S/17_genic_ranges.txt --maf 1e-8 --allow-extra-chr --allow-no-sex --recode --out $T/$POP > $T/$POP.log 2>&1
  awk 'NR==FNR{if(!($1 in s))s[$1]=++k;next}{$1=s[$1];print $1"\t"$2"\t"$3"\t"$4}' $T/$POP.map $T/$POP.map > $P/$POP.map
  awk '{$1=1;$2="IND" NR;$5=1;print}' $T/$POP.ped > $P/$POP.ped
  echo "$POP: $(wc -l < $P/$POP.map) SNPs, chr $(cut -f1 $P/$POP.map | sort -un | tr '\n' ' ')"
done
