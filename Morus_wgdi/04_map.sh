#!/bin/bash
#PBS -N WGDI_map
#PBS -o QsubLog_map.log
#PBS -e QsubLog_map.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail
THREADS=32
SP="Malba Matro M5801 Mmac Mmon Mnot Myun Ahet"

IN=""
for d in wgdi_input 00_input input 01_input; do
  if [ -s "$d/Mmon.gff" ]; then IN="$d"; break; fi
done
[ -n "$IN" ] || { echo "[ERROR] 未找到输入目录"; exit 1; }
[ -s 03_ak/aak.pep.fa ] || { echo "[ERROR] 03_ak 未完成, 缺少 03_ak/aak.pep.fa"; exit 1; }
echo "[INFO] 输入目录: $IN"

mkdir -p 04_blocks 05_map 06_mapping

echo "===== diamond: AAK vs 8物种 ====="
diamond makedb --in 03_ak/aak.pep.fa -d 04_blocks/aak -p $THREADS --quiet
for s in $SP; do
  echo "--- $s vs AAK ---"
  diamond blastp -q $IN/$s.pep.fa -d 04_blocks/aak -o 04_blocks/${s}_aak.blast \
    --outfmt 6 --evalue 1e-5 --max-target-seqs 50 -p $THREADS --quiet
done

for s in $SP; do
  echo "===== [$s vs AAK] dotplot ====="
  cat > 05_map/${s}.dotplot.conf <<EOF
[dotplot]
blast = 04_blocks/${s}_aak.blast
gff1 = $IN/$s.gff
gff2 = 03_ak/aak.gff
lens1 = $IN/$s.lens
lens2 = 03_ak/aak.lens
genome1_name = $s
genome2_name = AAK
multiple = 1
score = 100
evalue = 1e-5
repeat_number = 10
position = order
positon = order
blast_reverse = false
ancestor_left = none
ancestor_top = 03_ak/AncMorus.ancestor.txt
markersize = 0.5
figsize = 10,10
savefig = 05_map/${s}_aak.dotplot.png
EOF
  wgdi -d 05_map/${s}.dotplot.conf

  echo "===== [$s vs AAK] collinearity ====="
  cat > 05_map/${s}.icl.conf <<EOF
[collinearity]
gff1 = $IN/$s.gff
gff2 = 03_ak/aak.gff
lens1 = $IN/$s.lens
lens2 = 03_ak/aak.lens
blast = 04_blocks/${s}_aak.blast
blast_reverse = false
comparison = genomes
multiple = 1
process = $THREADS
evalue = 1e-5
score = 100
grading = 50,40,25
mg = 40,40
pvalue = 1
repeat_number = 20
position = order
positon = order
savefile = 05_map/${s}_aak.collinearity.txt
EOF
  wgdi -icl 05_map/${s}.icl.conf

  echo "===== [$s vs AAK] blockinfo ====="
  cat > 05_map/${s}.bi.conf <<EOF
[blockinfo]
blast = 04_blocks/${s}_aak.blast
gff1 = $IN/$s.gff
gff2 = 03_ak/aak.gff
lens1 = $IN/$s.lens
lens2 = 03_ak/aak.lens
collinearity = 05_map/${s}_aak.collinearity.txt
score = 100
evalue = 1e-5
repeat_number = 20
position = order
positon = order
ks = none
ks_col = ks_NG86
savefile = 05_map/${s}_aak.blockinfo.csv
EOF
  wgdi -bi 05_map/${s}.bi.conf

  echo "===== [$s] karyotype mapping ====="
  cat > 05_map/${s}.km.conf <<EOF
[karyotype_mapping]
blast = 04_blocks/${s}_aak.blast
blast_reverse = false
gff1 = $IN/$s.gff
gff2 = 03_ak/aak.gff
score = 100
evalue = 1e-5
repeat_number = 20
position = order
positon = order
ancestor_top = 03_ak/AncMorus.ancestor.txt
the_other_lens = $IN/$s.lens
blockinfo = 05_map/${s}_aak.blockinfo.csv
blockinfo_reverse = false
block_length = 5
limit_length = 5
the_other_ancestor_file = 06_mapping/${s}.ancestor.txt
EOF
  wgdi -km 05_map/${s}.km.conf
done

echo "===== 04_map 完成 ====="
echo "[检查点] 06_mapping/Mmon.ancestor.txt 应约14行(每条染色体一段同色); Mnot/Myun 应为多段多色"
for s in $SP; do echo -n "$s: "; wc -l < 06_mapping/${s}.ancestor.txt; done
