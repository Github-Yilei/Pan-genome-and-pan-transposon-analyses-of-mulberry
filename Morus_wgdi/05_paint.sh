#!/bin/bash
#PBS -N WGDI_paint
#PBS -o QsubLog_paint.log
#PBS -e QsubLog_paint.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail
SP="Malba Matro M5801 Mmac Mmon Mnot Myun Ahet"

mkdir -p 07_paint

for fmt in png pdf; do
  cat > 07_paint/AAK.k.conf <<EOF
[karyotype]
ancestor = 03_ak/AncMorus.ancestor.txt
width = 0.5
figsize = 10,6.18
savefig = 07_paint/AAK.karyotype.$fmt
EOF
  wgdi -k 07_paint/AAK.k.conf
done

for s in $SP; do
  [ -s 06_mapping/${s}.ancestor.txt ] || { echo "[ERROR] 缺 06_mapping/${s}.ancestor.txt, 请先跑04"; exit 1; }
  for fmt in png pdf; do
    cat > 07_paint/${s}.k.conf <<EOF
[karyotype]
ancestor = 06_mapping/${s}.ancestor.txt
width = 0.5
figsize = 10,6.18
savefig = 07_paint/${s}.karyotype.$fmt
EOF
    wgdi -k 07_paint/${s}.k.conf
  done
done

echo "===== 05_paint 完成 ====="
ls -la 07_paint/
