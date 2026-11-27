#!/bin/bash
#PBS -N WGDI_pairs
#PBS -o QsubLog_pairs.log
#PBS -e QsubLog_pairs.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail
THREADS=32

command -v wgdi >/dev/null || { echo "[ERROR] wgdi 不在 PATH"; exit 1; }

# ---------- 定位输入目录 ----------
IN=""
for d in wgdi_input 00_input input 01_input; do
  if [ -s "$d/Mmon.gff" ] && [ -s "$d/Mmon.lens" ] && [ -s "$d/Mmon.pep.fa" ]; then IN="$d"; break; fi
done
[ -n "$IN" ] || { echo "[ERROR] 未找到含 Mmon.gff/.lens/.pep.fa 的输入目录"; ls -la; exit 1; }

BLASTDIR=blast
[ -d "$BLASTDIR" ] || { echo "[ERROR] 未找到 blast 目录"; ls -la; exit 1; }
echo "[INFO] 输入目录: $IN ; blast目录: $BLASTDIR"

PAIRS="Malba_Mmon Matro_Mmon M5801_Mmon Mmac_Mmon Mnot_Mmon Myun_Mmon Mnot_Myun Ahet_Mmon Mmon_Mmon Ahet_Ahet"

# ---------- 从 {A}.all.b7 抽取物种对 blast ----------
mkdir -p 02_pairs/blast
for pair in $PAIRS; do
  a=${pair%%_*}; b=${pair##*_}
  src="$BLASTDIR/${a}.all.b7"
  [ -s "$src" ] || { echo "[ERROR] 缺少 $src"; ls -la $BLASTDIR; exit 1; }
  out="02_pairs/blast/${pair}.blast"
  awk -v p="$b" 'BEGIN{FS=OFS="\t"} $1 !~ /^#/ && index($2,p)==1' "$src" > "$out"
  n=$(wc -l < "$out")
  echo "[OK] $pair : $src -> $out ($n 行)"
  [ "$n" -gt 100 ] || { echo "[ERROR] $pair 抽取行数异常($n)"; head -3 "$src"; exit 1; }
done
nf=$(awk 'NR==1{print NF; exit}' 02_pairs/blast/Malba_Mmon.blast)
echo "[INFO] blast 列数: $nf (应为12)"
[ "$nf" -ge 12 ] || { echo "[ERROR] blast 不是标准 outfmt 6 十二列格式"; exit 1; }

# ---------- 逐对跑 -d / -icl / -bi ----------
for pair in $PAIRS; do
  a=${pair%%_*}; b=${pair##*_}; blast="02_pairs/blast/${pair}.blast"

  echo "===== [$pair] dotplot ====="
  cat > 02_pairs/${pair}.dotplot.conf <<EOF
[dotplot]
blast = $blast
gff1 = $IN/$a.gff
gff2 = $IN/$b.gff
lens1 = $IN/$a.lens
lens2 = $IN/$b.lens
genome1_name = $a
genome2_name = $b
multiple = 1
score = 100
evalue = 1e-5
repeat_number = 10
position = order
positon = order
blast_reverse = false
ancestor_left = none
ancestor_top = none
markersize = 0.5
figsize = 10,10
savefig = 02_pairs/${pair}.dotplot.png
EOF
  wgdi -d 02_pairs/${pair}.dotplot.conf

  echo "===== [$pair] collinearity ====="
  cat > 02_pairs/${pair}.icl.conf <<EOF
[collinearity]
gff1 = $IN/$a.gff
gff2 = $IN/$b.gff
lens1 = $IN/$a.lens
lens2 = $IN/$b.lens
blast = $blast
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
savefile = 02_pairs/${pair}.collinearity.txt
EOF
  wgdi -icl 02_pairs/${pair}.icl.conf

  echo "===== [$pair] blockinfo ====="
  cat > 02_pairs/${pair}.bi.conf <<EOF
[blockinfo]
blast = $blast
gff1 = $IN/$a.gff
gff2 = $IN/$b.gff
lens1 = $IN/$a.lens
lens2 = $IN/$b.lens
collinearity = 02_pairs/${pair}.collinearity.txt
score = 100
evalue = 1e-5
repeat_number = 20
position = order
positon = order
ks = none
ks_col = ks_NG86
savefile = 02_pairs/${pair}.blockinfo.csv
EOF
  wgdi -bi 02_pairs/${pair}.bi.conf
done

echo "===== 02_pairs 完成 ====="
echo "[检查点1] Mnot_Mmon.dotplot.png / Myun_Mmon.dotplot.png : 每条 n=6 染色体应对应 2 条以上 Mmon 染色体"
echo "[检查点2] Ahet_Mmon.dotplot.png : 应呈 2:1 模式"
ls -la 02_pairs/*.png
