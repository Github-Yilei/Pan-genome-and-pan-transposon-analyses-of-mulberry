#!/bin/bash
#PBS -N WGDI_blast
#PBS -o QsubLog_blast.log
#PBS -e QsubLog_blast.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail
THREADS=32
SP="Malba Matro M5801 Mmac Mmon Mnot Myun Ahet"

command -v diamond >/dev/null || { echo "[ERROR] diamond 不在 PATH"; exit 1; }

IN=""
for d in wgdi_input 00_input input 01_input; do
  if [ -s "$d/Mmon.gff" ] && [ -s "$d/Mmon.lens" ] && [ -s "$d/Mmon.pep.fa" ]; then IN="$d"; break; fi
done
[ -n "$IN" ] || { echo "[ERROR] 未找到含 Mmon.gff/.lens/.pep.fa 的输入目录"; ls -la; exit 1; }
echo "[INFO] 输入目录: $IN"

mkdir -p blast

# ---------- 合并全部蛋白(基因ID带物种前缀, 全局唯一) ----------
echo "===== 合并蛋白序列 ====="
cat $(for s in $SP; do echo $IN/$s.pep.fa; done) > blast/all.pep.fa
total=$(grep -c '>' blast/all.pep.fa)
echo "[QC] all.pep.fa 序列数: $total"
for s in $SP; do
  n=$(grep -c '>' $IN/$s.pep.fa)
  echo "  $s: $n"
done

# ---------- 建 diamond 库 ----------
echo "===== diamond makedb ====="
diamond makedb --in blast/all.pep.fa -d blast/all.dmnd -p $THREADS --quiet

# ---------- 每个物种对总库比对 ----------
for s in $SP; do
  echo "===== blastp: $s vs all ====="
  diamond blastp -q $IN/$s.pep.fa -d blast/all.dmnd -o blast/$s.all.b7 \
    --outfmt 6 --evalue 1e-5 --max-target-seqs 50 -p $THREADS --quiet
  n=$(wc -l < blast/$s.all.b7)
  echo "[QC] blast/$s.all.b7 : $n 行"
  [ "$n" -gt 1000 ] || { echo "[ERROR] $s 比对结果行数异常($n)"; exit 1; }
done

echo "===== 01_blast 完成 ====="
nf=$(awk 'NR==1{print NF; exit}' blast/Mmon.all.b7)
echo "[INFO] blast 列数: $nf (应为12)"
[ "$nf" -ge 12 ] || { echo "[ERROR] blast 不是标准 outfmt 6 十二列格式"; exit 1; }
ls -la blast/
