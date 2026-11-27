#!/bin/bash
#PBS -N 06_fusion
#PBS -o QsubLog_06_fusion.log
#PBS -e QsubLog_06_fusion.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail


THREADS=32
# Mnot 放最前（阳性对照），Myun 其次（共享融合检验），其余为阴性对照
SP="Mnot Myun Malba Matro M5801 Mmac Mmon Ahet"

IN=""
for d in wgdi_input 00_input input 01_input; do
  if [ -d "$d" ]; then IN="$d"; break; fi
done
[ -n "$IN" ] || { echo "[ERROR] 未找到输入目录（wgdi_input 等）"; ls -la; exit 1; }
[ -s 06_mapping/Mnot.ancestor.txt ] || { echo "[ERROR] 缺 06_mapping/Mnot.ancestor.txt，请先跑 04_map.sh"; exit 1; }
echo "[INFO] 输入目录: $IN"

mkdir -p 08_fusion/conf 08_fusion/blast

########################################
# 1. 从 Mnot 祖先映射生成融合断点文件（主块过滤版，>=100 基因）
#    输出 4 列：chr, 断点(基因序), window, 标记
########################################
python3 - <<'EOF'
MIN_SEG = 100
rows = [l.rstrip('\n').split('\t') for l in open('06_mapping/Mnot.ancestor.txt') if l.strip()]
chrs = {}
for r in rows:
    chrs.setdefault(r[0], []).append((int(r[1]), int(r[2]), r[3], r[4]))  # start,end,color,class

fus, det, n = [], [], 0
for c in sorted(chrs):
    # 合并相邻同类段
    mg = []
    for s, e, col, k in sorted(chrs[c]):
        if mg and mg[-1][2] == k: mg[-1][1] = e
        else: mg.append([s, e, k, col])
    # 仅保留主块（>=MIN_SEG 基因）
    mj = [m for m in mg if m[1] - m[0] + 1 >= MIN_SEG]
    # 再次合并相邻同类
    mm = []
    for s, e, k, col in mj:
        if mm and mm[-1][2] == k: mm[-1][1] = e
        else: mm.append([s, e, k, col])
    for s, e, k, col in mm:
        det.append(f"{c}\t{s}\t{e}\t{col}\t{k}\t{e-s+1}")
    for i in range(1, len(mm)):
        n += 1
        fus.append(f"{c}\t{mm[i][0]}\t50\tFUS{n}")   # chr, 断点(基因序), window=50, 标记

open('08_fusion/Mnot.fusions.txt', 'w').write('\n'.join(fus) + '\n')
open('08_fusion/Mnot.fusions.detail.tsv', 'w').write(
    'chr\tstart\tend\tcolor\tclass\tgenes\n' + '\n'.join(det) + '\n')
print(f"[OK] {n} 个主融合断点 -> 08_fusion/Mnot.fusions.txt")
print("[INFO] Mnot 主块组成：")
print('\n'.join(det))
EOF

NFUS=$(wc -l < 08_fusion/Mnot.fusions.txt)
echo "[INFO] 融合断点数: $NFUS（预期 9 左右：8 个共享融合 + Chr6 末端 Anc11 小片段）"

########################################
# 2. 构建融合位点数据库 fusdb（-fpd 为追加模式，重跑前必须删旧文件）
########################################
rm -f 08_fusion/fusdb.gff 08_fusion/fusdb.lens 08_fusion/fusdb.pep.fa 08_fusion/fusdb.ancestor.txt

cat > 08_fusion/conf/fpd.conf <<EOF
[fusion_positions_database]
pep = $IN/Mnot.pep.fa
gff = $IN/Mnot.gff
fusion_positions = 08_fusion/Mnot.fusions.txt
ancestor_gff = 08_fusion/fusdb.gff
ancestor_lens = 08_fusion/fusdb.lens
ancestor_pep = 08_fusion/fusdb.pep.fa
ancestor_file = 08_fusion/fusdb.ancestor.txt
EOF

wgdi -fpd 08_fusion/conf/fpd.conf

# QC：fusdb.lens 每断点 1 行；ancestor_file 每断点 2 行（red/blue 两臂）
NLENS=$(wc -l < 08_fusion/fusdb.lens)
NANC=$(wc -l < 08_fusion/fusdb.ancestor.txt)
[ "$NLENS" -eq "$NFUS" ] || { echo "[ERROR] fusdb.lens 行数($NLENS) != 断点数($NFUS)"; exit 1; }
[ "$NANC" -eq "$((NFUS*2))" ] || { echo "[ERROR] fusdb.ancestor.txt 行数($NANC) != 2×断点数"; exit 1; }
echo "[OK] fusdb 构建完成：$NFUS 条伪染色体"

diamond makedb --in 08_fusion/fusdb.pep.fa -d 08_fusion/fusdb -p $THREADS --quiet
echo "[OK] fusdb diamond 库完成"

########################################
# 3. 逐物种：blastp vs fusdb -> -icl -> -bi -> -fd
########################################
for s in $SP; do
  echo "===================== $s vs fusdb ====================="

  diamond blastp -q $IN/$s.pep.fa -d 08_fusion/fusdb \
    -o 08_fusion/blast/${s}_fusdb.blast --outfmt 6 \
    --evalue 1e-5 --max-target-seqs 50 -p $THREADS --quiet
  NROW=$(wc -l < 08_fusion/blast/${s}_fusdb.blast)
  [ "$NROW" -gt 100 ] || { echo "[ERROR] $s vs fusdb blast 仅 $NROW 行"; exit 1; }

  cat > 08_fusion/conf/${s}.icl.conf <<EOF
[collinearity]
blast = 08_fusion/blast/${s}_fusdb.blast
gff1 = $IN/$s.gff
gff2 = 08_fusion/fusdb.gff
lens1 = $IN/$s.lens
lens2 = 08_fusion/fusdb.lens
score = 100
evalue = 1e-5
repeat_number = 20
blast_reverse = false
grading = 50,40,25
process = $THREADS
comparison = genomes
savefile = 08_fusion/${s}_fusdb.collinearity.txt
EOF
  wgdi -icl 08_fusion/conf/${s}.icl.conf

  cat > 08_fusion/conf/${s}.bi.conf <<EOF
[blockinfo]
lens1 = $IN/$s.lens
lens2 = 08_fusion/fusdb.lens
gff1 = $IN/$s.gff
gff2 = 08_fusion/fusdb.gff
blast = 08_fusion/blast/${s}_fusdb.blast
collinearity = 08_fusion/${s}_fusdb.collinearity.txt
score = 100
evalue = 1e-5
repeat_number = 20
blast_reverse = false
position = order
positon = order
ks = none
ks_col = ks_NG86
savefile = 08_fusion/${s}_fusdb.blockinfo.csv
EOF
  wgdi -bi 08_fusion/conf/${s}.bi.conf

  cat > 08_fusion/conf/${s}.fd.conf <<EOF
[fusions_detection]
blockinfo = 08_fusion/${s}_fusdb.blockinfo.csv
ancestor = 08_fusion/fusdb.ancestor.txt
min_genes_per_side = 5
density = 0.3
filtered_blockinfo = 08_fusion/${s}.filtered.csv
EOF
  wgdi -fd 08_fusion/conf/${s}.fd.conf 2>&1 | tee 08_fusion/${s}.fd.log
done

########################################
# 4. 汇总
########################################
echo ""
echo "===== 各物种共享融合断点汇总 ====="
for s in $SP; do
  echo "----- $s -----"
  if grep -q "The following are the shared" 08_fusion/${s}.fd.log; then
    grep -A$((NFUS+5)) "The following are the shared" 08_fusion/${s}.fd.log
  else
    echo "No shared fusion breakpoints detected"
  fi
done
echo ""
echo "[DONE] 06_fusion 完成。结果：08_fusion/*.fd.log，断点组成：08_fusion/Mnot.fusions.detail.tsv"
