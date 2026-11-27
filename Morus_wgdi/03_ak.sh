#!/bin/bash
#PBS -N WGDI_ak
#PBS -o QsubLog_ak.log
#PBS -e QsubLog_ak.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail

IN=""
for d in wgdi_input 00_input input 01_input; do
  if [ -s "$d/Mmon.gff" ] && [ -s "$d/Mmon.lens" ] && [ -s "$d/Mmon.pep.fa" ]; then IN="$d"; break; fi
done
[ -n "$IN" ] || { echo "[ERROR] 未找到输入目录"; exit 1; }
export IN
echo "[INFO] 输入目录: $IN"

mkdir -p 03_ak

# ---------- proto 文件: Mmon 14条染色体 = 14条祖先染色体 ----------
# 格式: 染色体  起始order  终止order  颜色  祖先染色体编号(1~14互不相同)
python3 - <<'PYEOF'
import csv, os
IN = os.environ['IN']
rows = [r for r in csv.reader(open(f'{IN}/Mmon.lens'), delimiter='\t') if r and not r[0].startswith('#')]
colors = ["RoyalBlue","red","#99CC00","deepskyblue","#339966","#FFCC00","fuchsia",
          "orange","purple","#009999","#66CCFF","#CC6600","#336633","#CC3399"]
assert len(rows) == 14, f"Mmon 应为14条染色体, 实际读到 {len(rows)} 行"
with open('03_ak/AncMorus.proto.txt', 'w') as o:
    for i, r in enumerate(rows, 1):
        o.write(f"{r[0]}\t1\t{r[2]}\t{colors[i-1]}\t{i}\n")
print("[QC] proto 行数:", len(rows))
PYEOF
cat 03_ak/AncMorus.proto.txt

# ---------- -ak 抽取祖先基因集 ----------
cat > 03_ak/ak.conf <<EOF
[ancestral_karyotype]
gff = $IN/Mmon.gff
pep_file = $IN/Mmon.pep.fa
ancestor = 03_ak/AncMorus.proto.txt
mark = aak
ancestor_gff = 03_ak/aak.gff
ancestor_lens = 03_ak/aak.lens
ancestor_pep = 03_ak/aak.pep.fa
ancestor_file = 03_ak/AncMorus.ancestor.txt
EOF
wgdi -ak 03_ak/ak.conf

echo "===== 03_ak 完成 ====="
echo "[检查点] aak.lens 和 AncMorus.ancestor.txt 应各为 14 行; aak.pep.fa 序列数应接近 Mmon 蛋白数"
wc -l 03_ak/aak.gff 03_ak/aak.lens 03_ak/AncMorus.ancestor.txt
grep -c '>' 03_ak/aak.pep.fa
