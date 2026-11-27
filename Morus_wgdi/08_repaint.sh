#!/bin/bash
#PBS -N 09_repaint
#PBS -o QsubLog_09_repaint.log
#PBS -e QsubLog_09_repaint.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

# 09_repaint.sh — 出版级核型描绘图重画
# 输入: 06_mapping/{sp}.ancestor.txt (5列: chr, start_order, end_order, color, ancestor_class)
# 输出: 09_repaint/{sp}.repaint.png
# 处理: 相邻同类合并 -> 过滤 <MIN_SEG 基因碎段 -> 再合并 -> 间隙按中点划归相邻主段
# 配色: 固定 hex (解决 RoyalBlue 渲染发白问题)

source activate OrthoIndex_env
set -euo pipefail

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi

export MIN_SEG=100
export OUT=09_repaint
mkdir -p "$OUT"

python3 <<'PYEOF'
import os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

MIN_SEG = int(os.environ['MIN_SEG'])
OUT = os.environ['OUT']

SPECIES = ['AAK', 'Mnot', 'Myun', 'Malba', 'Matro', 'M5801', 'Mmac', 'Mmon', 'Ahet']

# 固定 hex 配色（替换 WGDI 默认色；Anc1 用深蓝替代发白的 RoyalBlue）
HEX = {
    1:  '#2166AC', 2:  '#762A83', 3:  '#A6D854', 4:  '#00BFFF',
    5:  '#F4A582', 6:  '#FFD92F', 7:  '#E7298A', 8:  '#E78A00',
    9:  '#6A3D9A', 10: '#009999', 11: '#66CCFF', 12: '#CC6600',
    13: '#336633', 14: '#B2182B',
}
FALLBACK = '#999999'


def find_file(sp):
    for d in ('06_mapping', '05_paint', '07_paint'):
        p = os.path.join(d, f'{sp}.ancestor.txt')
        if os.path.isfile(p):
            return p
    return None


def read_mapping(path):
    """返回 {chr: [(start, end, class), ...]}，保持文件顺序。"""
    data = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            f = line.split('\t')
            if len(f) < 5:
                f = line.split()
            chrom, a, b, cls = f[0], int(f[1]), int(f[2]), int(f[4])
            data.setdefault(chrom, []).append([a, b, cls])
    for chrom in data:
        data[chrom].sort()
    return data


def merge_adj(segs, check_coord=True):
    # check_coord=True: 仅坐标相邻才合并（第一步，保守）
    # check_coord=False: 过滤碎段后忽略间隙，同类即合（第二步）
    out = []
    for a, b, c in segs:
        if out and out[-1][2] == c and (not check_coord or a <= out[-1][1] + 1):
            out[-1][1] = b
        else:
            out.append([a, b, c])
    return out


def process_chr(segs):
    """合并 -> 过滤碎段 -> 再合并(忽略间隙) -> 重划边界覆盖整条染色体。"""
    m = merge_adj(segs)
    big = [s for s in m if s[1] - s[0] + 1 >= MIN_SEG]
    if not big:                       # 极端情况：整条都很碎，保留最大段
        big = [max(m, key=lambda s: s[1] - s[0])]
    m2 = merge_adj(big, check_coord=False)
    chrmax = max(s[1] for s in segs)
    n = len(m2)
    out = []
    for i, (a, b, c) in enumerate(m2):
        na = 1 if i == 0 else (m2[i - 1][1] + a) // 2 + 1
        nb = chrmax if i == n - 1 else (b + m2[i + 1][0]) // 2
        out.append((na, nb, c))
    return out, chrmax


def chr_key(c):
    return (0, int(c[3:])) if c.startswith('Chr') and c[3:].isdigit() else (1, c)


def plot_species(sp, data):
    chroms = sorted(data, key=chr_key)
    n = len(chroms)
    fig_w = max(8, 0.85 * n)
    fig, ax = plt.subplots(figsize=(fig_w, 7))
    bar_w, gap = 0.62, 1.0
    ymax = max(process_chr(data[c])[1] for c in chroms)

    summary = []
    for i, chrom in enumerate(chroms):
        segs, chrmax = process_chr(data[chrom])
        x = i * (bar_w + gap)
        summary.append(f'{chrom}:{len(segs)}seg')
        for na, nb, cls in segs:
            color = HEX.get(cls, FALLBACK)
            ax.add_patch(Rectangle((x - bar_w / 2, na - 1), bar_w, nb - na + 1,
                                   facecolor=color, edgecolor='white', lw=0.6,
                                   zorder=2))
            # 段内标注祖先染色体编号（太短的段不标）
            if (nb - na + 1) >= 0.06 * ymax:
                ax.text(x, (na - 1 + nb) / 2, f'Anc{cls}', ha='center',
                        va='center', fontsize=8, color='black', zorder=3)
        ax.text(x, -0.03 * ymax, chrom, ha='center', va='top', fontsize=9)

    ax.set_xlim(-1, n * (bar_w + gap))
    ax.set_ylim(-0.08 * ymax, ymax * 1.02)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ('top', 'right', 'left', 'bottom'):
        ax.spines[side].set_visible(False)
    ax.set_title(sp, fontsize=14)
    fig.tight_layout()
    out = os.path.join(OUT, f'{sp}.repaint.png')
    fig.savefig(out, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'[OK] {sp}: {" ".join(summary)} -> {out}', flush=True)


for sp in SPECIES:
    path = find_file(sp)
    if path is None:
        print(f'[SKIP] {sp}: ancestor.txt not found in 06_mapping/05_paint/07_paint',
              flush=True)
        continue
    plot_species(sp, read_mapping(path))

print('ALL DONE', flush=True)
PYEOF

echo "=== output files ==="
ls -lh "$OUT"/*.repaint.png 2>/dev/null || echo "(no output)"
