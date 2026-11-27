#!/bin/bash
#PBS -N 07_telomere
#PBS -o QsubLog_07_telomere.log
#PBS -e QsubLog_07_telomere.err
#PBS -q wuyileiQueue
#PBS -l nodes=node22:ppn=32
#PBS -l mem=50GB

# ============================================================
# 07_telomere.sh
# 融合断点端粒残留（TTAGGG/CCCTAA）富集分析
# 输入：Mnot 9 个断点（06_mapping/Mnot.ancestor.txt，与 06_fusion.sh 同逻辑复算）
#       Myun 8 个同源断点（06_mapping/Myun.ancestor.txt，按祖先邻接配对到 FUS 编号）
# 输出：09_telomere/{Mnot,Myun}.breakpoints.tsv   每个断点的富集统计
#       09_telomere/{Mnot,Myun}.chr_ends.tsv      染色体末端 100kb（端粒参照）
#       09_telomere/{Mnot,Myun}.randwin.txt       2000 个随机窗口背景分布
#       09_telomere/{Mnot,Myun}.breakpoint_windows.bed
# ============================================================

cd /data_group/wuyilei/Project/ReAnnotGenome/Morus_wgdi
source activate OrthoIndex_env
set -euo pipefail

IN=""
for d in wgdi_input 00_input input 01_input; do
  if [ -d "$d" ]; then IN="$d"; break; fi
done
[ -n "$IN" ] || { echo "[ERROR] 未找到输入目录"; exit 1; }

G_MNOT=genome/Morus_notabilis.Chrom.fa
G_MYUN=genome/Morus_yunnanensis.Chrom.fa
for f in "$G_MNOT" "$G_MYUN" "$IN/Mnot.gff" "$IN/Myun.gff" \
         06_mapping/Mnot.ancestor.txt 06_mapping/Myun.ancestor.txt \
         08_fusion/Mnot.fusions.txt; do
  [ -s "$f" ] || { echo "[ERROR] 缺文件: $f"; exit 1; }
done

mkdir -p 09_telomere
export IN G_MNOT G_MYUN

python3 - <<'EOF'
import re, os, math, random

IN     = os.environ['IN']
MIN_SEG = 100                              # 与 06_fusion.sh 一致
HW      = [25000, 50000, 100000]           # 断点两侧 ±W
MOTIFS  = ("TTAGGG", "CCCTAA")             # 植物端粒重复（正/反链）
ARRAY_RE = re.compile(r'(?:TTAGGG){2,}|(?:CCCTAA){2,}')   # >=2 个串联 = 1 条 ITS 阵列
N_RAND, SEED = 2000, 42
random.seed(SEED)

# ---------------- 工具函数 ----------------
def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None: seqs[name] = ''.join(buf).upper()
                name = line[1:].split()[0]; buf = []
            else: buf.append(line.strip())
    if name is not None: seqs[name] = ''.join(buf).upper()
    return seqs

def read_gff(path):
    """(chr, order) -> (start, end)"""
    d = {}
    with open(path) as f:
        for line in f:
            if not line.strip(): continue
            p = line.rstrip('\n').split('\t')
            d.setdefault(p[0], {})[int(p[5])] = (int(p[2]), int(p[3]))
    return d

def mcount(s):
    return s.count(MOTIFS[0]) + s.count(MOTIFS[1])

def major_transitions(ancestor_file):
    """复刻 06 的主块过滤逻辑 -> [(chr, 断点基因序, 左class, 右class)]"""
    chrs = {}
    for line in open(ancestor_file):
        if not line.strip(): continue
        r = line.rstrip('\n').split('\t')
        chrs.setdefault(r[0], []).append((int(r[1]), int(r[2]), r[4]))
    out = []
    for c in sorted(chrs):
        mg = []
        for s, e, k in sorted(chrs[c]):
            if mg and mg[-1][2] == k: mg[-1][1] = e
            else: mg.append([s, e, k])
        mj = [m for m in mg if m[1]-m[0]+1 >= MIN_SEG]
        mm = []
        for s, e, k in mj:
            if mm and mm[-1][2] == k: mm[-1][1] = e
            else: mm.append([s, e, k])
        for i in range(1, len(mm)):
            out.append((c, mm[i][0], mm[i-1][2], mm[i][2]))
    return out

def fisher_greater(a, n, K, N):
    """P[X>=a], X~Hypergeometric(N,K,n)；lgamma 实现防溢出。
    N=全基因组 6bp 槽位数, K=全基因组 motif 命中数, n=窗口槽位数, a=窗口命中数"""
    lg = lambda x: math.lgamma(x+1)
    def logpmf(k):
        return (lg(K)+lg(N-K)+lg(n)+lg(N-n)
                -lg(k)-lg(K-k)-lg(n-k)-lg(N-K-n+k)-lg(N))
    return min(1.0, sum(math.exp(logpmf(k)) for k in range(max(a,0), min(K,n)+1)))

def order_to_bp(gff_chr, order):
    """断点基因序 -> bp 坐标：左块末基因 end 与右块首基因 start 的中点"""
    if (order-1) in gff_chr and order in gff_chr:
        return (gff_chr[order-1][1] + gff_chr[order][0]) // 2
    return gff_chr[order][0]

# ---------------- 主分析 ----------------
def analyze(tag, fasta_path, gff_path, transitions, pair2fus, outpre):
    seqs = read_fasta(fasta_path)
    gff  = read_gff(gff_path)
    total_len  = sum(len(s) for s in seqs.values())
    total_hits = sum(mcount(s) for s in seqs.values())
    bg = total_hits / total_len
    print(f"[{tag}] 染色体数={len(seqs)}  总长={total_len/1e6:.1f} Mb  "
          f"端粒motif总数={total_hits}  背景密度={bg*1e6:.2f}/Mb")

    # 断点 bp 坐标
    bps = []
    for i, (c, order, kl, kr) in enumerate(transitions, 1):
        pos = order_to_bp(gff[c], order)
        pair = tuple(sorted((kl, kr), key=int))
        bps.append(dict(id=pair2fus.get(pair, f"{tag}{i}"), chr=c, order=order,
                        pos=pos, arms=f"Anc{kl}|Anc{kr}"))
    print(f"[{tag}] 断点数={len(bps)}")

    # 随机窗口背景（±50kb，避开断点 ±100kb 和染色体末端 100kb）
    pool = [(c, len(s)) for c, s in seqs.items() if len(s) > 400000]
    rand_counts, tries = [], 0
    while len(rand_counts) < N_RAND and tries < N_RAND*100:
        tries += 1
        c, L = random.choice(pool)
        p0 = random.randint(100000, L-100000)
        if any(b['chr']==c and abs(b['pos']-p0) < 200000 for b in bps): continue
        rand_counts.append(mcount(seqs[c][p0-50000:p0+50000]))
    rs = sorted(rand_counts)
    rmean = sum(rs)/len(rs); rmed = rs[len(rs)//2]; rp95 = rs[int(len(rs)*0.95)]
    with open(f"{outpre}.randwin.txt", 'w') as f:
        f.write(f"# n={len(rs)} mean={rmean:.2f} median={rmed} p95={rp95} max={rs[-1]}\n")
        f.write('\n'.join(map(str, rs)) + '\n')
    print(f"[{tag}] 随机±50kb窗口: mean={rmean:.2f} median={rmed} p95={rp95} max={rs[-1]}")

    # 染色体末端参照（各端 100 kb）
    with open(f"{outpre}.chr_ends.tsv", 'w') as f:
        f.write("chr\tend\tmotifs_100kb\tarrays_100kb\n")
        for c in sorted(seqs, key=lambda x: (len(x), x)):
            s = seqs[c]
            for tag2, seg in (("5p", s[:100000]), ("3p", s[-100000:])):
                f.write(f"{c}\t{tag2}\t{mcount(seg)}\t{len(ARRAY_RE.findall(seg))}\n")

    # 断点统计
    rows = []
    N = total_len // 6; K = total_hits
    for b in bps:
        c, p0, L = b['chr'], b['pos'], len(seqs[b['chr']])
        res = {}
        for w in HW:
            seg = seqs[c][max(0,p0-w):min(L,p0+w)]
            res[w] = mcount(seg)
        w50 = res[50000]
        n50 = 100000//6
        p_fisher = fisher_greater(w50, n50, K, N)
        p_emp = sum(1 for x in rand_counts if x >= w50)/len(rand_counts)
        fold = (w50/100000)/bg if bg > 0 else float('nan')
        seg = seqs[c][max(0,p0-50000):min(L,p0+50000)]
        b.update(m25=res[25000], m50=w50, m100=res[100000],
                 arr50=len(ARRAY_RE.findall(seg)),
                 fold=fold, pf=p_fisher, pe=p_emp)
        rows.append(b)

    with open(f"{outpre}.breakpoints.tsv", 'w') as f:
        f.write("fusion_id\tchr\tgene_order\tbp_pos\tarms\t"
                "motifs_pm25kb\tmotifs_pm50kb\tmotifs_pm100kb\tarrays_pm50kb\t"
                "fold_vs_genome\tfisher_p\tempirical_p\n")
        for b in rows:
            f.write(f"{b['id']}\t{b['chr']}\t{b['order']}\t{b['pos']}\t{b['arms']}\t"
                    f"{b['m25']}\t{b['m50']}\t{b['m100']}\t{b['arr50']}\t"
                    f"{b['fold']:.1f}\t{b['pf']:.2e}\t{b['pe']:.4f}\n")
    with open(f"{outpre}.breakpoint_windows.bed", 'w') as f:
        for b in rows:
            f.write(f"{b['chr']}\t{max(0,b['pos']-100000)}\t{b['pos']+100000}\t{b['id']}\n")

    print(f"[{tag}] 断点结果 -> {outpre}.breakpoints.tsv")
    for b in rows:
        flag = " *富集*" if b['pf'] < 0.05 and b['pe'] < 0.05 else ""
        print(f"  {b['id']:>5} {b['chr']}:{b['pos']:>10} {b['arms']:<12} "
              f"±50kb motifs={b['m50']:>3} 阵列={b['arr50']:>2} fold={b['fold']:>6.1f} "
              f"fisher_p={b['pf']:.1e} emp_p={b['pe']:.4f}{flag}")
    return bps

# Mnot：断点 + FUS 编号（顺序与 06_fusion.sh 完全一致）
t_mnot = major_transitions('06_mapping/Mnot.ancestor.txt')
nfus_file = sum(1 for _ in open('08_fusion/Mnot.fusions.txt'))
assert len(t_mnot) == nfus_file, f"断点数({len(t_mnot)})与08_fusion/Mnot.fusions.txt({nfus_file})不一致！"
pair2fus = {}
for i, (c, o, kl, kr) in enumerate(t_mnot, 1):
    pair2fus[tuple(sorted((kl, kr), key=int))] = f"FUS{i}"
print(f"[Mnot] 复算断点 {len(t_mnot)} 个，与 06 输出一致 ✓")

analyze("Mnot", os.environ['G_MNOT'], f"{IN}/Mnot.gff", t_mnot,
        {tuple(sorted((kl,kr), key=int)): f"FUS{i}" for i,(c,o,kl,kr) in enumerate(t_mnot,1)},
        "09_telomere/Mnot")

# Myun：同源断点，按祖先邻接（无向）配对到 Mnot 的 FUS 编号
t_myun = major_transitions('06_mapping/Myun.ancestor.txt')
analyze("Myun", os.environ['G_MYUN'], f"{IN}/Myun.gff", t_myun, pair2fus,
        "09_telomere/Myun")

print("\n[DONE] 结果目录: 09_telomere/")
print("判读：fisher_p<0.05 且 empirical_p<0.05 视为断点处端粒残留显著富集；")
print("      chr_ends.tsv 为天然端粒参照（T2T 基因组末端应远高于背景）。")
EOF
