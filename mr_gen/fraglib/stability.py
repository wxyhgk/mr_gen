"""
stability.py — 按文献定的稳定性规则（禁用 / 扣分 / 加分 / 只标记）

每条规则 = 一个检查函数 + 级别 + 分值 + 理由 + 出处。
  ban      直接扔掉（文献里器件寿命很差、而且断键位点明确的结构）
  penalty  扣分（文献显示是薄弱点，但没到一票否决）
  bonus    加分（文献显示能延长寿命）
  flag     只标记（没读到器件寿命数据，不加不减，提醒自己去查）
score = 所有 penalty / bonus 的和，0 是基准，越高越好。分值大小是我按证据强弱定的，不是文献给的数。
出处的完整写法见同目录 STABILITY_RULES.md。
用法：
  from mr_gen.fraglib.stability import evaluate
  ban, score, flags = evaluate(mol)
"""
from rdkit import Chem

P = Chem.MolFromSmarts


def _count(pat):
    q = P(pat)
    return lambda m: len(m.GetSubstructMatches(q))


def _benzylic(m, deut):
    """芳环上的 sp3 碳带 H（deut=False 数带普通 H 的，True 数全氘的）。桥头碳（在两个以上环里，比如三蝶烯）不算。"""
    n = 0
    ri = m.GetRingInfo()
    for a in m.GetAtoms():
        if a.GetSymbol() != "C" or a.GetIsAromatic() or a.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        if not any(nb.GetIsAromatic() for nb in a.GetNeighbors()):
            continue
        if ri.NumAtomRings(a.GetIdx()) >= 2:
            continue
        h = a.GetTotalNumHs()
        d = sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() == 1 and nb.GetIsotope() == 2)
        if not deut and h > 0:
            n += 1
        elif deut and h == 0 and d > 0:
            n += 1
    return n


def _free_n_aryl(m):
    """N 上挂的芳基，两个邻位都还是 C–H（可以被氧化后的核"咬住"环化）。被桥锁住或邻位有取代的不算。"""
    n = 0
    for bd in m.GetBonds():
        if bd.IsInRing():
            continue
        a, b = bd.GetBeginAtom(), bd.GetEndAtom()
        for x, y in ((a, b), (b, a)):
            if x.GetSymbol() == "N" and x.IsInRing() and y.GetIsAromatic() and y.GetSymbol() == "C" \
                    and m.GetRingInfo().NumAtomRings(y.GetIdx()) == 1 \
                    and all(m.GetRingInfo().NumAtomRings(i) == 1 for r in m.GetRingInfo().AtomRings()
                            if y.GetIdx() in r for i in r):     # 只算"吊着"的单个苯环，不算稠环
                ortho = [nb for nb in y.GetNeighbors() if nb.GetIdx() != x.GetIdx()]
                if all(o.GetSymbol() == "C" and o.GetIsAromatic() and o.GetDegree() == 2 for o in ortho):
                    n += 1
    return n


def _arom_d(m):
    return sum(1 for a in m.GetAtoms() if a.GetAtomicNum() == 1 and a.GetIsotope() == 2
               and a.GetNeighbors()[0].GetIsAromatic())


def _core_s(m):
    """B 所在环里的 S（O→S 替换那种）"""
    n = 0
    for r in m.GetRingInfo().AtomRings():
        syms = [m.GetAtomWithIdx(i).GetSymbol() for i in r]
        if "B" in syms and "S" in syms:
            n += 1
    return min(n, 1)


def _exo_boron(m):
    """不在 MR 核环里的三配位 B（BMes2 基团、B-Mes 桥）"""
    n = 0
    for a in m.GetAtoms():
        if a.GetSymbol() == "B":
            nb_ring = [x for x in a.GetNeighbors() if not m.GetBondBetweenAtoms(a.GetIdx(), x.GetIdx()).IsInRing()]
            if any(x.GetSymbol() == "C" and x.GetIsAromatic() and any(y.GetSymbol() == "C" and y.GetDegree() == 1
                                                                       for y in x.GetNeighbors()) for x in a.GetNeighbors()):
                n += 1
    return n


# (id, 级别, 分值(每个), 检查函数, 理由, 出处编号)；CAP 里的规则整条最多扣这么多
RULES = [
    ("phosphine_oxide", "ban", 0, _count("[#6][PX4](=O)"),
     "芳基氧膦：C–P 键在带电态和激发态下容易断，是降解的起始步", "R1,R2,R3"),
    ("acridan_CN", "ban", 0, _count("c-!@N1c2ccccc2[CX4]c2ccccc21"),
     "吖啶类给体（DMAC、螺吖啶）的环外 C–N：BDE−E_T1 只有约 0.9 eV（咔唑约 1.5 eV），DMAC 器件 LT97 只有 0.63 h", "R4,R5"),
    ("sulfone_CS", "penalty", -2.0, _count("[#6][SX4](=O)(=O)[#6]"),
     "芳基砜：T1 态 C–S 键容易断（DMAC-DPS 的薄弱键就是 C–S）", "R2,R4"),
    ("diarylamine", "penalty", -1.5, _count("c-!@[NX3;!R](c)c"),
     "外挂二芳胺：环外 C–N 是薄弱键；在 MR 核上还会让环化降解的能垒低 2.7 kcal/mol", "R4,R6"),
    ("phenoxazine_CN", "penalty", -1.0, _count("c-!@N1c2ccccc2[O,S]c2ccccc21"),
     "吩噁嗪/吩噻嗪类环外 C–N：在环胺给体里算稳的（PXZ-TRZ LT97 35 h），但仍是 C–N 薄弱键，而且是强给体", "R5,R6"),
    ("carbazole_CN", "penalty", -0.5, _count("c-!@n1c2ccccc2c2ccccc21"),
     "外挂咔唑的环外 C–N：BDE−E_T1 约 1.5 eV，比吖啶好；但 LUMO 落到咔唑上时，负离子态 C–N 会很弱", "R4,R7"),
    ("benzylic_CH", "penalty", -1.0, lambda m: _benzylic(m, False),
     "苄位 C–H（芳环上的 CH3/CH2/CH）：氧化后丢 H 降解；同一主体 CH3 版半衰期 0.2 h，CD3 版 1.0 h，tBu 版 4.5 h", "R8"),
    ("benzylic_CD", "penalty", -0.3, lambda m: _benzylic(m, True),
     "全氘的苄位（CD3）：比 CH3 好约 5 倍，但仍不如 tBu", "R8"),
    ("free_N_aryl", "penalty", -0.5, _free_n_aryl,
     "N 上的芳基两个邻位都空着：MR 核被氧化后会和旁边的苯环成键环化（主要降解途径）；用大位阻能挡住【哪个苯环、哪个位置是我推断的】", "R6"),
    ("aromatic_D", "bonus", 0.05, _arom_d,
     "芳环氘代：主体里氘代咔唑寿命 1.4–1.6 倍；但对 MR 发光体本身效果小（KIE 约 1.1，寿命约 +20%），所以每个 D 只加一点", "R6,R9"),
    ("core_S", "bonus", 0.5, _core_s,
     "MR 核里 O 换成 S：同一骨架 S 版 LT50 是 O 版的 3.3 倍（只有一个例子）", "R10"),
    ("selenium", "flag", 0, _count("[Se]"),
     "含 Se：kRISC 快，但没读到器件寿命数据", "R11"),
    ("exo_boron", "flag", 0, _exo_boron,
     "核外三配位硼（BMes2、B-Mes 桥）：没读到这类结构的器件寿命数据", "-"),
    ("SF5", "flag", 0, _count("S(F)(F)(F)(F)F"),
     "SF5：没读到 OLED 器件寿命数据", "-"),
    ("silicon", "flag", 0, _count("[Si]"),
     "含 Si：综述说硅基能提高主体的极化子稳定性，没读到 C–Si 断键的器件证据", "R3"),
]


CAP = {"benzylic_CH": -2.0, "free_N_aryl": -1.5}


def evaluate(m):
    """返回 (是否禁用, 分数, 标记字符串)"""
    ban, score, flags = False, 0.0, []
    for rid, level, w, f, _why, _src in RULES:
        n = f(m)
        if not n:
            continue
        if level == "ban":
            ban = True
        score += max(w * n, CAP.get(rid, -99))
        flags.append(f"{rid}*{n}" if n > 1 else rid)
    if score > 0:
        score = min(score, 1.5)        # 加分封顶，免得只靠氘代刷分
    return ban, round(score, 2), " ".join(flags)
