"""
KNHANES 外部验证：原六因子方程与 R0/R1 切点全部不改，直接套用。

用法
    pip install numpy pandas pyreadstat
    python knhanes_validation.py --data 数据文件夹 --years 14 15 16 17 18 --out 结果文件夹

数据文件夹放 KNHANES 各年"基本DB"文件（HN14_ALL ... HN18_ALL；.sas7bdat / .sav / .csv 均可）。
KNHANES 条款不允许转发个人层级数据：本脚本只输出汇总结果，请勿把原始数据放进论文附件。

区间：方程和切点固定，对全部受检者的抽样设计做 Rao-Wu 重抽。报告正态近似和百分位两种 95% 区间。
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# ---- 锁定参数（Table S4），不得修改 ----
B0 = -5.18624341294669
BETA = dict(a=0.326735063668154, w=0.961234496119346, male=0.648480842884934,
            famhx=0.564755920095949, htn=0.0220416394625756, inactive=0.186399703875562)
THR, THR_OLD = 0.0226066486079378, 0.0146842826265368

GPAQ = [("BE3_71", "BE3_72"), ("BE3_81", "BE3_82"), ("BE3_91", "BE3_92"),
        ("BE3_75", "BE3_76"), ("BE3_85", "BE3_86")]   # 工作高/中强度、交通、休闲高/中强度
NEED = ["age", "sex", "HE_wc", "HE_ht", "HE_BMI", "HE_HbA1c", "HE_prg", "HE_DMfh1", "HE_DMfh2",
        "HE_DMfh3", "DI1_dg", "DE1_dg", "kstrata", "psu", "wt_itvex"] + [v for p in GPAQ for v in p]


def read_year(folder, yy):
    hits = [p for p in Path(folder).iterdir()
            if re.fullmatch(rf"hn{yy}_all\.(sas7bdat|sav|csv)", p.name, re.I)]
    if not hits:
        sys.exit(f"找不到 HN{yy}_ALL（.sas7bdat / .sav / .csv）")
    p = hits[0]
    if p.suffix.lower() == ".csv":
        d = pd.read_csv(p, low_memory=False)
    else:
        import pyreadstat
        reader = pyreadstat.read_sas7bdat if p.suffix.lower() == ".sas7bdat" else pyreadstat.read_sav
        # 韩文字段会触发编码错误；所需变量都是数字或 ASCII，故用 LATIN1，且只读需要的列
        want = {v.lower() for v in NEED}
        _, meta = reader(str(p), metadataonly=True, encoding="LATIN1")
        d, _ = reader(str(p), encoding="LATIN1", usecols=[c for c in meta.column_names if c.lower() in want])
    lower = {c.lower(): c for c in d.columns}
    miss = [v for v in NEED if v.lower() not in lower]
    if miss:
        sys.exit(f"{p.name} 缺少变量：{', '.join(miss)}。请对照当年的原始资料使用指南。")
    d = d[[lower[v.lower()] for v in NEED]].copy()
    d.columns = NEED
    for v in NEED:
        if v not in ("kstrata", "psu"):
            d[v] = pd.to_numeric(d[v], errors="coerce")
    d["year"] = 2000 + int(yy)
    return d


def yes_no(x, yes, no):
    return pd.Series(np.where(x == yes, 1.0, np.where(x == no, 0.0, np.nan)), index=x.index)


def derive(d):
    d["male"] = yes_no(d.sex, 1, 2)
    d["htn"] = yes_no(d.DI1_dg, 1, 0)          # 医生诊断的高血压；8/9 视为缺失
    # 家族史：父、母、兄弟姐妹任一为是 = 1；全部明确为否 = 0（无兄弟姐妹，编码 8，视为否）
    f = pd.concat([yes_no(d.HE_DMfh1, 1, 0), yes_no(d.HE_DMfh2, 1, 0),
                   yes_no(d.HE_DMfh3.replace(8, 0), 1, 0)], axis=1)
    d["famhx"] = np.where((f == 1).any(axis=1), 1.0, np.where(f.notna().all(axis=1), 0.0, np.nan))
    # 体力活动：五个领域中任一领域每周 >=5 天 = 活跃；明确回答"否" = 0 天
    days = pd.concat([pd.Series(np.where(d[g] == 2, 0.0,
                      np.where((d[g] == 1) & d[n].between(0, 7), d[n], np.nan)), index=d.index)
                      for g, n in GPAQ], axis=1)
    d["inactive"] = np.where((days >= 5).any(axis=1), 0.0,
                             np.where(days.notna().all(axis=1), 1.0, np.nan))
    d["y"] = np.where(d.HE_HbA1c.isna(), np.nan, (d.HE_HbA1c >= 6.5) * 1.0)
    whtr = d.HE_wc / d.HE_ht
    eta = (B0 + BETA["a"] * (d.age / 10 - 5) + BETA["w"] * 10 * (whtr - 0.55)
           + sum(BETA[k] * d[k] for k in ("male", "famhx", "htn", "inactive")))
    d["p"] = 1 / (1 + np.exp(-eta))
    inch = d.HE_wc / 2.54
    waist = np.where(d.male == 1, np.digitize(inch.fillna(0), [37, 40, 50]),
                     np.digitize(inch.fillna(0), [31.5, 35, 49]))
    bmi = np.digitize(d.HE_BMI.fillna(0), [25, 30, 40])
    d["bang_score"] = (np.digitize(d.age.fillna(0), [40, 50, 60]) + np.maximum(waist, bmi)
                       + d.male + d.famhx + d.htn - (1 - d.inactive))
    old = d.age >= 60
    d["Bang"] = (d.bang_score >= 5) * 1.0
    d["R0"] = (d.p >= THR) * 1.0
    d["R1"] = np.where(old, d.p >= THR_OLD, d.p >= THR) * 1.0
    d["R4"] = np.where(old, True, d.p >= THR) * 1.0
    return d


def flow(d):
    """逐步筛选；返回分析样本标记和流程表。"""
    steps = [("受检且权重为正", d.wt_itvex > 0),
             ("年龄 >=20 岁", d.age >= 20),
             ("排除已知妊娠", d.HE_prg != 1),
             ("无医生诊断糖尿病", d.DE1_dg == 0),
             ("有 HbA1c", d.y.notna()),
             ("评分变量完整", d[["male", "htn", "famhx", "inactive", "HE_wc", "HE_ht", "HE_BMI"]].notna().all(axis=1))]
    keep, rows = pd.Series(True, index=d.index), [("全部受访者", len(d), int((d.y == 1).sum()))]
    for name, ok in steps:
        keep &= ok
        rows.append((name, int(keep.sum()), int((keep & (d.y == 1)).sum())))
    return keep, pd.DataFrame(rows, columns=["步骤", "人数", "HbA1c>=6.5% 人数"])


def auc(score, y, w):
    o = np.argsort(score, kind="stable")
    s, y, w = score[o], y[o], w[o]
    start = np.r_[0, np.flatnonzero(np.diff(s)) + 1]
    pos, neg = np.add.reduceat(w * y, start), np.add.reduceat(w * (1 - y), start)
    return pos @ (np.cumsum(neg) - neg / 2) / (pos.sum() * neg.sum())


def calib_slope(lp, y, w):
    x = np.column_stack([np.ones_like(lp), lp])
    b = np.array([0.0, 1.0])
    for _ in range(50):
        q = 1 / (1 + np.exp(-(x @ b)))
        step = np.linalg.solve(x.T @ (x * (w * q * (1 - q))[:, None]), x.T @ (w * (y - q)))
        b += step
        if abs(step).max() < 1e-9:
            break
    return b[1]


def matched_cut(p, w, target):
    """转介率最接近 target 的切点；同分者不拆开；距离相等取较低转介率。"""
    o = np.argsort(-p, kind="stable")
    end = np.r_[np.flatnonzero(np.diff(p[o])), len(o) - 1]
    share = np.cumsum(w[o])[end] / w.sum()
    return p[o[end[np.argmin(abs(share - target))]]]


GROUPS = {"overall": lambda a: np.ones(len(a), bool), "20-39": lambda a: a < 40,
          "40-59": lambda a: (a >= 40) & (a < 60), ">=60": lambda a: a >= 60}
CONTRASTS = [("R0", "Bang"), ("R1", "Bang"), ("R1", "R0"), ("R4", "R1"), ("Matched", "Bang")]


def metrics(z, w):
    r = {k: z[k] for k in ("Bang", "R0", "R1", "R4")}
    r["Matched"] = (z["p"] >= matched_cut(z["p"], w, (w @ z["Bang"]) / w.sum())) * 1.0
    y, out = z["y"], {}
    for g, m in z["groups"].items():
        wm, wy = w * m, w * m * y
        with np.errstate(invalid="ignore", divide="ignore"):
            for s, x in r.items():
                hit = wy @ x
                out[s, g, "sensitivity"] = 100 * hit / wy.sum()
                out[s, g, "referral"] = 100 * (wm @ x) / wm.sum()
                out[s, g, "ppv"] = 100 * hit / (wm @ x)
                out[s, g, "found_per_1000"] = 1000 * hit / wm.sum()
            for a, b in CONTRASTS:
                for k in ("sensitivity", "referral", "found_per_1000"):
                    out[f"{a} - {b}", g, k] = out[a, g, k] - out[b, g, k]
            out["equation", g, "O:E"] = wy.sum() / (wm @ z["p"])
    out["equation", "overall", "AUC"] = auc(z["p"], y, w)
    out["Bang", "overall", "AUC"] = auc(z["bang_score"], y, w)
    out["equation - Bang", "overall", "AUC"] = out["equation", "overall", "AUC"] - out["Bang", "overall", "AUC"]
    out["equation", "overall", "calibration_slope"] = calib_slope(z["lp"], y, w)
    return out


def multipliers(strata, psu, B, rng):
    """Rao-Wu：每层有放回抽 m-1 个 PSU，乘以 m/(m-1)。单 PSU 层乘数为 1。"""
    key = pd.MultiIndex.from_arrays([strata, psu])
    code, uniq = pd.factorize(key)
    st = pd.factorize(uniq.get_level_values(0))[0]
    M, single = np.ones((len(uniq), B)), 0
    for h in range(st.max() + 1):
        i = np.flatnonzero(st == h)
        m = len(i)
        if m == 1:
            single += 1
            continue
        M[i] = rng.multinomial(m - 1, np.full(m, 1 / m), size=B).T * m / (m - 1)
    return code, M, len(uniq), st.max() + 1, single


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True)
    ap.add_argument("--years", nargs="+", default=["14", "15", "16", "17", "18"])
    ap.add_argument("--out", default="knhanes_results")
    ap.add_argument("--B", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261226)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    d = derive(pd.concat([read_year(a.data, y) for y in a.years], ignore_index=True))
    keep, fl = flow(d)
    fl.to_csv(out / "flow.csv", index=False, encoding="utf-8-sig")
    print(fl.to_string(index=False))
    if keep.sum() == 0 or d.y[keep].sum() == 0:
        sys.exit("没有可分析的样本或阳性者：请核对变量编码。")

    # 重抽基于全部受检者的设计，再取分析子样本
    frame = d[d.wt_itvex > 0]
    code, M, n_psu, n_st, single = multipliers(frame.kstrata.astype(str), frame.psu.astype(str),
                                               a.B, np.random.default_rng(a.seed))
    print(f"设计：{n_st} 层，{n_psu} 个 PSU，其中单 PSU 层 {single} 个")
    if single:
        print("注意：单 PSU 层不贡献方差，区间会略偏窄；数量多时应先合并层。")
    sel = keep[frame.index].to_numpy()
    s, code = frame[sel], code[sel]
    z = {k: s[k].to_numpy(float) for k in ("Bang", "R0", "R1", "R4", "p", "y", "bang_score")}
    z["lp"] = np.log(z["p"] / (1 - z["p"]))
    age = s.age.to_numpy()
    z["groups"] = {g: f(age).astype(float) for g, f in GROUPS.items()}
    w = s.wt_itvex.to_numpy(float) / len(a.years)

    pt = metrics(z, w)
    reps = pd.DataFrame([metrics(z, w * M[code, b]) for b in range(a.B)])
    est, se = pd.Series(pt), reps.std(ddof=1)
    q = reps.quantile([.025, .975])
    n = {g: (int(m.sum()), int((m * z["y"]).sum())) for g, m in z["groups"].items()}
    res = pd.DataFrame(dict(estimate=est, normal_low=est - 1.96 * se, normal_high=est + 1.96 * se,
                            pct_low=q.loc[.025], pct_high=q.loc[.975], valid_B=reps.notna().sum()))
    res.index = pd.MultiIndex.from_tuples(res.index, names=["strategy", "age", "measure"])
    res = res.reset_index()
    res["n"], res["positives"] = res.age.map(lambda g: n[g][0]), res.age.map(lambda g: n[g][1])
    res.to_csv(out / "results.csv", index=False, encoding="utf-8-sig")

    desc = {"age": s.age, "WHtR": s.HE_wc / s.HE_ht, "BMI": s.HE_BMI, "male %": 100 * s.male,
            "family history %": 100 * s.famhx, "hypertension %": 100 * s.htn,
            "inactive %": 100 * s.inactive, "HbA1c >=6.5% %": 100 * s.y}
    pd.DataFrame([(k, np.average(v, weights=w)) for k, v in desc.items()],
                 columns=["variable", "weighted_mean"]).to_csv(out / "characteristics.csv", index=False)

    show = res[(res.measure.isin(["sensitivity", "referral"]) & res.strategy.isin(["Bang", "R0", "R1", "R0 - Bang", "R1 - R0"]))
               | res.measure.isin(["AUC", "calibration_slope"]) | ((res.measure == "O:E") & (res.age == "overall"))]
    print(show.drop(columns=["valid_B"]).round(3).to_string(index=False))
    print(f"\n完整结果：{out / 'results.csv'}")


if __name__ == "__main__":
    main()
