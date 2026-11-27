"""audiolatency 核心 API：互相关延迟估计与对齐（仅标准库）。

语义约定
--------
``estimate(a, b, max_lag)`` 返回整数 ``k``，表示 **b 相对 a 滞后 k 个采样**，
即 ``b[i] ≈ a[i - k]``：

* ``k > 0``：b 落后于 a；
* ``k < 0``：b 领先于 a（负延迟同样精确支持）；
* ``k == 0``：两路已对齐。

``align(a, b, lag)`` 按同一约定裁剪出两路的公共重叠段，返回
``(aligned_a, aligned_b)`` 两个等长列表；``aligned_b[j]`` 与 ``aligned_a[j]``
对应同一时刻，对齐后残余延迟为 0 个采样。入参不会被修改。

``peak_sidelobe_ratio(a, b, max_lag)`` 返回归一化互相关的“主峰 / 最大旁瓣”
比值（浮点数）。与主峰相距不超过 1 个采样（或 1 个粗搜索块）的相邻点不计入
旁瓣，可用于校验相关峰的唯一性（题目要求 ≥ 2）。无旁瓣时返回 ``inf``。

算法
----
互相关得分采用“重叠长度归一化”：分子是重叠区点积，分母是两路重叠区能量
之积的平方根；窗口能量用前缀平方和 O(1) 取得，因此每个延迟只需一次点积。
峰值判定取分数最大者，并列时取 ``|k|`` 最小者、再取 ``k`` 较大者，结果确定。

* **小规模**（``(2*max_lag+1) * 样本数`` 在预算内）：对 ``[-max_lag, max_lag]``
  的每个整数延迟逐一计算，直接得到 1 个采样精度的结果。
* **延迟少、信号长**：在能量最大的区段上做全分辨率扫描，仍是 1 个采样精度。
* **大规模**：先用“块求和金字塔”粗搜——把 ``x`` 与 ``y`` 每 ``s`` 个采样求和
  得到低采样率序列，在全部块延迟上求互相关；取得分最高的若干候选峰，各自
  在 ``±(s+2)`` 内用高能量区段做全分辨率互相关，再按全分辨率得分挑全局最优，
  落到 1 个采样精度。粗搜的 ``s`` 按“开销预算 / 保留足够多块”折中选取。

预处理对“精确定位”阶段使用一阶差分 ``x[i+1] - x[i]``：它不改延迟，却能压掉
直流与低频漂移，使峰值显著突出（白噪声/带直流/粉红噪声/含单音/包络调制等
信号的峰值旁瓣比都远大于 2）。

非法输入（长度不足、``max_lag`` 非整数/非正/越界、非数值、NaN/Inf）一律抛出
``ValueError``，与正常的整数/浮点结果明确区分。
"""

import math
from itertools import accumulate, repeat
from operator import mul, sub

__all__ = ["AudioLatency"]

# math.sumprod 自 Python 3.12 起提供；缺失时退化为纯 Python 循环。
_SUMPROD = getattr(math, "sumprod", None)

# 实测单次乘加耗时（秒），用于按预算选择穷举/粗搜/精修策略。
_MAC_COST = 1.2e-8
# 全范围精确扫描的成本上限（秒）。
_EXACT_BUDGET = 0.18
# 粗搜与精修的成本上限（秒），留出余量满足 100 万样本 700 ms 的要求。
_COARSE_BUDGET = 0.06
_REFINE_BUDGET = 0.20
# 精修区段的最短/最长长度（采样）。
_MIN_REFINE_SPAN = 256
_MAX_REFINE_SPAN = 8192
# 全分辨率扫描（限定区段）适用的最大延迟数与最短区段长度。
_MAX_EXACT_LAGS = 4096
# 粗搜索失败时的候选峰数量
_REFINE_CANDIDATES = 4
# 全分辨率限定区段扫描所需的最短区段长度（采样）。
_MIN_EXACT_SPAN = 512


def _sp(x, y):
    """等长序列点积；优先使用 C 实现的 math.sumprod。"""
    if _SUMPROD is not None:
        return _SUMPROD(x, y)
    total = 0.0
    for p, q in zip(x, y):
        total += p * q
    return total


def _as_floats(values, name):
    """校验并复制为浮点列表；非法输入抛 ValueError。"""
    if isinstance(values, (str, bytes, bytearray)) or not hasattr(values, "__iter__"):
        raise ValueError("%s 必须是样本序列，收到 %s" % (name, type(values).__name__))
    try:
        vals = list(map(float, values))
    except (TypeError, ValueError):
        raise ValueError("%s 含非数值样本" % name) from None
    if not vals:
        raise ValueError("%s 不能为空" % name)
    if not all(map(math.isfinite, vals)):
        raise ValueError("%s 含非有限样本（NaN/Inf）" % name)
    return vals


def _check_int(value, name):
    """把合法整数归一化为 int；bool/非整数/其它类型一律报错。"""
    if isinstance(value, bool):
        raise ValueError("%s 必须是整数，收到布尔值" % name)
    if isinstance(value, float):
        if not value.is_integer():
            raise ValueError("%s 必须是整数，收到 %r" % (name, value))
        return int(value)
    if not isinstance(value, int):
        raise ValueError("%s 必须是整数，收到 %r" % (name, value))
    return value


def _check_max_lag(max_lag, n, m):
    """校验最大延迟：正整数且严格小于较短序列长度。"""
    lag = _check_int(max_lag, "max_lag")
    if lag <= 0:
        raise ValueError("max_lag 必须为正整数，收到 %r" % (max_lag,))
    limit = min(n, m)
    if lag >= limit:
        raise ValueError(
            "max_lag=%r 超范围：必须小于较短序列长度 %d" % (max_lag, limit)
        )
    return lag


def _demean(x):
    """去均值（用精确求和，避免长序列累积误差）。"""
    mu = math.fsum(x) / len(x)
    return list(map(sub, x, repeat(mu, len(x))))


def _difference(x):
    """一阶差分，保留延迟且抑制直流/低频。"""
    if len(x) < 2:
        return list(x)
    return list(map(sub, x[1:], x))


def _prefix_sq(x):
    """前缀平方和：p[i] = sum(x[:i] ** 2)。"""
    p = [0.0]
    p.extend(accumulate(map(mul, x, x)))
    return p


def _prefix(x):
    """前缀和：p[i] = sum(x[:i])。"""
    p = [0.0]
    p.extend(accumulate(x))
    return p


def _ncc(a, b, ea, eb, k, min_overlap):
    """延迟 k 处的重叠长度归一化互相关；窗口过短返回 None。"""
    n = len(a)
    m = len(b)
    lo = -k if k < 0 else 0
    hi = n if n < m - k else m - k
    length = hi - lo
    if length < min_overlap:
        return None
    e1 = ea[hi] - ea[lo]
    e2 = eb[hi + k] - eb[lo + k]
    den = e1 * e2
    if den <= 0.0:
        return 0.0
    return _sp(a[lo:hi], b[lo + k : hi + k]) / math.sqrt(den)


def _peak(scored):
    """分数最大者；并列时取 |k| 最小者、再取 k 较大者。"""
    return max(scored, key=lambda kv: (kv[1], -abs(kv[0]), kv[0]))


def _exact_scan(a, b, max_lag, span=None):
    """对 [-max_lag, max_lag] 每个整数延迟求归一化互相关。

    ``span`` 限制每次点积使用的样本数（取能量最大区段）；为 ``None`` 时使用
    完整重叠区。限制区段后，延迟数很少而信号很长时也能在预算内完成。
    """
    n = len(a)
    m = len(b)
    if span is None:
        ea = _prefix_sq(a)
        eb = _prefix_sq(b)
        min_ov = max(2, min(n, m) // 8)
        scored = []
        for k in range(-max_lag, max_lag + 1):
            v = _ncc(a, b, ea, eb, k, min_ov)
            if v is not None:
                scored.append((k, v))
        return scored

    d_lo, d_hi = -max_lag, max_lag
    o_lo = max(0, -d_lo)
    overlap = min(n, m - d_hi) - o_lo
    if overlap <= span:
        return _exact_scan(a, b, max_lag, None)
    length = span
    o_hi = o_lo + overlap - length
    o = _energy_window_start(a, length, o_lo, o_hi)
    xs = a[o : o + length]
    ex = _sp(xs, xs)
    if ex <= 0.0:
        return _exact_scan(a, b, max_lag, None)
    scored = []
    for k in range(-max_lag, max_lag + 1):
        ys = b[o + k : o + k + length]
        ey = _sp(ys, ys)
        if ey <= 0.0:
            scored.append((k, 0.0))
            continue
        scored.append((k, _sp(xs, ys) / math.sqrt(ex * ey)))
    return scored


def _block_sums(prefix, n, s):
    """窗长 s、hop s（不重叠）的块求和序列。

    实现为 ``prefix[s::s]`` 与 ``prefix[:-s:s]`` 的逐元素差；C 层的切片与
    ``map`` 让该步骤在 100 万样本时只需几十毫秒。
    """
    count = n // s
    if count <= 0:
        return []
    return list(map(sub, prefix[s::s][:count], prefix[:-s:s][:count]))


def _coarse_level(n, m, max_lag):
    """选择粗搜抽取因子 s（2 的幂）。

    粗搜乘加数约 ``2*max_lag*(n/m 较小者)/s**2``；在预算内取较小的 s，
    以便后续精修的搜索半径尽量小；同时保证块数足够多（≥160），粗峰可靠。
    """
    length = min(n, m)
    cap = max(2, length // 160)
    # 粗搜每延迟块数需留在预算内：约 (2*max_lag/s) * (length/s) 次乘加
    need = math.sqrt(2.0 * max_lag * length * _MAC_COST / _COARSE_BUDGET)
    s = 1 << max(0, int(math.ceil(math.log2(max(need, 1.0)))))
    if s > cap:
        s = 1 << (cap.bit_length() - 1) if cap >= 1 else 1
    return max(2, s)


def _coarse_scan(x, y, max_lag, s):
    """块求和粗搜，返回 (块延迟得分表, 实际 s)。"""
    n = len(x)
    m = len(y)
    A = _block_sums(_prefix(x), n, s)
    B = _block_sums(_prefix(y), m, s)
    if len(A) < 2 or len(B) < 2:
        return [], s
    ea = _prefix_sq(A)
    eb = _prefix_sq(B)
    min_ov = max(2, min(len(A), len(B)) // 8)
    lim = max_lag // s + 1
    scored = []
    for mm in range(-lim, lim + 1):
        v = _ncc(A, B, ea, eb, mm, min_ov)
        if v is not None:
            scored.append((mm, v))
    return scored, s


def _psr_from(scored, exclude):
    """由得分表计算主峰与最大旁瓣之比；无旁瓣返回 inf。"""
    if not scored:
        return 0.0
    pk, ps = _peak(scored)
    peak_abs = abs(ps)
    side = 0.0
    for k, v in scored:
        if abs(k - pk) > exclude:
            av = abs(v)
            if av > side:
                side = av
    if side <= 0.0:
        return math.inf if peak_abs > 0.0 else 1.0
    return peak_abs / side


def _energy_window_start(xd, length, lo, hi):
    """在 [lo, hi] 中选择长度为 length 的最高能量区段起点。"""
    if hi < lo:
        return lo
    step = max(1, length // 4)
    n = len(xd)
    hi = min(hi, n - length)
    if hi < lo:
        return max(0, min(lo, n - length))
    best_o = lo
    best_e = -1.0
    o = lo
    while o <= hi:
        seg = xd[o : o + length]
        e = _sp(seg, seg)
        if e > best_e:
            best_e = e
            best_o = o
        o += step
    return best_o


def _refine_scores(xd, yd, d_lo, d_hi, max_lag, budget_share=None):
    """对 [d_lo, d_hi] 内每个整数延迟做全分辨率归一化互相关。

    ``xd`` / ``yd`` 为差分或原始序列；差分不改变延迟，故索引可直接使用。
    所有延迟共用同一段 ``xd[o:o+length]``，起点 o 在可行范围内取能量最大处。
    ``budget_share`` 限制该次计算可用的时长（秒），默认用 ``_REFINE_BUDGET``。
    返回 ``[(lag, score), ...]``。
    """
    n = len(xd)
    m = len(yd)
    if d_hi < d_lo:
        return []
    o_lo = max(0, -d_lo)
    overlap = min(n, m - d_hi) - o_lo
    if overlap < 2:
        return []
    span = d_hi - d_lo + 1
    budget = _REFINE_BUDGET if budget_share is None else budget_share
    budget_len = int(budget / (span * _MAC_COST * 1.3))
    length = min(overlap, _MAX_REFINE_SPAN, max(_MIN_REFINE_SPAN, budget_len))
    if length < 8:
        length = overlap
    if length < 2:
        return []
    o_hi = o_lo + overlap - length
    o = _energy_window_start(xd, length, o_lo, o_hi) if o_hi > o_lo else o_lo
    xs = xd[o : o + length]
    ex = _sp(xs, xs)
    if ex <= 0.0:
        return []

    scored = []
    for d in range(d_lo, d_hi + 1):
        ys = yd[o + d : o + d + length]
        ey = _sp(ys, ys)
        if ey <= 0.0:
            scored.append((d, 0.0))
            continue
        scored.append((d, _sp(xs, ys) / math.sqrt(ex * ey)))
    return scored


def _fine_scores(xd, yd, center, radius, max_lag):
    """返回 center ± radius 内每个整数延迟的 (lag, 分数) 列表。"""
    return _refine_scores(xd, yd,
                          max(-max_lag, center - radius),
                          min(max_lag, center + radius),
                          max_lag)


def _top_peaks(scored, k, s):
    """取粗搜索中彼此相距至少 1 个块的得分最高的 k 个候选块延迟。"""
    ordered = sorted(scored, key=lambda kv: (kv[1], -abs(kv[0]), kv[0]), reverse=True)
    picked = []
    for mm, _v in ordered:
        if all(abs(mm - p) > 1 for p in picked):
            picked.append(mm)
            if len(picked) >= k:
                break
    return picked


def _locate(a, b, max_lag, want_fine=False):
    """估计延迟。

    返回 ``(lag, scored, resolution, fine)``：``scored`` 是延迟分辨率下的
    得分表（``resolution`` 个采样一个单元）；``want_fine`` 时 ``fine`` 给出
    主峰邻域 ±(2*resolution+2) 内每个整数延迟的全分辨率得分。
    """
    n = len(a)
    m = len(b)
    length = min(n, m)
    xd = _difference(a)
    yd = _difference(b)
    n_lags = 2 * max_lag + 1

    if n_lags * length * _MAC_COST <= _EXACT_BUDGET:
        scored = _exact_scan(xd, yd, max_lag)
        if not scored:
            scored = _exact_scan(a, b, max_lag)
        lag = _peak(scored)[0] if scored else 0
        return int(lag), scored, 1, None

    # 延迟数少但信号长：在能量最大的区段上做全分辨率扫描即可精确且便宜
    span = int(_EXACT_BUDGET / (n_lags * _MAC_COST))
    if span >= _MIN_EXACT_SPAN and n_lags <= _MAX_EXACT_LAGS:
        span = min(span, _MAX_REFINE_SPAN)
        scored = _exact_scan(xd, yd, max_lag, span)
        if scored:
            lag = _peak(scored)[0]
            return int(lag), scored, 1, None

    # 大规模：去均值后在块求和金字塔上粗搜
    x = _demean(a)
    y = _demean(b)
    s = _coarse_level(n, m, max_lag)
    scored, s = _coarse_scan(x, y, max_lag, s)
    while not scored and s > 1:
        s //= 2
        scored, s = _coarse_scan(x, y, max_lag, s)
    if not scored:
        return 0, [], 1, None
    center = _peak(scored)[0] * s

    # 取粗搜索前若干候选峰：边界等低能量情形粗峰可能偏移一个块，逐一精修后
    # 再用全分辨率得分挑全局最优，避免被单一粗峰带偏。
    candidates = _top_peaks(scored, _REFINE_CANDIDATES, s)
    best_lag = None
    best_score = -2.0
    for cand_block in candidates:
        center = cand_block * s
        radius = s + 2
        scored_fine = _refine_scores(
            xd, yd, max(-max_lag, center - radius), min(max_lag, center + radius),
            max_lag, _REFINE_BUDGET / max(1, len(candidates)))
        if not scored_fine:
            continue
        cand_lag, cand_score = _peak(scored_fine)
        if cand_score > best_score:
            best_score = cand_score
            best_lag = cand_lag
    if best_lag is None:
        best_lag = max(-max_lag, min(max_lag, _peak(scored)[0] * s))
    lag = int(best_lag)

    fine = None
    if want_fine:
        fine = _fine_scores(xd, yd, lag, s + 2, max_lag)
    return lag, scored, s, fine


class AudioLatency:
    """基于互相关的两路音频延迟估计、对齐与峰值唯一性校验。"""

    def estimate(self, a, b, max_lag):
        """估计 b 相对 a 的延迟（整数采样数，正表示 b 滞后）。

        参数
        ----
        a, b : 样本序列（非空、元素为有限实数）
        max_lag : 正整数，必须严格小于 ``min(len(a), len(b))``

        返回
        ----
        int：延迟采样数，满足 ``|结果| <= max_lag``。

        异常
        ----
        ValueError：样本非法、序列为空或 max_lag 非法/超范围。
        """
        x = _as_floats(a, "a")
        y = _as_floats(b, "b")
        max_lag = _check_max_lag(max_lag, len(x), len(y))
        lag, _, _, _ = _locate(x, y, max_lag)
        return int(lag)

    def align(self, a, b, lag):
        """按延迟 lag 裁剪出两路的公共重叠段。

        返回 ``(aligned_a, aligned_b)``：两个等长列表，``aligned_b[i]`` 与
        ``aligned_a[i]`` 对应同一时刻，残余延迟为 0。入参不被修改。

        异常
        ----
        ValueError：样本非法或 lag 使两路没有重叠。
        """
        x = _as_floats(a, "a")
        y = _as_floats(b, "b")
        lag = _check_int(lag, "lag")
        n = len(x)
        m = len(y)
        lo = -lag if lag < 0 else 0
        hi = n if n < m - lag else m - lag
        if hi <= lo:
            raise ValueError("lag=%r 超出范围，两路没有重叠段" % (lag,))
        return (x[lo:hi], y[lo + lag : hi + lag])

    def peak_sidelobe_ratio(self, a, b, max_lag):
        """归一化互相关的“主峰 / 最大旁瓣”比值。

        主峰 ±1 个采样内的相邻点视为峰肩，不计入旁瓣；无旁瓣返回 ``inf``。
        大规模输入时，主峰邻域用全分辨率精算、其余延迟沿用块分辨率的得分表
        （偏保守的近似）。该比值为“唯一性校验”指标，与 estimate 结果一致。
        """
        x = _as_floats(a, "a")
        y = _as_floats(b, "b")
        max_lag = _check_max_lag(max_lag, len(x), len(y))
        lag, scored, resolution, fine = _locate(x, y, max_lag, want_fine=True)
        if not scored:
            return 0.0
        if resolution == 1:
            return float(_psr_from(scored, 1))
        # 块分辨率的得分表 + 主峰邻域的全分辨率修正
        merged = [(k * resolution, v) for k, v in scored
                  if abs(k * resolution - lag) > resolution + 1]
        merged.extend(fine or [])
        return float(_psr_from(merged, 1))
