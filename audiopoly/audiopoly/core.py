"""audiopoly 多相有理比重采样（仅标准库）。

实现思路
--------
有理比 L/M 重采样等价于：先在输入样本间插入 L-1 个零（上采样 L 倍），
用一个低通原型 FIR 滤除镜像并补偿抽取混叠，再每 M 个取一个。
直接构造零插补序列代价高昂，这里把原型滤波器拆成 L 个多相分支，
每个输出样本只做一次长度 T 的点积。

- 原型滤波器：Kaiser 窗加窗 sinc，数字截止频率 pi/max(L, M)，
  通带直流增益为 L（补偿零插补带来的 1/L 频谱衰减）。
- 输出长度严格为 ceil(n*L/M)。
- 边界按零填充处理，滤波器以因果方式运行（群延迟见 :meth:`Polyphase.group_delay`）。

只使用 Python 标准库（math、operator）。
"""

import math
import operator

__all__ = [
    "Polyphase",
    "PolyphaseError",
    "InvalidRatioError",
    "InvalidTapsError",
]

_mul = operator.mul

# Kaiser 设计目标阻带衰减（dB）。88 dB 相对 80 dB 验收线留有裕量。
_KAISER_BETA = 8.9
# 原型抽头总数的绝对下限系数：N >= _TAP_FLOOR_C * max(L, M)，
# 保证在 taps 较小（如 8/16）时通带纹波仍 <= 0.1 dB。
_TAP_FLOOR_C = 16


class PolyphaseError(ValueError):
    """Polyphase 参数非法的基类（可与普通 ValueError 区分捕获）。"""


class InvalidRatioError(PolyphaseError):
    """上采样/下采样比例非法（非正整数）。"""


class InvalidTapsError(PolyphaseError):
    """抽头数非法（非正整数）。"""


def _bessel_i0(x):
    """第一类修正零阶贝塞尔函数 I0(x)，幂级数实现。"""
    term = 1.0
    total = 1.0
    z = x * x / 4.0
    k = 1
    while True:
        term *= z / (k * k)
        total += term
        if term <= 1e-22 * total:
            break
        k += 1
    return total


def _kaiser_window(length, beta):
    """长度为 length 的对称 Kaiser 窗。"""
    if length == 1:
        return [1.0]
    denom = _bessel_i0(beta)
    window = [0.0] * length
    last = length - 1
    for i in range(length):
        r = 2.0 * i / last - 1.0
        arg = beta * math.sqrt(max(0.0, 1.0 - r * r))
        window[i] = _bessel_i0(arg) / denom
    return window


def _choose_tap_count(up, down, taps):
    """计算实际每相抽头数 T（原型总长 N = up*T，取 up 的整数倍）。"""
    k = max(up, down)
    n_total = max(up * taps, _TAP_FLOOR_C * k)
    # 向上取整到 up 的倍数，保证可均匀拆成 up 个分支。
    per_phase = (n_total + up - 1) // up
    return per_phase


def _build_prototype(up, per_phase, k):
    """构造归一化低通原型滤波器 h（长度 up*per_phase，直流增益 up）。

    截止数字频率为 pi/k（k=max(up,down)），加 Kaiser 窗。
    """
    length = up * per_phase
    window = _kaiser_window(length, _KAISER_BETA)
    alpha = (length - 1) / 2.0
    h = [0.0] * length
    for i in range(length):
        t = i - alpha
        x = math.pi * t / k
        if abs(t) < 1e-12:
            sinc = 1.0
        else:
            sinc = math.sin(x) / x
        h[i] = sinc * window[i]
    # 归一化使直流增益为 up（零插补后基带需要 up 倍补偿）。
    scale = up / sum(h)
    return [c * scale for c in h]


class Polyphase:
    """有理比 L/M 多相重采样器。

    参数
    ----
    up:
        上采样因子 L（正整数）。
    down:
        下采样因子 M（正整数）。
    taps:
        每个多相分支的抽头数下限（正整数）。实际抽头可能为满足
        通带纹波/镜像抑制指标而自动增大。
    """

    def __init__(self, up, down, taps):
        up, down, taps = self._validate(up, down, taps)

        self._up = up
        self._down = down
        self._taps_request = taps

        g = math.gcd(up, down)
        self._L = up // g
        self._M = down // g

        self._T = _choose_tap_count(self._L, self._M, taps)
        self._N = self._L * self._T
        k = max(self._L, self._M)
        h = _build_prototype(self._L, self._T, k)

        # 分支 j（j = 输出相位 (mM) mod L）的系数。
        # 原型项 h[L*r + j] 对应输入 x[q-r]；滑动窗口 win 按
        # [x[q-T+1], ..., x[q]] 排列，故偏移 p（0=最旧）对应 r=T-1-p。
        self._branches = tuple(
            tuple(h[self._L * (self._T - 1 - p) + j] for p in range(self._T))
            for j in range(self._L)
        )

        # 调度表：一个完整的 M 输入周期恰好产生 L 个输出。
        # 输出 m 锚定到输入 q=floor(mM/L)，分支 j=(mM) mod L。
        # 把每个输出按 q mod M 归入对应输入槽，热循环只需顺序遍历，避免乘除。
        slots = [[] for _ in range(self._M)]
        for m in range(self._L):
            nn = m * self._M
            j = nn % self._L
            q = nn // self._L
            slots[q % self._M].append(self._branches[j])
        self._slots = tuple(tuple(s) for s in slots)

    @staticmethod
    def _validate(up, down, taps):
        if not isinstance(up, int) or isinstance(up, bool):
            raise InvalidRatioError("up 必须为正整数，得到 %r" % (up,))
        if not isinstance(down, int) or isinstance(down, bool):
            raise InvalidRatioError("down 必须为正整数，得到 %r" % (down,))
        if up <= 0:
            raise InvalidRatioError("up 必须为正整数，得到 %d" % up)
        if down <= 0:
            raise InvalidRatioError("down 必须为正整数，得到 %d" % down)
        if not isinstance(taps, int) or isinstance(taps, bool):
            raise InvalidTapsError("taps 必须为正整数，得到 %r" % (taps,))
        if taps <= 0:
            raise InvalidTapsError("taps 必须为正整数，得到 %d" % taps)
        return up, down, taps

    def group_delay(self):
        """滤波器群延迟，以输出采样点为单位（浮点数）。

        对称 FIR 原型长度 N=L*T，在上采样率下延迟 (N-1)/2 个样本，
        换算到输出采样率为 (N-1)/(2M)。
        """
        return float((self._N - 1) / (2.0 * self._M))

    def process(self, samples):
        """对输入样本序列做多相重采样。

        返回长度为 ceil(n*L/M) 的 list[float]。输入为空时返回空列表。
        遇到 NaN 输入抛出 ValueError。
        """
        if samples is None:
            raise ValueError("samples 不能为 None")
        n = len(samples)
        if n == 0:
            return []

        L = self._L
        M = self._M
        T = self._T
        slots = self._slots
        n_out = -(-n * L // M)  # ceil(n*L/M)

        # 固定长度滑动窗口，初始为零（因果，前置零填充）。
        win = [0.0] * T
        out = [0.0] * n_out
        pop = win.pop
        append = win.append

        m = 0          # 已产生的输出计数
        k = 0          # 当前输入在 M 周期中的槽位
        dot = sum
        mm = _mul

        # 热循环优化：首元素为 float 时（最常见，含纯 float 与 float 起头的
        # 数值混合序列）跳过逐元素类型判断与 float() 转换。点积系数均为 float，
        # 即使窗口混入 int，mul(float, int) 仍得 float，输出类型不受影响。
        # 首元素非 float（如全 int）时走逐元素 float() 转换的通用路径。
        if isinstance(samples[0], float):
            for v in samples:
                if v != v:  # NaN 检测（NaN 是唯一不等于自身的浮点数）
                    raise ValueError("输入样本包含 NaN")
                pop(0)
                append(v)
                # 锚点等于当前输入下标的所有输出（顺序与槽内预计算一致）。
                for branch in slots[k]:
                    out[m] = dot(map(mm, branch, win))
                    m += 1
                k += 1
                if k == M:
                    k = 0
        else:
            for v in samples:
                fv = float(v)  # int 等数值类型转换；非法类型由 float() 抛出
                if fv != fv:
                    raise ValueError("输入样本包含 NaN")
                pop(0)
                append(fv)
                for branch in slots[k]:
                    out[m] = dot(map(mm, branch, win))
                    m += 1
                k += 1
                if k == M:
                    k = 0

        # 末尾：最后一个输出的锚点可能等于 n（引用尚不存在的输入，按零填充）。
        # 该输出索引为 m，其分支相位 j=(mM) mod L；窗口最新样本位置视为 0。
        if m < n_out:
            branch = self._branches[(m * M) % L]
            if T > 1:
                out[m] = dot(map(mm, branch[:T - 1], win[:T - 1]))
            else:
                out[m] = 0.0
            m += 1

        return out
