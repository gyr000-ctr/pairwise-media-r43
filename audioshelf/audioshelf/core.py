"""audioshelf 核心 API：一阶高架/低架滤波器（仅标准库）。

设计
----
模拟一阶倾斜架（tilt shelf）经双线性变换（BLT, T=2，f0 预扭曲）得到
一阶数字 IIR，H(z) = (b0 + b1*z^-1) / (1 + a1*z^-1)，
f0 恰为半增益点（dB 记法下增益恰为标称值的一半），全频带幅频单调，
极点恒在单位圆内。

低架（low=True）:
    G = 10**(gain_db/20), k = tan(pi*f0/rate) / sqrt(G)
    b0 = (1 + G*k)/(1 + k), b1 = (G*k - 1)/(1 + k), a1 = (k - 1)/(1 + k)
高架（low=False）:
    k = sqrt(G) * tan(pi*f0/rate)
    b0 = (G + k)/(1 + k), b1 = (k - G)/(1 + k), a1 = (k - 1)/(1 + k)

幅频解析式（与 z 变换传递函数 H(e^jw) 恒等）:
    |H(w)| = sqrt((b0^2 + b1^2 + 2*b0*b1*cos w) /
                  (1 + a1^2 + 2*a1*cos w))
"""

import math


def _real_number(value, name):
    """要求实数（bool 按数值接受），复数/非数值抛 TypeError。"""
    if isinstance(value, bool):
        return float(value)
    if isinstance(value, (int, float)):
        return float(value)
    raise TypeError(f"{name} must be a real number, got {type(value).__name__}")


def _finite(value, name):
    """有限实数，否则 ValueError。"""
    value = _real_number(value, name)
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return value


class Shelf:
    """低架/高架一阶滤波器。

    参数
    ----
    rate : int/float
        采样率（Hz），必须为正有限数。
    freq : int/float
        架频率 f0（Hz），必须满足 0 < freq < rate/2；f0 处的 dB
        增益恰为 gain_db 的一半。
    gain_db : int/float
        标称架增益（dB），有限实数，负值为衰减；0 dB 时恒等。
    low : bool
        True 为低架（直流端达到标称增益），False 为高架（奈氏端达到）。
    """

    def __init__(self, rate, freq, gain_db, low=True):
        rate = _finite(rate, "rate")
        if rate <= 0.0:
            raise ValueError(f"rate must be positive, got {rate!r}")

        freq = _finite(freq, "freq")
        if freq <= 0.0:
            raise ValueError(f"freq must be positive, got {freq!r}")
        if freq >= rate / 2.0:
            raise ValueError(
                f"freq must be below Nyquist ({rate / 2.0:g} Hz), got {freq!r}"
            )

        gain_db = _finite(gain_db, "gain_db")
        if not isinstance(low, bool):
            raise TypeError(f"low must be bool, got {type(low).__name__}")

        self.rate = rate
        self.freq = freq
        self.gain_db = gain_db
        self.low = bool(low)
        self._identity = gain_db == 0.0

        if self._identity:
            # 0 dB：解析式下系数恰好退化为 b0=1, b1=a1=0，
            # 显式置位以保证 process 逐样本恒等（容差 0）。
            self.b0, self.b1, self.a1 = 1.0, 0.0, 0.0
            return

        g_lin = 10.0 ** (gain_db / 20.0)
        t = math.tan(math.pi * freq / rate)
        if self.low:
            k = t / math.sqrt(g_lin)
            self.b0 = (1.0 + g_lin * k) / (1.0 + k)
            self.b1 = (g_lin * k - 1.0) / (1.0 + k)
        else:
            k = math.sqrt(g_lin) * t
            self.b0 = (g_lin + k) / (1.0 + k)
            self.b1 = (k - g_lin) / (1.0 + k)
        self.a1 = (k - 1.0) / (1.0 + k)

    def response(self, f):
        """频率 f（Hz）处的幅频响应（线性幅度，float）。

        直接由解析闭式计算，与传递函数 H(e^jw) 恒等。
        """
        f = _finite(f, "f")
        if f < 0.0 or f > self.rate / 2.0:
            raise ValueError(
                f"f must lie in [0, {self.rate / 2.0:g}] Hz, got {f!r}"
            )
        if self._identity:
            return 1.0
        w = 2.0 * math.pi * f / self.rate
        # 半角恒等式（数值稳定，避免低频处 1-cos(w) 的相消误差）:
        #   b0^2+b1^2+2*b0*b1*cos(w) = (b0+b1)^2 - 4*b0*b1*sin^2(w/2)
        #   1+a1^2+2*a1*cos(w)       = (1+a1)^2 - 4*a1*sin^2(w/2)
        s2 = math.sin(w / 2.0)
        s2 *= s2
        b0, b1, a1 = self.b0, self.b1, self.a1
        num = (b0 + b1) * (b0 + b1) - 4.0 * b0 * b1 * s2
        den = (1.0 + a1) * (1.0 + a1) - 4.0 * a1 * s2
        return math.sqrt(max(num, 0.0) / max(den, 1e-300))

    def process(self, samples):
        """对输入序列滤波，返回等长新 list（不修改入参）。

        含 NaN 的样本以 ValueError 拒绝；非数值元素以 TypeError 拒绝。
        """
        if not isinstance(samples, (list, tuple)):
            try:
                iter(samples)
            except TypeError as exc:
                raise TypeError(
                    "samples must be an iterable of real numbers"
                ) from exc

        if self._identity:
            out = []
            for v in samples:
                v = _real_number(v, "sample")
                if math.isnan(v):
                    raise ValueError("samples must not contain NaN")
                out.append(v)
            return out

        b0, b1, c1 = self.b0, self.b1, -self.a1
        out = []
        append = out.append
        # 转置直接 II 型：w[n] = x[n] - a1*w[n-1]; y[n] = b0*w[n] + b1*w[n-1]
        w_prev = 0.0
        for v in samples:
            v = _real_number(v, "sample")
            if math.isnan(v):
                raise ValueError("samples must not contain NaN")
            w = v + c1 * w_prev
            y = b0 * w + b1 * w_prev
            w_prev = w
            append(y)
        return out
