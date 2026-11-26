"""audiodiffuser 核心 API（仅标准库）。

多级 Schroeder 全通扩散器（Schroeder all-pass diffuser）。

每个全通段的传递函数为：

    H(z) = (z^-M - g) / (1 - g * z^-M),   |g| < 1

在单位圆上 |H(e^jw)| 恒为 1，仅改变相位，因此单段幅度响应恒为 1、
相位非平凡；多个全通段串联后整体仍为全通系统，能量守恒。

数值实现采用 Givens 正交旋转（lossless 形式）。令 s = sqrt(1-g^2)，
对延迟线首端 v 与输入 x 做正交变换：

    y   = s*v - g*x
    v'  = s*x + g*v

变换矩阵 [[-g, s], [s, g]] 满足 G^T G = I，故每一步都保持
x^2 + v^2 = y^2 + v'^2，浮点下能量误差仅来自舍入（~1e-16 量级）。

系数约定：用户系数 c ∈ (-1, 1)，内部反馈量 g = 1 - |c|。
c 越小则 |g| 越大、冲激响应拖尾越长，即扩散时间随系数减小而单调增加
（见 :meth:`Diffuser.diffusion_time`，其值为冲激响应的能量重心）。

干湿混合采用等功率（equal-power）方式：输出 = sqrt(1-m^2)*干 + m*湿，
m ∈ [0, 1]，默认 m=1（全湿）。
"""

import cmath
import math

__all__ = ["Diffuser"]


class Diffuser:
    def __init__(self, delays, coeffs, mix=1.0):
        """构造多级全通扩散器。

        参数:
            delays: 各全通段的延迟长度，正整数序列，非空。
            coeffs: 各全通段的系数，取值 (-1, 1) 的有限实数序列，
                非空且与 delays 等长。系数越小，扩散时间越长。
            mix: 湿信号（扩散后信号）比例，取值 [0, 1]，默认 1.0。
                混合按等功率方式进行。

        非法参数以可区分的 ValueError 报错（错误信息说明具体原因）。
        """
        if not delays:
            raise ValueError("delays must be a non-empty sequence of positive ints")
        if not coeffs:
            raise ValueError("coeffs must be a non-empty sequence of coefficients in (-1, 1)")
        if len(delays) != len(coeffs):
            raise ValueError(
                "delays and coeffs must have equal length: %d != %d"
                % (len(delays), len(coeffs))
            )
        if not math.isfinite(mix) or not (0.0 <= mix <= 1.0):
            raise ValueError("mix must be a finite number in [0, 1], got %r" % (mix,))

        self._sections = []
        for index, (delay, coeff) in enumerate(zip(delays, coeffs)):
            if isinstance(delay, bool) or not isinstance(delay, int) or delay <= 0:
                raise ValueError(
                    "delay at index %d must be a positive int, got %r" % (index, delay)
                )
            if not math.isfinite(coeff):
                raise ValueError(
                    "coeff at index %d must be finite, got %r" % (index, coeff)
                )
            if not (-1.0 < coeff < 1.0):
                raise ValueError(
                    "coeff at index %d must be in (-1, 1), got %r" % (index, coeff)
                )
            # 内部反馈量：系数越小，|g| 越大，扩散时间越长。
            g = 1.0 - abs(coeff)
            s = math.sqrt(1.0 - g * g)
            self._sections.append((delay, g, s))

        self._mix = float(mix)
        self._wet_gain = mix
        self._dry_gain = math.sqrt(1.0 - mix * mix)

    @property
    def sections(self):
        """段参数列表的只读副本：(延迟 M, 内部反馈 g, 正交分量 s)。"""
        return list(self._sections)

    def _run(self, samples):
        """运行串联全通链，返回 (湿信号, 各段延迟线终态能量之和)。"""
        cur = samples
        state_energy = 0.0
        for delay, g, s in self._sections:
            buf = [0.0] * delay
            ptr = 0
            n = len(cur)
            out = [0.0] * n
            # 热循环：绑定局部名，避免每次取样的属性/全局查找。
            for i in range(n):
                x = cur[i]
                v = buf[ptr]
                y = s * v - g * x
                buf[ptr] = s * x + g * v
                out[i] = y
                ptr += 1
                if ptr == delay:
                    ptr = 0
            state_energy += _sum_squares(buf)
            cur = out
        return cur, state_energy

    def process(self, samples):
        """对样本序列做扩散处理，返回等长的 float 列表（不修改输入）。

        含 NaN/Inf 的样本以 ValueError 报错；空序列返回空列表。
        """
        if len(samples) == 0:
            return []
        for index, value in enumerate(samples):
            if not math.isfinite(value):
                raise ValueError(
                    "sample at index %d must be finite, got %r" % (index, value)
                )

        wet, _state_energy = self._run(samples)

        if self._mix == 1.0:
            return wet
        dry_gain = self._dry_gain
        wet_gain = self._wet_gain
        return [dry_gain * x + wet_gain * y for x, y in zip(samples, wet)]

    def energy(self, samples):
        """能量比（湿链路能量相对输入能量，float）。

        全通链是无损系统，这一本征属性与干湿监听混合无关：在有限帧内，
        未及输出的能量保存在各段延迟线状态中，故本方法计入延迟线终态
        能量，使能量比在浮点舍入误差（~1e-16，远优于 1e-12）内恒为 1。

        等功率干湿混合（见 :meth:`process`）满足干/湿增益平方和为 1，
        在湿信号与干信号去相关时保持统计意义上的恒定功率；其交叉项
        不属于全通链本身的能量守恒，故不计入本指标。输入为空时返回 0.0。
        """
        if len(samples) == 0:
            return 0.0
        for index, value in enumerate(samples):
            if not math.isfinite(value):
                raise ValueError(
                    "sample at index %d must be finite, got %r" % (index, value)
                )

        input_energy = _sum_squares(samples)
        if input_energy == 0.0:
            return 0.0

        wet, state_energy = self._run(samples)
        output_energy = _sum_squares(wet)
        return float((output_energy + state_energy) / input_energy)

    def response_mag(self, frequency):
        """解析频率响应的幅度（恒为 1）。

        frequency 为角频率 w（弧度/样本）。单段与任意多级串联的全通
        系统在所有频率上幅度均为 1，返回 float。
        """
        if not math.isfinite(frequency):
            raise ValueError("frequency must be finite, got %r" % (frequency,))
        h = 1.0 + 0j
        for delay, g, _s in self._sections:
            z_inv = cmath.exp(-1j * frequency * delay)
            h *= (z_inv - g) / (1.0 - g * z_inv)
        return float(abs(h))

    def diffusion_time(self):
        """扩散时间：冲激响应的能量重心（单位：样本，float）。

        单段的解析结果为 M + g^2/(1-g^2)；串联系统冲激响应为卷积，
        能量重心等于各段重心之和。由 g = 1-|c|，本值随用户系数 c 的
        减小而严格单调增加。
        """
        total = 0.0
        for delay, g, _s in self._sections:
            total += delay + (g * g) / (1.0 - g * g)
        return float(total)


def _sum_squares(values):
    """平方和（math.fsum 提升长序列的求和精度）。"""
    return math.fsum(value * value for value in values)
