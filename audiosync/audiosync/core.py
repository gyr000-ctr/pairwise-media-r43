"""audiosync 核心 API。

按媒体时间戳与音频时钟估计漂移率，并对媒体时间轴做线性补偿。
仅使用 Python 标准库。

模型
----
设媒体时间戳为 ``x``、音频时钟为 ``y``，最小二乘拟合仿射模型::

    y ≈ a + b * x

其中 ``b = 1 + rate``，``rate`` 即漂移率（相对速率误差）。``drift()``
返回 ``rate``；``compensate()`` 在漂移非零时把媒体时间戳映射到音频时钟
时间轴（``a + b * x``），在漂移为零时原样返回输入时间轴。
"""

import math
import operator

__all__ = [
    "AvSync",
    "AvSyncError",
    "InvalidToleranceError",
    "LengthMismatchError",
    "InvalidTimestampError",
    "InvalidClockError",
    "DegenerateClockError",
]

# 小于该阈值的漂移率视为零漂移：此时补偿必须严格不改变时间轴。
_ZERO_DRIFT = 1e-12


class AvSyncError(ValueError):
    """audiosync 参数或输入错误的基类。

    继承 ``ValueError``，便于调用方统一捕获；具体子类用于区分错误来源。
    """


class InvalidToleranceError(AvSyncError):
    """容差非法（非数值、非有限或不为正）。"""


class LengthMismatchError(AvSyncError):
    """媒体时间戳与音频时钟长度不一致。"""


class InvalidTimestampError(AvSyncError):
    """媒体时间戳非法（含非有限值）。"""


class InvalidClockError(AvSyncError):
    """音频时钟非法（含非有限值）。"""


class DegenerateClockError(InvalidClockError):
    """时钟退化：样本过少或时间戳方差为零，无法估计漂移率。"""


def _as_sequence(values, name, error_cls):
    """把可迭代对象规范为支持 ``len``/下标访问的序列。"""
    if isinstance(values, (str, bytes, bytearray)):
        raise error_cls("%s 必须是数值序列，不能是字符串" % name)
    try:
        len(values)
    except TypeError:
        try:
            values = list(values)
        except TypeError:
            raise error_cls("%s 必须是数值序列" % name) from None
    return values


def _check_finite(values, name, error_cls):
    """校验序列中每个元素都是有限实数，否则抛出指定错误。"""
    try:
        for value in values:
            if not math.isfinite(value):
                raise error_cls("%s 含非有限值（nan/inf）" % name)
    except TypeError:
        raise error_cls("%s 必须是实数序列" % name) from None


class AvSync:
    """音视频漂移估计与补偿。"""

    def __init__(self, tolerance_ms):
        """构造。

        Args:
            tolerance_ms: 允许的残余偏移（毫秒），必须是有限正数。

        Raises:
            InvalidToleranceError: 容差不是有限正数。
        """
        if isinstance(tolerance_ms, (bool, str, bytes, bytearray)):
            raise InvalidToleranceError("容差必须是有限正数")
        try:
            tolerance = float(tolerance_ms)
        except (TypeError, ValueError, OverflowError):
            raise InvalidToleranceError("容差必须是有限正数") from None
        if not math.isfinite(tolerance) or tolerance <= 0.0:
            raise InvalidToleranceError("容差必须是有限正数")
        self.tolerance_ms = tolerance

        self._fitted = False
        self._slope = 1.0
        self._intercept = 0.0
        self._rate = 0.0
        self._stamps = None
        self._clock = None
        self._residual = None

    # ------------------------------------------------------------------
    # 漂移率估计
    # ------------------------------------------------------------------
    def drift(self, stamps, clock):
        """估计漂移率。

        Args:
            stamps: 媒体时间戳序列（毫秒）。
            clock: 同时刻的音频时钟读数序列（毫秒），与 ``stamps`` 等长。

        Returns:
            漂移率 ``b - 1``，其中 ``b`` 是 ``clock`` 对 ``stamps`` 的
            最小二乘斜率。

        Raises:
            LengthMismatchError: 两个序列长度不一致。
            InvalidTimestampError: 时间戳含非有限值或非数值。
            InvalidClockError: 时钟含非有限值或非数值。
            DegenerateClockError: 样本过少或时间戳方差为零。
        """
        stamps = _as_sequence(stamps, "媒体时间戳", InvalidTimestampError)
        clock = _as_sequence(clock, "音频时钟", InvalidClockError)
        n = len(stamps)
        if n != len(clock):
            raise LengthMismatchError(
                "媒体时间戳长度 %d 与音频时钟长度 %d 不一致"
                % (n, len(clock))
            )
        _check_finite(stamps, "媒体时间戳", InvalidTimestampError)
        _check_finite(clock, "音频时钟", InvalidClockError)
        if n < 2:
            raise DegenerateClockError("至少需要 2 个样本才能估计漂移率")

        # 用 math.fsum 做补偿求和，减小长序列的累积误差。
        try:
            sx = math.fsum(stamps)
            sy = math.fsum(clock)
            sxx = math.fsum(map(operator.mul, stamps, stamps))
            sxy = math.fsum(map(operator.mul, stamps, clock))
        except (OverflowError, ValueError):
            raise DegenerateClockError("时间戳或时钟数值过大，无法估计漂移率") from None

        # b = (n*Sxy - Sx*Sy) / (n*Sxx - Sx^2)
        den = n * sxx - sx * sx
        if not math.isfinite(den) or den <= 0.0:
            raise DegenerateClockError("媒体时间戳方差为零，无法估计漂移率")
        slope = (n * sxy - sx * sy) / den
        if not math.isfinite(slope):
            raise DegenerateClockError("漂移率不可用（数值溢出或退化）")
        # 时钟必须随媒体时间前进；否则补偿会反转时间轴，破坏单调性。
        if slope <= 0.0:
            raise DegenerateClockError("音频时钟不随媒体时间前进，漂移率非法")

        intercept = (sy - slope * sx) / n

        self._fitted = True
        self._slope = slope
        self._intercept = intercept
        self._rate = slope - 1.0
        self._stamps = stamps
        self._clock = clock
        self._residual = None
        return float(self._rate)

    # ------------------------------------------------------------------
    # 补偿
    # ------------------------------------------------------------------
    def compensate(self, stamps):
        """按最近一次估计的漂移率补偿媒体时间轴。

        漂移率为零时不改变时间轴；否则将时间戳映射到音频时钟时间轴。
        不修改输入序列。未调用 ``drift()`` 时视为零漂移。

        Args:
            stamps: 待补偿的媒体时间戳序列。

        Returns:
            与 ``stamps`` 等长的 ``float`` 列表。

        Raises:
            InvalidTimestampError: 时间戳含非有限值或非数值。
        """
        stamps = _as_sequence(stamps, "媒体时间戳", InvalidTimestampError)
        _check_finite(stamps, "媒体时间戳", InvalidTimestampError)

        # 零漂移：严格保持时间轴不变（逐元素精确等于输入）。
        if not self._fitted or abs(self._rate) <= _ZERO_DRIFT:
            return [float(value) for value in stamps]

        slope = self._slope
        intercept = self._intercept
        return [intercept + slope * value for value in stamps]

    # ------------------------------------------------------------------
    # 残余偏移
    # ------------------------------------------------------------------
    def residual_ms(self):
        """最近一次拟合的最大残余偏移（毫秒）。

        即 ``max |clock - (a + b*stamps)|``，非负；尚未估计漂移时为 0.0。
        """
        if not self._fitted:
            return 0.0
        if self._residual is None:
            intercept = self._intercept
            slope = self._slope
            worst = 0.0
            for x, y in zip(self._stamps, self._clock):
                error = abs((intercept + slope * x) - y)
                if error > worst:
                    worst = error
            self._residual = float(worst)
        return self._residual
