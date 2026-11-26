"""audiolatency 核心 API（初始未实现，仅标准库）。"""


class AudioLatency:
    def estimate(self, a, b, max_lag):
        """估计延迟"""
        raise NotImplementedError

    def align(self, a, b, lag):
        """对齐"""
        raise NotImplementedError
