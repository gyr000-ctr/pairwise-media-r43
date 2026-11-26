"""audiosync 核心 API（初始未实现，仅标准库）。"""


class AvSync:
    def __init__(self, tolerance_ms):
        """构造"""
        raise NotImplementedError

    def drift(self, stamps, clock):
        """漂移率"""
        raise NotImplementedError

    def compensate(self, stamps):
        """补偿"""
        raise NotImplementedError
