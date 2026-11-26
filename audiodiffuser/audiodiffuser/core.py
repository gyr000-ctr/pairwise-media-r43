"""audiodiffuser 核心 API（初始未实现，仅标准库）。"""


class Diffuser:
    def __init__(self, delays, coeffs):
        """构造"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError

    def energy(self, samples):
        """能量比"""
        raise NotImplementedError
