"""audiopoly 核心 API（初始未实现，仅标准库）。"""


class Polyphase:
    def __init__(self, up, down, taps):
        """构造"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError

    def group_delay(self):
        """群延迟"""
        raise NotImplementedError
