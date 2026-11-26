# audioshelf

## 题面（可直接粘贴）

高低架滤波器。约束：低架/高架传递函数与解析式一致（≤1e-9）；增益 0 dB 时恒等（≤1e-12）；架频率处增益为标称值的一半（dB 记法）；衰减带单调；100 万样本不超过 400 ms；非法增益可区分报错。 工作目录为仓库内的 audioshelf/。 验收：cd audioshelf && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audioshelf && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
