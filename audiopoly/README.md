# audiopoly

## 题面（可直接粘贴）

多相重采样。约束：有理比 L/M 精确（输出长度 = ceil(n·L/M)）；镜像抑制 ≥80 dB（与单级插值对照）；通带纹波 ≤0.1 dB；与解析正弦重采样对照 SNR ≥80 dB；100 万样本不超过 800 ms；非法比例可区分报错。 工作目录为仓库内的 audiopoly/。 验收：cd audiopoly && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiopoly && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
