# audiosync

## 题面（可直接粘贴）

音视频同步漂移补偿。约束：按媒体时间戳与音频时钟估计漂移率（与真值 ≤0.1%）；补偿后残余偏移 ≤5 ms；漂移率单调时补偿量单调；无漂移时不改变时间轴（≤1e-12）；100 万样本不超过 600 ms；非法时钟可区分报错。 工作目录为仓库内的 audiosync/。 验收：cd audiosync && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiosync && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
