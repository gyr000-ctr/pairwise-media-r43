# audiolatency

## 题面（可直接粘贴）

延迟估计与对齐。约束：用互相关估计两路延迟且与真值差 ≤1 采样；对齐后残余延迟 ≤1 采样；延迟为负（后者领先）时同样成立；相关峰唯一性用峰值旁瓣比校验（≥2）；100 万样本不超过 700 ms；非法最大延迟可区分报错。 工作目录为仓库内的 audiolatency/。 验收：cd audiolatency && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiolatency && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
