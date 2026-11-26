# audiodiffuser

## 题面（可直接粘贴）

全通扩散器。约束：每个全通段幅度响应恒为 1（≤1e-9）而相位非平凡；多级串联后能量守恒（≤1e-12）；扩散时间随系数减小而增加（单调）；干湿混合等功率；100 万样本不超过 500 ms；非法系数可区分报错。 工作目录为仓库内的 audiodiffuser/。 验收：cd audiodiffuser && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiodiffuser && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
