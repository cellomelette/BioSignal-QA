# BioSignal-QA · 生物医学数字信号处理与自动化回归

**如何发现一条看起来正常的 ECG 波形，在峰值检测时却被判定为复数？**

本项目把滤波器设计、PPG / ECG 去噪、频谱检查、R 峰定位和 RR 间期统计组织成一条处理流程。MATLAB 保留了原始算法的主要实现，Python 从滤波器边界公式和具有已知峰位的波形出发，独立核对关键数值。

## 本地复现

在仓库根目录使用 Python 3.11 或 3.12。建议在虚拟环境中运行。

```bash
python -m pip install -r requirements.txt
python -m unittest discover -v
python audit.py
```

[回归脚本](audit.py) · [测试用例](test_audit.py) · [持续集成配置](.github/workflows/regression.yml)

成功时输出 JSON，检查失败时进程以非零状态退出。GitHub Actions 已配置 push 和 pull request 触发。

## 从频率响应到时序断言

| 检查对象 | 验收条件 | Python 复算 |
|---|---|---|
| 切比雪夫 I 型高通 | 通带损失 ≤ 0.8 dB，阻带衰减 ≥ 20 dB | 0.750000 / 30.296372 dB |
| 切比雪夫 II 型低通 | ≤ 1 dB，≥ 25 dB | 0.457214 / 28.000000 dB |
| Butterworth 带通 | ≤ 1 dB，按设计目标 ≥ 44 dB | 1.000000 / 50.049390 dB |
| 单边 FFT | 奇偶长度均保持主频幅值，直流去除，奈奎斯特分量不翻倍 | 通过 |
| 合成 ECG | 32 个已知峰，每个定位误差 ≤ 3 个采样点 | 32 峰，平均 RR 1.000 s |

[历史基准](data/designs.json) 的每行依次为阶数、通带损失和阻带衰减。Python 以截止边界计算理论值，容差为 0.000001 dB。MATLAB 另行扫频检查。

## 缺陷复现

双线性变换可能留下微小虚部。直接对复数差分平方会保留虚部，实数峰值检测器可能拒收。处理时对二阶节系数取实部，用模平方构造能量，在峰值定位前检查包络。Python 测试注入 1e-14 量级的虚部，检查包络与原波形一致，同时拒绝显著复数、NaN 和无穷值。

```bash
python -m unittest test_audit.SignalTests.test_roundoff -v
```

## MATLAB 主流程

进入 [matlab](matlab) 目录执行 `run_pipeline`，需要 Signal Processing Toolbox。入口会生成 32 秒合成信号，比较冲激响应不变法与双线性法，绘制时频图并检查峰数。为便于公开复现，已移除课程文件、外部记录下载和私人录音。PPG 和 ECG 去噪通带上沿分别为 12 Hz 与 35 Hz。

本次发布验证了 Python 参考计算。MATLAB 启动时出现 MathWorks 服务错误 5202，主流程尚未完成运行验收。Python 采用简化峰值参考算法，测试数据仅用于工程回归。
