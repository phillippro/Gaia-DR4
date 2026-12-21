# Flare echoes in AU Mic TESS photometry

## 学生复验任务

[代码检查入口](au-mic-flare-echoes/run.sh) · [报告索引](../README.md)

对齐 TESS、HST 和地面观测的时间系统，只在真正重叠的时间窗比较颜色。先拟合多分量耀斑衰减，再加入延迟回声模板。用错位与注入估计全延迟范围误报率。

**运行前检查**　请在副本中安装本目录 requirements.txt，先阅读 [au-mic-flare-echoes/run.sh](au-mic-flare-echoes/run.sh) 的输入路径和原包说明。不同阶段可能需切换工作目录。原始表不随本指南提供。将长编号按文本读取，记录档案版本、时间系统和单位。

**提交材料**　保留输入清单、运行命令、筛选前后样本数及一张对照图。注明假设、失败案例及仍缺的数据。


[All projects](../README.md)

Run each analysis in its own working directory. The package names identify the original analysis stages. Related stages may retain different versions of the same module. Original notes describe the full data layout. Supply missing observational inputs separately.

| Source package | Starting points and notes |
|---|---|
| [au-mic-flare-echoes](au-mic-flare-echoes/) | [README.md](au-mic-flare-echoes/README.md), [README.txt](au-mic-flare-echoes/README.txt), [README_LCO.txt](au-mic-flare-echoes/README_LCO.txt), [run.sh](au-mic-flare-echoes/run.sh), [archive.py](au-mic-flare-echoes/archive.py) |

Install the Python dependencies with `python -m pip install -r requirements.txt` here. This list comes from static imports. Check any package-specific requirements for version constraints and native libraries.
