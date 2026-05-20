# 力分析 Python 版

本目录对应原 C 版动态静力分析功能。

## 文件

- `subk.py`：`SUBK.C` 的 Python 版杆组运动分析库，先求位置、速度、加速度。
- `subf.py`：`SUBF.C` 的 Python 版杆组动态静力分析库。
- `main_force.py`：力分析主程序，通过 `from subk import ...` 和 `from subf import ForceModel` 调用子程序。
- `mechanism_config.json`：力分析参数配置。

## 运行

```powershell
cd .\python_force_analysis
python .\main_force.py
```

只输出数据、不画图：

```powershell
python .\main_force.py --no-plots
```

输出在：

```text
results/file02.txt
results/file02.csv
results/plots_force/
```
