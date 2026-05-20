# 运动分析 Python 版

本目录对应原 C 版运动分析功能。

## 文件

- `subk.py`：`SUBK.C` 的 Python 版杆组运动分析库。
- `main_motion.py`：运动分析主程序，通过 `from subk import ...` 调用杆组函数。
- `mechanism_config.json`：运动分析参数配置。

## 运行

```powershell
cd .\python_motion_analysis
python .\main_motion.py
```

只输出数据、不画图：

```powershell
python .\main_motion.py --no-plots
```

输出在：

```text
results/file01.txt
results/file01.csv
results/plots/
```
