"""统一的路径与模块引导：所有脚本都从这里拿 ROOT、输出目录、标定 json

子目录分工：
  core    算法（滤波器、全链路）
  sim     仿真量测生成
  io      真实数据读入
  calib   R/Q 标定
  eval    滤波复核与模型判决
  run     一键入口
  verify  判据自证
  config  标定结果 json
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))          # code/KalmanFilter
ROOT = os.path.dirname(os.path.dirname(HERE))               # 项目根
CODE_ROOT = os.path.dirname(HERE)                           # code
CONFIG = os.path.join(HERE, "config")
RES = os.path.join(ROOT, "doc", "res")
TUNE_JSON = os.path.join(CONFIG, "tune_result.json")
TUNE_JSON_REAL = os.path.join(CONFIG, "tune_result_real.json")

for _m in ("core", "sim", "io", "calib", "eval", "run", "verify"):
    _p = os.path.join(HERE, _m)
    if _p not in sys.path:
        sys.path.append(_p)
