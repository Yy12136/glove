# 双目视觉惯性里程计（VIO）

使用 RGB CAM1、CAM3 和 IMU0（CS0）的陀螺仪与加速度计，输出设备 IMU 在局部世界系中的位姿。基于 [Basalt](https://github.com/VladyslavUsenko/basalt)，包含几何引导双目匹配、新双目点补充和实时估计器。无需动捕输入。仓库不包含录制数据、设备专属标定、板端采集软件或 WRIST 跟踪。

## 安装

建议 Linux x86_64、Python 3.10、CMake 3.25+、Ninja、GCC/G++、Git、pkg-config 和 Basalt 的系统依赖（包括 libudev-dev）。首次构建需联网下载固定版本 Basalt、子模块和 vcpkg 依赖。请在干净目录构建，脚本不会覆盖已有估计器。

```bash
git clone https://github.com/Yy12136/glove.git
cd glove
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash build.sh
```

准备本机的两个路径（下方命令共用），每次运行指定一个不存在的输出目录：

```bash
CAL=/path/to/camera_calibration.json
LV2=/path/to/capture.lv2bin
```

- 输入为单次完整 LV2 会话，含会话头、双目 JPEG、已校准的 IMU0（node 0）和结束标记。不是 MP4 或 MCAP。
- 标定的 device_id 必须匹配。reference_frame.cs 为 0；cameras 按编号排列。CAM1/3 为 1280×1024、无后旋转、opencv_fisheye，提供 K、D（k1…k4）、T_cam_imu（IMU0 → 相机，米）及非空 timeshift_cam_imu_s（秒）。程序取双目时间偏移均值，应用一次。
- IMU 默认频率 460.66 Hz，噪声参数见 vio.py 的 prepare；更换硬件时请核对。

## 实时 VIO

先用采集软件开始新录制，确保它持续追加并刷新同一个 LV2 文件。文件一创建就运行：

```bash
python vio.py live --follow --input "$LV2" --calibration "$CAL" --out runs/live
```

另开终端，在仓库根目录查看实时位姿：

```bash
tail -F runs/live/live_states.jsonl
```

该命令不控制板子，也不打开图像窗口。它从文件开头读取；若启动较晚，积压数据可能导致丢帧。停止采集后让录制软件写完结束标记，程序自动退出；等不到新字节 30 秒会报错。若采集软件只在结束后写文件，请改用实时二进制管道：

```bash
mkfifo /tmp/vio-input.fifo
python vio.py live --calibration "$CAL" --out runs/pipe < /tmp/vio-input.fifo
```

在另一终端让采集端向该 FIFO 写入纯 LV2 会话字节流，不夹杂日志或 USB 管理协议。不能直接把串口当作 LV2 流。

## 已录数据：1 倍速回放和离线计算

```bash
python vio.py replay --input "$LV2" --calibration "$CAL" --out runs/replay
python vio.py offline --input "$LV2" --calibration "$CAL" --out runs/offline
```

回放按时间戳送入实时估计器，不反向修正已输出的结果。离线模式会展开图像，需预留磁盘空间。可加 `--seconds 4` 做短测；这不会检查完整会话尾部。实时和回放默认网格 64，离线默认 40，可用 `--grid 40` 或 `--grid 64` 统一。

## 结果

- 实时/回放：`live_states.jsonl` 的 T_world_ego_imu 表示 IMU 到局部世界系的变换；查看 `live_drops.jsonl` 和 `live_engine_summary.json` 判断处理是否跟得上。实时队列过载时会跳帧。
- 离线：`trajectory.csv`（时间戳 ns、位置 xyz 米、四元数 qw qx qy qz）。
- 通用：`counts.json` 查看输入对数、被拒绝的 IMU 和未配对图像等；`vio.log` 查看运行日志。CRC 错误或会话不完整时请检查数据源。

本地用已有 Basalt 构建和一段录制数据做过短测。实时入口用录制流验证，未验证板端实时吞吐或全新系统从零构建。Basalt 许可见 LICENSE.basalt。
