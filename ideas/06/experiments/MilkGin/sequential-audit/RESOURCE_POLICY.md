# 计算资源约定（本方向所有脚本必须遵守）

- 执行环境：本地 Windows（DESKTOP-DOFJT7I，i9-12900H 20 逻辑核 / 32GB，桌面交互同机）。
- 禁止把重计算、枚举、验证脚本放到云主机 vm（2 核 / 3GB，且无产物）。
- 并行度上限：BLAS 线程 `OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=MKL_NUM_THREADS=4`；multiprocessing Pool ≤ 12 进程；同一时刻只跑 1 个重计算进程，留 4–8 核给桌面。
- 长任务：后台运行 + 进度写本地日志（`python x.py > run.log 2>&1`），不要阻塞对话；大输出落本地文件，不往对话里贴大段文本。
- 每次重跑前先看有没有同脚本在跑（`Get-CimInstance Win32_Process -Filter "Name='python.exe'"`），避免重复堆进程。