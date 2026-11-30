# Gaussian / LSF 光敏剂计算管线

本项目包含 SMILES 到 Gaussian 输入、LSF 提交、作业管理、结果回收和汇总的工作流。双击 `start_dft_gui.bat` 即可启动图形界面。

### 在新电脑上初始化

本程序需要本机安装 Python，发行文件夹不包含解释器。建议安装 64 位 Python 3.11 或 3.12（包含 pip、Tcl/Tk，勾选 Add Python to PATH），然后双击 `start_dft_gui.bat`。脚本会在本电脑创建 `.venv` 并安装依赖；不要从别的电脑复制 `.venv`。

若遇到 `No suitable Python runtime found`，可能是尚未安装 Python，或启动器请求的版本未安装。更新后的初始化脚本会继续查找 PATH、Python launcher 和常见安装位置，不会因首个版本不存在而直接退出。也可在 PowerShell 中明确指定解释器：

```powershell
.\start_dft_gui.bat -PythonExe "C:\你的Python安装目录\python.exe"
```

只检查解释器、不安装依赖或启动 GUI：

```powershell
.\start_dft_gui.bat -CheckRuntimeOnly
```

若复制过旧 `.venv` 导致无法启动，先将其改名为 `.venv_old`，再运行初始化；不要改动计算结果目录。

## 当前计算流程

主流程采用三态自由能路线。每个分子生成七个可独立提交的阶段：

1. `s0_opt`：中性基态几何优化与频率计算。
2. `s0_sp`：从 S0 优化检查点计算高精度单点能。
3. `ox_opt`、`ox_sp`：氧化态优化/频率和单点能。
4. `red_opt`、`red_sp`：还原态优化/频率和单点能。
5. `td`：从 S0 优化检查点计算垂直 TD-DFT 激发态。

单点作业依赖同一电荷态的优化/频率作业；氧化态和还原态优化以及 TD-DFT 都依赖 `s0_opt`，三个单点再分别依赖对应优化。批次工作流向 LSF 提交一个批次级控制作业，由其登记全部七个 Gaussian 子作业；桌面端不轮询等待后续提交。作业管理页集中选择批次、提交/续跑条件工作流、刷新批次状态、重建汇总和删除本地批次，也可单独提交各阶段。“一体化单任务”为每个分子提交一个含七个 Link1 阶段的 Gaussian 作业，顺序运行完整流程。Multiwfn 暂时不参与 Gaussian 提交、集群执行或结果回收，只能在独立页面手动分析。优化输出提供热 Gibbs 修正，单点输出提供电子能；汇总用两者构造各态 composite Gibbs 能并给出氧化/还原能差。优化收敛和虚频会单独检查，存在虚频的结果需进一步审查。TD-DFT 得到的是 S0 几何上的垂直激发能，并非 `E00`。

计算方法、基组、溶剂模型、溶剂和色散修正可在 GUI 中按优化/频率、单点和 TD-DFT 阶段分别设置。三种电荷态共用优化阶段的方法设置；提交前应核对电荷和多重度是否适合目标分子。电子-空穴描述符由 Multiwfn 独立模块分析。

首批配置保留项目原有的核数、内存和 LSF 队列设置；请在提交前按实际集群要求核实资源参数。

## 桌面界面

双击 `start_dft_gui.bat`，或在 PowerShell 中运行：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\dft_gui.py
```

GUI 使用标签页管理：

- **分子与计算**：选择 CSV、生成输入、预览结构、提交条件自由能工作流或一体化 Gaussian 作业，也可单独提交阶段。
- **计算与资源设置**：调整 Gaussian 方法、色散、队列、核数、内存、scratch 和附加 LSF 指令。
- **集群连接**：设置 SSH 主机、用户名、端口、认证方式、密钥和远程作业目录。
- **作业管理**：集中管理本地批次和分阶段作业；选择批次后可提交/续跑条件工作流、刷新集群状态、重建汇总或删除本地批次，也可查看 `bjobs`、查询详情并取消作业。
- **结果浏览**：扫描集群工作目录中的 `.out`、`.err`、`.chk` 和 `.fchk`，可按文件类型筛选；选中文件后可下载到对应的本地分子目录。

首次保存时会在本目录创建 `config.json`。勾选“使用当前 Windows 用户加密保存密码”后，GUI 会用 Windows DPAPI 将密码写成当前用户可解密的 `dpapi:` 密文；明文密码和运行时 `_password` 不会写入配置。换到其他 Windows 用户或机器后需要重新输入密码。密码 SSH 需要安装 Paramiko：

```powershell
.\.venv\Scripts\python.exe -m pip install -r .\dft_pipeline\requirements.txt
```

密钥认证使用 Windows OpenSSH；可填写密钥路径，也可使用 `~/.ssh/config` 中的主机别名。保存密码后重新打开配置时，GUI 会在当前 Windows 账户下解密并在内存中使用。远程作业目录保持空白，需在确认目标目录后再填写。

### SSH 连接与离线 summary

密码登录下，一次批量上传、下载或 CLI 操作复用同一个 SSH 连接和 SFTP 通道，不再逐文件重新登录。连接有保活，并在本机串行建立；握手、认证失败或传输中断后停止本次连接操作，不自动重连，也不自动更换 IP。GUI 和 CLI 子进程共享至少 30 秒的连接暂停；这个时间只是客户端的最短等待时间，不表示集群端的限制已经解除。后台状态查询失败立即停止监测，需要手动恢复，已提交作业继续在集群运行。

“结果浏览”可勾选“Summary 仅使用已下载文件（离线，不连接集群）”，使用选中文件对应的本地副本；也可点击“选择本地 .out 生成 summary…”。离线解析不验证密码、不连接集群，同时生成完整和 terse 两份表。匹配不到 LSF 日志时，实际用时留空；在线生成 summary 时，可选 LSF 日志下载失败也会保留 Gaussian 结果。怀疑连接受限时请使用离线功能，避免反复测试不同 IP；是否被封禁需要集群管理员日志确认。

## 命令行

配置方法与远程路径：

```powershell
Copy-Item .\dft_pipeline\config.example.json .\dft_pipeline\config.json
```

RDKit 已安装在项目 `.venv` 中。生成首批输入：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json prepare --csv .\dft_pipeline\molecules.csv
```

以下 benchmark CLI 仅为历史兼容保留；GUI 已移除泛函 benchmark 页面。对 PT-5 生成同一 `def2TZVP` 基组下的旧 benchmark：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json benchmark --csv .\dft_pipeline\molecules.csv --molecule-id PT-5 --methods B3LYP PBE0 M062X CAM-B3LYP --basis def2TZVP --dispersion GD3 --nstates 6
```

每个泛函都会获得独立的 `benchmark.gjf`、`benchmark.lsf` 和 manifest，写入 `runs/benchmarks/PT-5/<泛函>/`。输入先从相同初始坐标开始，依次进行该泛函的 S0 优化/频率、S0 单点和垂直三重态 TD-DFT。M06-2X 使用用户指定的零阻尼 `em=GD3`。对内置色散的 wB97XD 不应再重复添加 `em=` 修正。

提交、查看状态、取消和回收：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json submit --stage s0
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json status
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json cancel --ids PT-1 PT-2
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json collect --stage s0
```

作业管理页按批次准备并提交 LSF 条件工作流；阶段依赖由集群调度器执行。状态查询、回收和汇总独立运行，不会阻塞 GUI 等待计算。批次默认保存至 `runs/batches/<批次ID>/`。删除批次仅删除本地目录，不影响远程文件或集群作业。“重建汇总表”可离线重新解析已回收结果。摘要最后两列 `Eox_eV` 和 `Ered_eV` 列出 S0、S1、T1 的轨道近似趋势：`Eox≈−HOMO`、`Ered≈−LUMO`、`Eox*=Eox−Eexc`、`Ered*=Ered+Eexc`；这些不是参比电极校准后的绝对电位。

提交全部条件阶段：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json submit-workflow --batch-id screen_01
```

提交单个一体化 Gaussian 作业。输入、LSF、作业编号、输出和 checkpoint 都留在 `batches/<批次ID>/<分子ID>/`；批次 ID 保留 GUI 输入的名称，留空时才自动生成时间戳：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json submit-integrated --batch-id screen_01
```

批次的 `batch_config.json` 保存该批次使用的设置、原始分子 CSV 路径和所选 ID，续跑时重新加载；密码始终由当前 GUI 会话提供。`workflow.log` 记录执行步骤与状态变化，`.pipeline_state.json` 保存作业与回收记录。远端提交回执和输入校验值用于恢复中断时的 Job ID；正常续跑会跳过已记录的作业。状态查询失败立即停止，等待手动恢复。

各批次工作流也可在命令行分步执行：

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json prepare --csv .\dft_pipeline\molecules.csv --batch-id screen_01
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json submit --stage s0 --batch-id screen_01
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json status --batch-id screen_01 --json
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json collect --stage s0 --batch-id screen_01 --finished-only --only-new
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json summarize --batch-id screen_01
```

添加 `--ids PT-1 PT-2` 可限定提交或回收的分子；提交已记录过的分子时，添加 `--force` 才允许再次提交。取消命令通过对应分子的已记录 LSF Job ID 调用 `bkill`。

## 集群配置要点

编辑 `remote.host`、`remote.user`、`remote.port`、`remote.auth_method`、`remote.ssh_key` 和 `remote.root`。`remote.root` 是集群上的绝对 POSIX 路径，也可写成 `$HOME/DFT/runs`。例如，若设为 `$HOME/DFT/runs`，每个分子将放在 `$HOME/DFT/runs/<分子ID>/`。

`cluster.modules`、Gaussian 安装目录/环境脚本和命令、LSF 附加资源指令可在 GUI 或 `config.json` 中设置。生成的 LSF 以项目集群模板为基础，并替换作业名与输入文件名；条件阶段会增加 `#BSUB -w "done(<父作业号>)"`。Gaussian 成功后，LSF 在远端运行 `formchk` 并将 `.fchk` 写回作业目录。

## 输入与结果

CSV 至少需要 `id,smiles` 两列，可选 `charge,multiplicity,status,source,structure_note`。当前仅接受闭壳层单重态基态（`multiplicity=1`）。RDKit 的分子力场构象只用于 Gaussian 优化的起始坐标。

本地目录结构：

```text
dft_pipeline/runs/<分子ID>/
  initial.xyz        # 仅坐标；查看键级请使用 initial.sdf 或 GJF 的连接表
  initial.sdf        # 保留 RDKit 键级和 3D 坐标
  s0_opt.gjf / s0_opt.lsf
  s0_sp.gjf / s0_sp.lsf
  ox_opt.gjf / ox_opt.lsf
  ox_sp.gjf / ox_sp.lsf
  red_opt.gjf / red_opt.lsf
  red_sp.gjf / red_sp.lsf
  td.gjf / td.lsf
  free_energy_all.gjf / free_energy_all.lsf
  manifest.json
dft_pipeline/runs/collected/<分子ID>/
  s0.out / s0.fchk
  <LSF Job ID>.out / <LSF Job ID>.err
```

`.pipeline_state.json` 记录已准备分子和各阶段提交的 Job ID。提交集群任务只会在用户点击提交按钮或运行 `submit` 命令时发生；准备输入和测试 GUI 不会提交作业。分步模式的 `opt`、`sp`、`td` 分别使用 `opt.chk`、`sp.chk` 传递前一阶段的几何/波函数，并在提交前检查前序 checkpoint。

批次 CSV 记录每个分子的 LSF 状态、Gaussian 正常终止数、最后一个 SCF 能量、最低垂直三重态能量、虚频、格式化 checkpoint 是否存在，以及从 Gaussian 基态轨道结果读取的 HOMO/LUMO 能量（eV）与能隙。Multiwfn 分析分别输出最低单重态和最低三重态的完整指标，使用 `singlet_*` 和 `triplet_*` 字段；`Sr` 表示重叠积分。`multiwfn_status` 记录完成、等待或失败原因。`multiwfn_analysis.json` 保存态编号、输入文件签名、网格精度和分析结果，不再保存 HOMO/LUMO/gap。`calculation_status` 区分未完成、失败和成功计算；优化有虚频时标为 `complete_with_imaginary_frequencies`。当前没有 T1 几何优化，因此 `E00_eV` 保持空值。

监测优先使用 LSF 返回状态；如果集群已经查不到 Job ID，脚本会再根据 Gaussian `.out` 里的正常或错误终止文本判断终态，继续无法确认时才标记为 `STATUS_UNKNOWN`。作业状态未确认前不会自动回收。

## 本地验证

```powershell
.\.venv\Scripts\python.exe -m unittest discover -s .\dft_pipeline\tests -v
```

离线单元测试覆盖三态自由能与 benchmark 输入生成、LSF 模板渲染、RDKit 构象与片段摆放、SSH/LSF 模拟连接、Gaussian 输出解析、Job ID 恢复、fallback 谱系校验及 GUI 交互，不连接真实集群。

## Custom Gaussian input submission

The GUI's molecule and calculation tab accepts a user-authored `.gjf`, an optional matching `.lsf`, and optional support files. The selected Gaussian input and support files are copied unchanged. If no LSF file is selected, the workflow checks for a same-name `.lsf` beside the input and otherwise uses the established site template, changing only the job name and `INPUTFILE` assignment. A supplied LSF script is submitted unchanged.

Each submission is placed in its own `runs/custom_jobs/<submission-id>/` directory locally and under `<remote-root>/custom_jobs/<submission-id>/` on the cluster. The local `submission.json` records the LSF job ID and remote directory; the job is also visible in the regular LSF job list. Custom jobs are not included in the molecule-batch result summary.

The same operation is available from the command line:

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json submit-custom --gjf .\my-calculation.gjf
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json submit-custom --gjf .\my-calculation.gjf --lsf .\my-calculation.lsf --support-files .\helper.sh .\basis.dat
```

## S0 optimization force constants

The `quantum_chemistry.optimization_force_constants` setting accepts `CalcFC` or `CalcAll` and applies to S0 optimization in the combined workflow, standalone optimization, redox experiments, and benchmark inputs. The default `CalcFC` calculates force constants at the start. `CalcAll` recalculates them at every step and can substantially increase runtime. Optionally, `quantum_chemistry.optimization_recalc` accepts a positive integer `n` and adds `Recalc=n` alongside `CalcFC`, for example `Opt=(CalcFC,Recalc=7,Cartesian)`. It is not combined with `CalcAll`, since `CalcAll` already recalculates at every step. The `quantum_chemistry.optimization_cartesian` setting independently controls `Cartesian`; it defaults to `true`.

## Legacy CLI: reuse a completed remote optimized geometry for a benchmark

The legacy benchmark CLI can reuse an optimized structure already present on the cluster with `--use-remote-optimized-geometry` and an optional batch ID. With no batch ID, the source is `<remote.root>/<molecule-id>`; with a batch ID, it is `<remote.root>/batches/<batch-id>/<molecule-id>`. The workflow checks `opt.out` first and then `s0.out`, validates successful optimization and atom order, and writes the recovered coordinates to the benchmark reference XYZ/SDF. The GUI now offers this source selection in the independent redox experiment instead.

In this mode, each benchmark GJF skips its optimization and frequency Link1 section. It starts with a single point on the reused geometry and follows with the triplet TD-DFT Link1 section. The downloaded source log and its remote path are recorded under `runs/benchmarks/<molecule-id>/` and in each benchmark manifest. Without the checkbox, benchmark generation retains its self-contained optimization workflow.

CLI example:

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json benchmark --csv .\dft_pipeline\molecules.csv --molecule-id PT-5 --methods B3LYP PBE0 M062X CAM-B3LYP --batch-id screen_01 --use-remote-optimized-geometry
```

The standard B3LYP S0 optimization route uses `em=gd3bj`. For a B3LYP functional benchmark, the optimization section also uses `em=gd3bj`; benchmark single-point and TD sections use the selected `--dispersion` value. M06-2X continues to use the requested zero-damping `em=gd3` correction.


## Result browser, downloads, and Gaussian summaries

The GUI result browser scans only the configured cluster work directory. Select batch IDs and file types, then scan to list files with their molecule and stage (`s0_opt`, `s0_sp`, `ox_opt`, `ox_sp`, `red_opt`, `red_sp`, or `td`). It includes numeric LSF job logs (`<JobID>.out` and `<JobID>.err`), binary checkpoints (`.chk`), and formatted checkpoints (`.fchk`). Select one or more cluster entries and choose **Download selected**; each file is copied into the matching local molecule folder (for example `runs/PT-1/` or `runs/batches/<batch-id>/PT-1/`).

Choose one batch and select **Generate batch brief CSV** to collect finished stage outputs and write `results_brief.csv` inside that batch. It has S0, Ox, and Red rows for optimization convergence, imaginary-frequency count, single-point energy, and corrected Gibbs free energy; S1/T1 vertical energies are filled on the S0 row only. A separate potential row reports oxidation/reduction free-energy differences and the S0/S1/T1 HOMO/LUMO trend estimates in separate columns. Each stage's wall time comes from that stage's LSF `Started at`/`Terminated at` times; total workflow wall time is the earliest stage start through the latest stage finish. Values are left blank when the corresponding output or LSF timing record is unavailable.

The **Open in GaussView** button accepts a selected Gaussian `.out`, `.chk`, or `.fchk`. Set `cluster.gaussview_command` to the GaussView executable, or leave it empty and select the executable when prompted. Remote selections are downloaded first and then opened locally.

Select one or more Gaussian stage `.out` files and choose **Generate summary**; the program uses the saved batch state to find each stage's LSF job ID, matches its numeric `<jobID>.out` in the cluster result listing, and downloads it automatically. You do not need to select LSF files. It writes a detailed `results_summary_*.csv` and a result-only `results_summary_terse_*.csv`. Outputs selected from the same molecule folder are merged into one row. The detailed summary includes route methods and basis sets, optimization convergence and energy, frequency information, high-level single-point energy, solvent and dispersion, Gaussian termination flags, and the first six singlet and triplet excitation energies in eV. The terse version keeps the calculated results and the LSF RUN-to-DONE wall time while omitting method details. That wall time is read from the matched LSF log's `Started at` and `Terminated at` records, so it excludes queue wait. Gaussian elapsed and CPU timing fields are retained by the parser for diagnostics but are not included in the summary tables. If the saved job ID or matching LSF output is unavailable, the wall-time field stays blank. The parser has been checked against the supplied PT-1, PT-9, and PT-12 Gaussian outputs.

## Multiwfn S1/T1 descriptors

Multiwfn is currently excluded from Gaussian submission, LSF execution, and result-collection workflows. The standalone **Multiwfn analysis** page remains available for manually importing `.out`/`.fchk` pairs and running local analysis. No Multiwfn executable is deployed to the cluster, and Gaussian jobs do not wait for or require Multiwfn results.

The manually run local analysis uses the configured local Multiwfn executable. It is independent of Gaussian LSF jobs and does not deploy or invoke the Linux cluster executable.

To analyze manually selected files from the standalone module or CLI, provide a Gaussian TD `.out` and its matching `.fchk`:

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json analyze-multiwfn-files --input-dir .\dft_pipeline\runs\PT-1
```

The workflow selects the lowest-energy root of each multiplicity present in the Gaussian output. For `50-50` calculations it analyzes S1 and T1 separately using their actual Gaussian state numbers, which may be interleaved. Singlet-only and triplet-only calculations produce the corresponding single group.

Each group includes `hole_integral`, `electron_integral`, `Sr`, `D_angstrom`, `H_angstrom`, `t_angstrom`, `delta_sigma_angstrom` (overall), `ghost_hunter_eV`, `delta_r_angstrom`, and `lambda_index`, plus the selected state number and excitation energy in eV. `Sr` is the integral of the S_r function, not Sm; it replaces the old overlap label in the standalone CSV and GUI. Multiwfn options 18.1, 18.4, and 18.14 supply these descriptors. The hole/electron integration grid defaults to medium (`grid_quality: 2`); choose 1, 2, or 3 for low, medium, or high. Lambda uses Multiwfn's own atom-centered integration settings. Keep the same settings across a dataset; coarse grids may give integrals slightly different from unity.

CSV/JSON exports have separate `singlet_*` and `triplet_*` columns. Unprefixed primary descriptors represent T1 when available, otherwise S1. Results are written to the selected standalone analysis batch, not merged into Gaussian workflow summaries. The former `hole_electron_overlap` field is retained in standalone exports as a compatibility alias for Sr. Standalone Multiwfn exports and caches omit HOMO, LUMO, and their gap; Gaussian summaries continue reading those directly from Gaussian outputs. Matching TD output, checkpoint, executable, settings, and grid reuse cached results; incomplete older descriptor caches are recomputed. Use `--force` to recompute explicitly.

Set `multiwfn.executable` to an alternate local executable if needed. The blank default automatically finds the copy bundled in the workspace. Keep the Multiwfn version and settings consistent across a screening dataset.

Multiwfn 页面的“加载顺序”可选“先 .fchk，再 .out（推荐）”和“先 .out，再 .fchk”，独立分析和批次分析共用此设置，保存配置后会保留。默认先读 `.fchk` 中的基函数和轨道，再从 `.out` 读取激发态信息。选择先 `.out` 时，程序会在主菜单显式加载配对的 `.fchk` 后再进入激发分析，避免仅有几何的 Gaussian 输出触发“无基函数”错误；不依赖文件同名或位于同一目录。CLI 两个分析命令均支持 `--load-order fchk_first` 或 `--load-order out_first`，对应配置项为 `multiwfn.load_order`。结果记录加载顺序，切换顺序会重新计算所选文件，不会沿用另一顺序的缓存。

### Standalone Multiwfn imports

The **Multiwfn analysis** tab is independent of Gaussian batch state. Select a
directory to recursively import `.out` and `.fchk` files, or add the two file
types separately. Files are paired by matching stem in the same directory; a
unique stem or a single remaining checkpoint can also be matched across
directories. Unmatched files remain visible in the import status. Select one
or more pairs and run **Analyze selected**, or analyze every matched pair.
Each GUI analysis creates a new `batch_YYYYMMDD_HHMMSS_<id>` folder under the
selected batch save directory. It writes `multiwfn_results.csv`,
`multiwfn_results.json`, per-pair records, configuration, progress, and worker
logs into that batch folder. Each result table includes only the pairs selected
for that analysis. **Result folder** opens the most recent batch. A hidden
`.cache` directory stores reusable per-pair records, without a combined result
table, so separate batches can reuse matching completed calculations.
It reports the selected S1/T1
roots, excitation energies, and all descriptors listed above. LSF scheduler
`.out` files are excluded by their headers or numeric job-ID filenames;
numeric filenames containing actual Gaussian output are retained.

Standalone analysis runs in its own Python worker process, outside the GUI's
general task lock, so other tabs and normal workflow actions remain available.
Starting an analysis opens a separate progress window. It reports files
completed, cache hits, failures, elapsed time, an estimated remaining time,
the active molecules, and the configured number of workers. Each worker runs
an independent Multiwfn process in its own scratch directory, so pairs can be
analyzed concurrently. The worker count is configurable from 1 to 16 (the
default is 4); Multiwfn defaults to `OMP_NUM_THREADS=1` when that environment
variable is not already set, avoiding nested CPU oversubscription by default.
Results and a task manifest are saved after each pair under
`multiwfn_results/batch_YYYYMMDD_HHMMSS_<id>/`; closing the GUI does not stop the worker.
Successful per-pair results are cached atomically, so rerunning after an
interruption reuses completed work. **Stop analysis** terminates the worker
and its Multiwfn child processes. Reduce the worker count when memory is
limited, because each concurrent Multiwfn process has its own working set.

The same operation is available without the GUI:

```powershell
.\.venv\Scripts\python.exe .\dft_pipeline\pipeline.py --config .\dft_pipeline\config.json `
  analyze-multiwfn-files --input-dir .\dft_pipeline\runs\PT-1 `
  --workers 4
```

Use `--out file1.out file2.out --fchk file1.fchk file2.fchk` for explicit
imports. `--force` recomputes results even when a matching cache sidecar is
available.

Without `--output-dir`, CLI analysis also creates a new batch folder under
`<work_root>/multiwfn_results/`. `--output-dir` specifies an exact result folder
for scripts or resuming a batch; `--cache-dir` optionally shares per-pair cache
records between exact result folders. Reusing an explicit result folder still
exports only the currently selected pairs.

The CLI also accepts a JSON pair manifest through `--pairs-json` and writes
live progress atomically to a path given by `--progress-file`; the GUI uses
these options to run and monitor the isolated worker. The aggregate CSV and
JSON are rewritten atomically after each pair, including failed pairs and any
successful partial results.

The existing batch CSV also retains its vertical triplet energy, Gaussian completion status, and other workflow data.

Generated LSF jobs run the configured `formchk` command on the cluster after Gaussian exits successfully. The job copies the binary checkpoint to per-job scratch under `/tmp/$USER/$LSB_JOBID`, runs `formchk` there, then copies the `.fchk` back to the calculation directory. Result collection only archives and downloads `.out`, `.chk`, and `.fchk`; it does not run `formchk`. A stage is marked fully collected only when the Gaussian output and both checkpoint representations are available.

## Batch isolation

The batch workflow uploads one `workflow.lsf` controller for the selected molecules and submits that LSF once. On the cluster, the controller registers the seven Gaussian jobs with `done(job_id)` dependencies and records their IDs in a controller-specific manifest. Refreshing batch status reads that manifest and queries the child jobs. Individual stage submission remains available. Multiwfn is excluded from Gaussian submission, LSF execution, and collection; its standalone page remains available for manually selected local analysis.

Starting a new GUI batch always creates a unique timestamped folder such as `runs/batches/batch_20261020_153045_a1b2c3/`. Generated inputs, `.pipeline_state.json`, workflow logs, collected files, and `results_merged.csv` remain inside that batch. The batch selector is used for resuming an existing folder; it does not overwrite a new run.


## TD-DFT approximation and checkpoint formatting

The **Calculation and resources** tab has separate functional, basis, solvent model, solvent, and dispersion settings for S0 optimization/frequency, the S0 single point, and TD-DFT. Integration and CPHF grids remain shared. In `quantum_chemistry`, the stage-specific keys are `optimization_solvent_model`, `optimization_solvent`, `optimization_dispersion`, `single_point_solvent_model`, `single_point_solvent`, `single_point_dispersion`, `td_solvent_model`, `td_solvent`, and `td_dispersion`. Older configurations with only `solvent_model`, `solvent`, and `dispersion` remain readable. Blank solvent fields omit `SCRF`; blank dispersion fields omit `em=`.

Input generation shows its actual output directory and the number of molecules generated or skipped. If a molecule has a recorded job and its calculation or structure settings changed, the GUI automatically creates a new timestamped batch under `runs/batches/` and selects it. This preserves the prior job's inputs and results while making the new `.gjf` files available for review and submission.

The TD-DFT panel provides an optional TDA checkbox. When checked, generated routes use Gaussian's `TDA=(...)` keyword; when unchecked, they use `TD=(...)`. Choose a positive `N` (default 6) and a spin mode: `singlet`, `triplet`, or `50-50`. The `50-50` mode requests N singlets and N triplets. These are stored as `quantum_chemistry.td_nstates` and `quantum_chemistry.td_spin_mode`.

The TD coefficient threshold defaults to `x = 4`, which emits `IOp(9/40=4)` in generated TD-DFT routes. Gaussian then prints configuration coefficients whose absolute value is greater than `1E-x`. The GUI and configuration accept integer exponents from 1 to 99; the setting is stored as `quantum_chemistry.td_iop_9_40`.

Generated LSF jobs perform checkpoint formatting remotely as their final step after successful Gaussian execution. The `.chk` is copied to `/tmp/$USER/$LSB_JOBID`, converted to `.fchk` there, and copied back. Result collection only downloads the files. A user-supplied companion LSF is uploaded unchanged.
