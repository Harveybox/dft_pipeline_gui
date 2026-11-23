"""Independent batch / generation / submission controls for redox experiments."""

from __future__ import annotations

import json
import math
import os
import re
import threading
import uuid
from datetime import datetime
from pathlib import Path
from tkinter import BooleanVar, StringVar, filedialog, messagebox, ttk

import redox_experiment as experiment


class RedoxExperimentPage:
    def __init__(self, gui, parent):
        self.gui = gui
        self.running = False
        self.stop_event = threading.Event()
        self.batch_var = StringVar()
        self.csv_var = StringVar(value=gui.csv_var.get())
        self.ids_var = StringVar()
        self.source_var = StringVar(value=experiment.SOURCES["new"])
        self.source_dir_var = StringVar()
        self.source_batch_var = StringVar()
        self.orbital_reuse_var = BooleanVar(value=False)
        self.orbital_outputs_var = StringVar()
        self.orbital_remote_var = BooleanVar(value=False)
        self.poll_var = StringVar(value="60")
        self.checkpoints_var = BooleanVar(value=False)
        self.route_vars = {key: BooleanVar(value=True) for key in experiment.ROUTES}
        self.status_var = StringVar(value="新建独立实验批次，然后生成输入。每个分子最多 8 个作业：1 个共享参考＋1 个完整路线参考频率＋6 个带电态。")
        self.path_var = StringVar()
        self.settings_var = StringVar()
        parent.columnconfigure(0, weight=1)
        parent.rowconfigure(2, weight=1)
        ttk.Label(parent, text="氧化还原路线测算", style="Heading.TLabel").grid(row=0, column=0, sticky="w", padx=12, pady=(8, 3))
        ttk.Label(parent, textvariable=self.status_var, wraplength=920, justify="left").grid(row=1, column=0, sticky="ew", padx=12, pady=6)
        self.tabs = ttk.Notebook(parent)
        self.tabs.grid(row=2, column=0, sticky="nsew", padx=10, pady=(0, 8))
        self.batch_scroll = type(gui.prepare_tab)(self.tabs, background=gui.COLORS["page"])
        self.generate_scroll = type(gui.prepare_tab)(self.tabs, background=gui.COLORS["page"])
        self.batch_page = self.batch_scroll.content
        self.generate_page = self.generate_scroll.content
        self.submit_page = ttk.Frame(self.tabs, padding=12)
        # Keep the visible redox tabs and initial status in Chinese even when
        # loading a legacy configuration created with an older text encoding.
        self.status_var.set("新建独立实验批次，然后生成输入。每个分子最多 8 个作业：1 个共享参考、1 个参考态频率、6 个带电态作业。")
        for frame, title in ((self.batch_scroll, "1 · 独立批次"), (self.generate_scroll, "2 · 生成输入"), (self.submit_page, "3 · 提交与测算")):
            self.tabs.add(frame, text=title)
            frame.columnconfigure(1, weight=1)
        self.batch_page.columnconfigure(1, weight=1)
        self.generate_page.columnconfigure(1, weight=1)
        self._build_batch()
        self._build_generation()
        self._build_submission()
        self.tabs.tab(0, text="1 · 独立批次")
        self.tabs.tab(1, text="2 · 生成输入")
        self.tabs.tab(2, text="3 · 提交与测算")
        self.batch_scroll.capture_wraplengths()
        self.generate_scroll.capture_wraplengths()
        self.refresh_batches()
        self.new_batch()

    def _build_batch(self):
        frame = self.batch_page
        ttk.Label(frame, text="实验批次 ID").grid(row=0, column=0, sticky="w", pady=6)
        self.batch_combo = ttk.Combobox(frame, textvariable=self.batch_var, postcommand=self.refresh_batches)
        self.batch_combo.grid(row=0, column=1, sticky="ew", padx=8)
        self.batch_combo.bind("<<ComboboxSelected>>", lambda _event: self.load_batch())
        bar = ttk.Frame(frame)
        bar.grid(row=1, column=0, columnspan=2, sticky="w", pady=8)
        ttk.Button(bar, text="新建时间戳批次", command=self.new_batch).pack(side="left", padx=3)
        ttk.Button(bar, text="加载已有批次", command=self.load_batch).pack(side="left", padx=3)
        ttk.Button(bar, text="打开批次目录", command=self.open_folder).pack(side="left", padx=3)
        ttk.Label(frame, textvariable=self.path_var, wraplength=880).grid(row=2, column=0, columnspan=2, sticky="w", pady=8)
        ttk.Label(frame, textvariable=self.settings_var, wraplength=880, justify="left").grid(row=3, column=0, columnspan=2, sticky="w", pady=8)
        ttk.Label(frame, text=("独立保存 CSV、计算设置、输入、作业编号和结果。新批次使用当前‘计算与资源设置’；已有批次使用生成时的设置。\n"
                              "四条路线共用 S₀ 优化／单点；HOMO/LUMO 不计算带电态，只有明确指定已有输出才跳过该路线计算。\n"
                              "完整路线的能量差尚未换算为相对参考电极的电位；本页用于测量成本、几何弛豫和热修正的影响。"),
                  wraplength=880, justify="left").grid(row=4, column=0, columnspan=2, sticky="w", pady=10)
        ttk.Button(frame, text="下一步：选择分子并生成 →", command=lambda: self.tabs.select(self.generate_scroll)).grid(row=5, column=0, columnspan=2, sticky="w", pady=10)

    def _build_generation(self):
        frame = self.generate_page
        for row, label, variable in ((0, "分子 CSV", self.csv_var), (1, "分子 ID（留空为全部）", self.ids_var)):
            ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=5)
            ttk.Entry(frame, textvariable=variable).grid(row=row, column=1, sticky="ew", padx=8)
        ttk.Button(frame, text="浏览…", command=self.choose_csv).grid(row=0, column=2)
        routes = ttk.LabelFrame(frame, text="选择测算路线", padding=8)
        routes.grid(row=2, column=0, columnspan=3, sticky="ew", pady=8)
        for key, label in experiment.ROUTES.items():
            ttk.Checkbutton(routes, text=label, variable=self.route_vars[key]).pack(anchor="w", pady=3)
        ttk.Label(frame, text="S₀ 参考结构来源").grid(row=3, column=0, sticky="w", pady=5)
        source = ttk.Combobox(frame, textvariable=self.source_var, values=list(experiment.SOURCES.values()), state="readonly")
        source.grid(row=3, column=1, sticky="ew", padx=8)
        source.bind("<<ComboboxSelected>>", lambda _event: self._source_changed())
        ttk.Label(frame, text="本地来源目录").grid(row=4, column=0, sticky="w", pady=5)
        self.source_entry = ttk.Entry(frame, textvariable=self.source_dir_var)
        self.source_entry.grid(row=4, column=1, sticky="ew", padx=8)
        self.source_browse = ttk.Button(frame, text="浏览…", command=self.choose_source)
        self.source_browse.grid(row=4, column=2)
        ttk.Label(frame, text="集群来源批次 ID（可空）").grid(row=5, column=0, sticky="w", pady=5)
        self.source_batch_entry = ttk.Entry(frame, textvariable=self.source_batch_var)
        self.source_batch_entry.grid(row=5, column=1, sticky="ew", padx=8)
        ttk.Label(frame, text=("HOMO/LUMO 默认计算 S₀ 优化＋单点；混选路线时共用参考作业，不重复计算。\n"
                              "只有下方勾选并明确指定输出文件，才复用其中轨道能；未指定的分子仍计算。\n"
                              "已有结构读取 <来源>/<分子ID>/opt.out 或 s0.out，并校验优化完成及原子顺序。\n"
                              "复用结构省略 S₀ 优化，直接做参考单点；完整路线另算参考频率。应选用同一优化方法得到的结构。\n"
                              "带电态从收敛 S₀ 几何开始优化，默认双重态，电荷为原始 q±1。优化／单点可用不同溶剂设置；结果会注明复合近似。"),
                  wraplength=880, justify="left").grid(row=6, column=0, columnspan=3, sticky="w", pady=8)
        reuse = ttk.LabelFrame(frame, text="HOMO/LUMO 已有输出（可选，独立于结构复用）", padding=8)
        reuse.grid(row=7, column=0, columnspan=3, sticky="ew", pady=8)
        reuse.columnconfigure(0, weight=1)
        ttk.Checkbutton(reuse, text="复用我指定的输出文件（默认不勾选）", variable=self.orbital_reuse_var,
                        command=self._orbital_reuse_changed).grid(row=0, column=0, sticky="w")
        self.orbital_remote_check = ttk.Checkbutton(reuse, text="文件在集群（填写绝对路径）", variable=self.orbital_remote_var,
                                                   command=self._orbital_reuse_changed)
        self.orbital_remote_check.grid(row=0, column=1, sticky="w")
        self.orbital_entry = ttk.Entry(reuse, textvariable=self.orbital_outputs_var)
        self.orbital_entry.grid(row=1, column=0, sticky="ew", pady=5)
        self.orbital_browse = ttk.Button(reuse, text="选择输出文件…", command=self.choose_orbital_outputs)
        self.orbital_browse.grid(row=1, column=1, padx=5)
        ttk.Label(reuse, text="格式：PT-1=C:/结果/PT-1/sp.out；PT-5=C:/结果/PT-5/sp.out。可多选文件；仅一个分子时也可直接填文件路径。",
                  wraplength=850).grid(row=2, column=0, columnspan=2, sticky="w")
        self.generate_button = ttk.Button(frame, text="生成本批次输入 / 读取指定输出", command=self.generate)
        self.generate_button.grid(row=8, column=0, columnspan=3, sticky="w", pady=8)
        self._source_changed()
        self._orbital_reuse_changed()

    def _build_submission(self):
        frame = self.submit_page
        frame.rowconfigure(3, weight=1)
        frame.columnconfigure(0, weight=1)
        bar = ttk.Frame(frame)
        bar.grid(row=0, column=0, columnspan=2, sticky="ew")
        self.submit_button = ttk.Button(bar, text="上传并提交 / 补交未提交作业", command=lambda: self.run("redox-submit"))
        self.submit_button.pack(side="left", padx=3)
        self.refresh_button = ttk.Button(bar, text="查询并回收输出", command=lambda: self.run("redox-refresh"))
        self.refresh_button.pack(side="left", padx=3)
        self.monitor_button = ttk.Button(bar, text="自动监测与回收", command=lambda: self.run("redox-refresh", monitor=True))
        self.monitor_button.pack(side="left", padx=3)
        self.stop_button = ttk.Button(bar, text="停止监测", command=self.stop, state="disabled")
        self.stop_button.pack(side="left", padx=3)
        second = ttk.Frame(frame)
        second.grid(row=1, column=0, columnspan=2, sticky="ew", pady=8)
        ttk.Label(second, text="轮询间隔（秒）").pack(side="left")
        ttk.Entry(second, textvariable=self.poll_var, width=6).pack(side="left", padx=5)
        ttk.Checkbutton(second, text="同时下载已完成作业的 chk / fchk", variable=self.checkpoints_var).pack(side="left", padx=8)
        self.summary_button = ttk.Button(second, text="重建本地比较表", command=lambda: self.run("redox-summarize"))
        self.summary_button.pack(side="left", padx=3)
        self.report_button = ttk.Button(second, text="生成所选分子简报", command=self.generate_selected_brief_report)
        self.report_button.pack(side="left", padx=3)
        self.cancel_button = ttk.Button(second, text="取消本批次集群作业", command=lambda: self.run("redox-cancel"))
        self.cancel_button.pack(side="left", padx=3)
        ttk.Label(frame, text=("用时取匹配 LSF 日志的 RUN→结束实际时间，不含排队。‘路线总用时’为共享参考与两项带电态作业用时之和，"
                              "不代表并行运行的日历跨度；缺失日志时留空。提交后，LSF 会等待参考作业成功再运行带电态。"),
                  wraplength=900, justify="left").grid(row=2, column=0, columnspan=2, sticky="ew", pady=(0, 8))
        tables = ttk.Notebook(frame)
        tables.grid(row=3, column=0, columnspan=2, sticky="nsew")
        self.job_tree = self._table(tables, "作业进度", [("molecule", "分子", 100), ("route", "路线", 130), ("state", "电荷态", 95),
                                  ("job", "LSF ID", 95), ("status", "状态", 145), ("time", "实际用时", 120), ("result", "输出检查", 200)])
        self.comparison_tree = self._table(tables, "路线结果与成本", [("molecule", "分子", 90), ("route", "路线", 120), ("complete", "完成", 70),
                                         ("homo", "HOMO (eV)", 110), ("lumo", "LUMO (eV)", 110), ("gap", "轨道 Gap (eV)", 120),
                                         ("ip", "−HOMO / IP / ΔGox (eV)", 190), ("ea", "−LUMO / EA / −ΔGatt (eV)", 205),
                                         ("extra", "额外计算用时", 145), ("total", "本批次计算用时", 145), ("ratio", "相对固定几何", 120),
                                         ("source", "轨道输出来源", 250), ("solvent", "溶剂设置说明", 350)])

    @staticmethod
    def _table(tabs, title, columns):
        frame = ttk.Frame(tabs)
        tabs.add(frame, text=title)
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(0, weight=1)
        tree = ttk.Treeview(frame, columns=[col[0] for col in columns], show="headings", height=9)
        for key, label, width in columns:
            tree.heading(key, text=label)
            tree.column(key, width=width, minwidth=60, anchor="w", stretch=False)
        xscroll = ttk.Scrollbar(frame, orient="horizontal", command=tree.xview)
        yscroll = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        tree.configure(xscrollcommand=xscroll.set, yscrollcommand=yscroll.set)
        tree.grid(row=0, column=0, sticky="nsew")
        yscroll.grid(row=0, column=1, sticky="ns")
        xscroll.grid(row=1, column=0, sticky="ew")
        return tree

    def _source_changed(self):
        source = self.source_key()
        for widget in (self.source_entry, self.source_browse):
            widget.configure(state="normal" if source == "local" else "disabled")
        self.source_batch_entry.configure(state="normal" if source == "remote" else "disabled")

    def _orbital_reuse_changed(self):
        enabled = self.orbital_reuse_var.get()
        self.orbital_entry.configure(state="normal" if enabled else "disabled")
        self.orbital_remote_check.configure(state="normal" if enabled else "disabled")
        self.orbital_browse.configure(state="normal" if enabled and not self.orbital_remote_var.get() else "disabled")

    def _selected_records(self):
        selected = set(filter(None, re.split(r"[,;\s]+", self.ids_var.get().strip())))
        return [record for record in experiment.p.read_molecules(Path(self.csv_var.get())) if not selected or record["id"] in selected]

    def choose_orbital_outputs(self):
        paths = filedialog.askopenfilenames(title="选择已有 Gaussian 输出", filetypes=(("Gaussian 输出", "*.out *.log"), ("所有文件", "*.*")))
        if not paths:
            return
        try:
            records = self._selected_records()
            mapping = {}
            for filename in paths:
                path = Path(filename)
                matches = [record["id"] for record in records if path.parent.name == record["id"] or path.stem == record["id"] or path.stem.startswith(record["id"] + "_")]
                if len(records) == 1 and len(paths) == 1:
                    matches = [records[0]["id"]]
                if len(matches) != 1 or matches[0] in mapping:
                    raise ValueError("无法唯一匹配分子，请将文件放入对应分子ID文件夹，或手动填写分子ID=路径。")
                mapping[matches[0]] = filename
            self.orbital_outputs_var.set("；".join(f"{key}={value}" for key, value in mapping.items()))
        except (OSError, ValueError, experiment.p.PipelineError) as exc:
            messagebox.showerror("指定 HOMO/LUMO 输出", str(exc))

    def source_key(self):
        return next(key for key, label in experiment.SOURCES.items() if label == self.source_var.get())

    def choose_csv(self):
        path = filedialog.askopenfilename(title="实验分子 CSV", filetypes=(("CSV", "*.csv"),))
        if path:
            self.csv_var.set(path)

    def choose_source(self):
        path = filedialog.askdirectory(title="选择包含各分子优化输出的目录")
        if path:
            self.source_dir_var.set(path)

    def root(self):
        return experiment.batch_root({"_work_root": self.gui._work_root()}, self.batch_var.get().strip())

    def generate_selected_brief_report(self):
        selected_ids = []
        for item in self.comparison_tree.selection():
            values = self.comparison_tree.item(item, "values")
            if values and str(values[0]) not in selected_ids:
                selected_ids.append(str(values[0]))
        if not selected_ids:
            messagebox.showinfo("分子简报", "请先在路线结果表中选择一个或多个分子。")
            return
        root = self.root()
        results_path = root / "results.json"
        if not results_path.is_file():
            messagebox.showinfo("分子简报", "当前批次尚无结果汇总；请先重建本地比较表。")
            return
        try:
            data = json.loads(results_path.read_text(encoding="utf-8"))
            manifest_path = root / "experiment.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8")) if manifest_path.is_file() else {}
            report = experiment.build_brief_report(data, manifest, selected_ids)
            root.mkdir(parents=True, exist_ok=True)
            output = root / ("redox_brief_" + datetime.now().strftime("%Y%m%d_%H%M%S_%f") + ".txt")
            output.write_text(report, encoding="utf-8-sig", newline="\n")
        except (OSError, ValueError, TypeError, KeyError) as exc:
            messagebox.showerror("分子简报", str(exc))
            return
        self.status_var.set(f"分子简报已保存：{output}")
        self.gui._append_log(f"Redox brief report saved: {output}\n")

    def refresh_batches(self):
        directory = self.gui._work_root() / "redox_experiments"
        self.batch_combo.configure(values=sorted((item.name for item in directory.iterdir() if (item / "experiment.json").is_file()), reverse=True) if directory.is_dir() else [])

    def new_batch(self):
        if self.running:
            return
        self.batch_var.set("redox_" + datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:6])
        self.path_var.set(str(self.root()))
        self.settings_var.set("新批次：生成时保存当前优化、频率、单点、溶剂及资源设置。")
        self._populate({"tasks": [], "comparison": []})
        self.status_var.set("新实验批次已就绪，前往‘生成输入’选择分子。")

    def load_batch(self):
        if self.running:
            return
        try:
            root = self.root()
            manifest = json.loads((root / "experiment.json").read_text(encoding="utf-8"))
            qc = manifest["config"]["quantum_chemistry"]
            self.settings_var.set(f"已保存设置：优化 {qc['optimization_method']}/{qc['optimization_basis']}；单点 {qc['single_point_method']}/{qc['single_point_basis']}；结构来源 {experiment.SOURCES[manifest['source']]}。")
            self.csv_var.set(str(root / "molecules.csv"))
            self.ids_var.set(" ".join(row["id"] for row in manifest["molecules"]))
            for route, variable in self.route_vars.items():
                variable.set(route in manifest["routes"])
            self.source_var.set(experiment.SOURCES[manifest["source"]])
            overrides = manifest.get("orbital_output_overrides", {})
            self.orbital_reuse_var.set(bool(overrides))
            self.orbital_remote_var.set(manifest.get("orbital_output_remote", False))
            self.orbital_outputs_var.set("；".join(f"{key}={value}" for key, value in overrides.items()))
            self._orbital_reuse_changed()
            self._source_changed()
            self.path_var.set(str(root))
            result_path = root / "results.json"
            if result_path.is_file():
                self._populate(json.loads(result_path.read_text(encoding="utf-8")))
            else:
                self._populate({"tasks": manifest["tasks"], "comparison": []})
            self.status_var.set(f"已加载 {manifest['batch_id']}：{len(manifest['molecules'])} 个分子，{len(manifest['tasks'])} 个作业。")
        except (OSError, ValueError, KeyError) as exc:
            messagebox.showerror("电位路线测算", str(exc))

    def open_folder(self):
        try:
            path = self.root()
            if not path.is_dir():
                raise ValueError("批次尚未生成。")
            os.startfile(str(path))
        except (OSError, ValueError) as exc:
            messagebox.showerror("电位路线测算", str(exc))

    def generate(self):
        if self.running:
            return
        try:
            path = Path(self.csv_var.get()).expanduser()
            if not path.is_file():
                raise ValueError("请选择存在的分子 CSV。")
            root = self.root()
            if root.exists():
                raise ValueError("该批次已存在，请先新建批次。已有输入不会覆盖。")
            routes = [route for route, variable in self.route_vars.items() if variable.get()]
            if not routes:
                raise ValueError("请选择至少一条路线。")
            source = self.source_key()
            override_items = []
            overrides = {}
            if self.orbital_reuse_var.get():
                if "orbital" not in routes:
                    raise ValueError("复用轨道输出时，请勾选 HOMO/LUMO 路线。")
                override_items = [item.strip() for item in re.split(r"[；;\n]+", self.orbital_outputs_var.get()) if item.strip()]
                records = self._selected_records()
                if len(override_items) == 1 and "=" not in override_items[0] and len(records) == 1:
                    override_items = [records[0]["id"] + "=" + override_items[0]]
                if not override_items:
                    raise ValueError("请明确指定要复用的输出文件，或取消复用选项以进行计算。")
                from argparse import Namespace
                overrides = experiment._orbital_overrides(Namespace(orbital_output=override_items, orbital_output_remote=self.orbital_remote_var.get(), routes=routes), records)
            calculation_needed = any(route != "orbital" for route in routes) or not overrides or len(overrides) < len(self._selected_records())
            if calculation_needed and source == "local" and (not self.source_dir_var.get().strip() or not Path(self.source_dir_var.get()).is_dir()):
                raise ValueError("请选择有效的本地结构来源目录。")
        except (OSError, ValueError, RuntimeError, experiment.p.PipelineError) as exc:
            messagebox.showerror("电位路线测算", str(exc))
            return
        args = ["--csv", str(path.resolve()), "--routes", *routes, "--source", source]
        ids = re.split(r"[,;\s]+", self.ids_var.get().strip())
        if ids and ids[0]:
            args += ["--ids", *ids]
        if source == "local" and self.source_dir_var.get().strip():
            args += ["--source-dir", self.source_dir_var.get()]
        if self.source_batch_var.get().strip():
            args += ["--source-batch", self.source_batch_var.get().strip()]
        for item in override_items:
            args += ["--orbital-output", item]
        if override_items and self.orbital_remote_var.get():
            args.append("--orbital-output-remote")
        self.run("redox-prepare", extra=args, require_auth=(calculation_needed and source == "remote") or (bool(override_items) and self.orbital_remote_var.get()))

    def run(self, command, *, extra=None, monitor=False, require_auth=None):
        if self.running:
            return
        try:
            root = self.root()
            poll = int(self.poll_var.get())
            if poll < 5:
                raise ValueError("轮询间隔至少为 5 秒。")
            if command != "redox-prepare" and not (root / "experiment.json").is_file():
                raise ValueError("请先生成或加载实验批次。")
            local_only = command != "redox-prepare" and not json.loads((root / "experiment.json").read_text(encoding="utf-8")).get("tasks")
        except (OSError, ValueError, RuntimeError) as exc:
            messagebox.showerror("电位路线测算", str(exc))
            return
        if local_only and command == "redox-cancel":
            self.status_var.set("本批次仅复用轨道结果，没有集群作业需要取消。")
            return
        config = self.gui._config_for_action(require_auth=False if local_only else require_auth if require_auth is not None else command not in {"redox-summarize", "redox-prepare"})
        if config is None:
            return
        batch_id = self.batch_var.get().strip()
        args = ["--batch-id", batch_id, *(extra or [])]
        if command == "redox-refresh" and self.checkpoints_var.get():
            args.append("--checkpoints")
        self.stop_event.clear()
        self.running = True
        self._set_running(True)
        self.status_var.set(f"{batch_id}：正在{ {'redox-prepare': '生成输入', 'redox-submit': '上传并提交', 'redox-refresh': '查询与回收', 'redox-summarize': '重建比较表', 'redox-cancel': '取消作业'}[command]}…")

        def worker():
            try:
                while True:
                    code, output = self.gui._run_pipeline(config, command, *args)
                    if root.is_dir():
                        with (root / "workflow.log").open("a", encoding="utf-8") as handle:
                            handle.write(f"\n[{datetime.now().isoformat(timespec='seconds')}] {command} exit={code}\n{output}\n")
                    self.gui.messages.put(("redox_event", {"batch_id": batch_id, "command": command, "code": code, "output": output, "root": str(root)}))
                    if code or not monitor or self.stop_event.is_set():
                        break
                    result_path = root / "results.json"
                    if result_path.is_file():
                        data = json.loads(result_path.read_text(encoding="utf-8"))
                        tasks = data.get("tasks", [])
                        # Unknown status stops automatic polling; never claim completion.
                        if not tasks or any(row.get("status") == "STATUS_UNKNOWN" for row in tasks) or all(row.get("status") in experiment.TERMINAL or row.get("status") == "NOT_SUBMITTED" for row in tasks):
                            break
                    if self.stop_event.wait(poll):
                        break
            except Exception as exc:
                self.gui.messages.put(("redox_event", {"batch_id": batch_id, "command": command, "code": 2, "output": str(exc), "root": str(root)}))
            finally:
                self.gui.messages.put(("redox_idle", {"batch_id": batch_id, "stopped": self.stop_event.is_set()}))

        threading.Thread(target=worker, daemon=True, name="redox-experiment").start()

    def stop(self):
        self.stop_event.set()
        self.status_var.set("将在当前操作结束后停止监测；集群作业继续运行。")

    def handle_message(self, kind, event):
        if kind == "redox_idle":
            self.running = False
            self._set_running(False)
            if event.get("stopped"):
                self.status_var.set("已停止监测；可继续查询和回收，集群作业未取消。")
            return
        self.gui._append_log(f"\n[{event['batch_id']}] {event['command']}\n" + (event["output"] if event["code"] or event["command"] not in {"redox-refresh", "redox-summarize"} else "实验结果与状态已更新。") + "\n")
        if event["code"]:
            self.status_var.set("实验操作失败，已保留输入与已提交作业记录；查看操作日志。")
            messagebox.showerror("电位路线测算", event["output"])
            return
        root = Path(event["root"])
        if event["command"] == "redox-prepare":
            self.refresh_batches()
            self.load_prepared(root)
            self.tabs.select(self.submit_page)
            manifest = json.loads((root / "experiment.json").read_text(encoding="utf-8"))
            self.status_var.set(f"{event['batch_id']} 输入已生成，可检查并提交。" if manifest["tasks"] else f"{event['batch_id']} 已提取 HOMO/LUMO，无新增 Gaussian 作业，无需提交。")
        else:
            result_path = root / "results.json"
            if result_path.is_file():
                data = json.loads(result_path.read_text(encoding="utf-8"))
                self._populate(data)
                counts = {}
                for row in data["tasks"]:
                    status = row.get("status", "NOT_SUBMITTED")
                    counts[status] = counts.get(status, 0) + 1
                self.status_var.set(event["batch_id"] + "：" + "，".join(f"{key} {value}" for key, value in counts.items()))
            elif event["command"] == "redox-submit":
                self.load_prepared(root)
                self.status_var.set("已提交。点击‘自动监测与回收’开始测算实际用时。")
        self.path_var.set(str(root))

    def load_prepared(self, root):
        if (root / "results.json").is_file():
            self._populate(json.loads((root / "results.json").read_text(encoding="utf-8")))
            return
        manifest = json.loads((root / "experiment.json").read_text(encoding="utf-8"))
        state_path = root / "state.json"
        state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.is_file() else {"jobs": {}}
        tasks = [{**task, **state["jobs"].get(task["key"], {})} for task in manifest["tasks"]]
        self._populate({"tasks": tasks, "comparison": []})

    def _set_running(self, running):
        for widget in (self.generate_button, self.submit_button, self.refresh_button, self.monitor_button, self.summary_button, self.report_button, self.cancel_button):
            widget.configure(state="disabled" if running else "normal")
        self.batch_combo.configure(state="disabled" if running else "normal")
        self.stop_button.configure(state="normal" if running else "disabled")

    def _populate(self, data):
        for tree in (self.job_tree, self.comparison_tree):
            tree.delete(*tree.get_children())
        for task in data.get("tasks", []):
            check = "完成" if task.get("gaussian_complete") else "待完成"
            if task.get("imaginary_frequency_count"):
                check = f"虚频 {task['imaginary_frequency_count']}"
            if task.get("status") in {"EXIT", "ZOMBI", "BLOCKED_DEPENDENCY"}:
                check = "需检查 Gaussian / LSF 输出"
            self.job_tree.insert("", "end", values=(task["molecule_id"], task["route"], task["state"], task.get("job_id", ""), task.get("status", "NOT_SUBMITTED"), task.get("lsf_run_time", ""), check))
        for row in data.get("comparison", []):
            full = row["route"] == "free_energy"
            orbital = row["route"] == "orbital"
            ip = row.get("minus_HOMO_eV" if orbital else "oxidation_delta_G_eV" if full else "IP_electronic_eV")
            ea = row.get("minus_LUMO_eV" if orbital else "electron_attachment_minus_delta_G_eV" if full else "EA_electronic_eV")
            ratio = row.get("cost_ratio_to_vertical")
            def number(value):
                return f"{float(value):.4f}" if value is not None and value != "" else ""
            homo, lumo = row.get("HOMO_eV"), row.get("LUMO_eV")
            gap = float(lumo) - float(homo) if homo not in (None, "") and lumo not in (None, "") else None
            self.comparison_tree.insert("", "end", values=(row["molecule_id"], row["route"], "是" if row["complete"] else "否",
                number(homo), number(lumo), number(gap), number(ip), number(ea), row.get("incremental_run_time", ""), row.get("total_run_time", ""), f"{ratio:.2f}×" if ratio is not None else "", row.get("orbital_source", ""), row.get("solvent_protocol_note", "")))
