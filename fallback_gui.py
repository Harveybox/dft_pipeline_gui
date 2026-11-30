"""Compact repair editor and batch actions, independent from primary form variables."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import os
from tkinter import BooleanVar, StringVar, Text, Toplevel, Listbox, END, messagebox, ttk

import cluster_access
import fallback_workflow as f
import pipeline as p

LABELS = {"s0_opt": "S0 优化/频率", "ox_opt": "氧化态优化/频率", "red_opt": "还原态优化/频率",
          "s0_sp": "S0 单点", "ox_sp": "氧化态单点", "red_sp": "还原态单点", "td": "TD/TDA"}


class FallbackPage:
    def __init__(self, host, frame):
        self.host = host
        self.frame = frame
        self.batch = StringVar()
        self.run_id = StringVar()
        self.status = StringVar(value="选择常规批次与分子，设置阶段，生成后可编辑每份 GJF。")
        self.descendants = BooleanVar(value=True)
        self.checkpoints = BooleanVar(value=False)
        self.stages = {s: BooleanVar(value=s == "s0_sp") for s in f.ORDER}
        self.vars = {}
        self.editor = None
        self.editor_key = None
        self.editor_folder = None
        self.buttons = []
        frame.columnconfigure(0, weight=1)
        frame.rowconfigure(3, weight=1)
        choose = ttk.Frame(frame)
        choose.grid(row=0, column=0, sticky="ew")
        choose.columnconfigure(1, weight=1)
        ttk.Label(choose, text="常规批次").grid(row=0, column=0, padx=4)
        self.batch_combo = ttk.Combobox(choose, textvariable=self.batch, state="readonly")
        self.batch_combo.grid(row=0, column=1, sticky="ew", padx=4)
        self.batch_combo.bind("<<ComboboxSelected>>", lambda e: self.load_batch())
        self.button(choose, "刷新批次", self.refresh_batches).grid(row=0, column=2, padx=4)
        self.button(choose, "复制主设置", self.copy_settings).grid(row=0, column=3, padx=4)
        ttk.Label(choose, text="分子（可多选）").grid(row=1, column=0, sticky="nw", padx=4, pady=4)
        self.molecules = Listbox(choose, selectmode="extended", exportselection=False, height=4)
        self.molecules.grid(row=1, column=1, sticky="ew", padx=4, pady=4)
        stages = ttk.Frame(choose)
        stages.grid(row=1, column=2, columnspan=2, sticky="nw")
        for i, stage in enumerate(f.ORDER):
            ttk.Checkbutton(stages, text=LABELS[stage], variable=self.stages[stage]).grid(row=i//3, column=i%3, sticky="w")
        ttk.Checkbutton(stages, text="同时重算所有下游阶段", variable=self.descendants).grid(row=3, column=0, columnspan=3, sticky="w")

        settings = ttk.Notebook(frame)
        settings.grid(row=1, column=0, sticky="ew", pady=5)
        self._settings(settings)
        actions = ttk.Frame(frame)
        actions.grid(row=2, column=0, sticky="ew", pady=4)
        for i, (text, command) in enumerate((("生成重算输入", self.prepare), ("编辑所选 GJF…", self.open_editor),
                                            ("上传并提交", self.submit), ("刷新重算状态", self.refresh_status),
                                            ("回收到 fallback", self.collect), ("打开重算目录", self.open_folder))):
            self.button(actions, text, command).grid(row=0, column=i, padx=3, pady=3)
        ttk.Label(actions, text="重算记录").grid(row=1, column=0, padx=4, pady=3)
        self.run_combo = ttk.Combobox(actions, textvariable=self.run_id, state="readonly", width=40)
        self.run_combo.grid(row=1, column=1, columnspan=3, sticky="ew", padx=4)
        self.run_combo.bind("<<ComboboxSelected>>", lambda e: self.load_run())
        ttk.Checkbutton(actions, text="回收包含 chk/fchk（较大）", variable=self.checkpoints).grid(row=1, column=4, columnspan=2, sticky="w")
        columns = ("molecule", "stage", "dependency", "job", "status")
        self.tree = ttk.Treeview(frame, columns=columns, show="headings", selectmode="browse", height=7)
        self.tree.grid(row=3, column=0, sticky="nsew")
        for name, label, width in zip(columns, ("分子", "阶段", "父阶段来源", "LSF 作业 ID", "状态/本地结果"), (120,150,300,110,170)):
            self.tree.heading(name, text=label)
            self.tree.column(name, width=width, stretch=True)
        scroll = ttk.Scrollbar(frame, orient="vertical", command=self.tree.yview)
        scroll.grid(row=3, column=1, sticky="ns")
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.bind("<Double-1>", lambda e: self.open_editor())
        ttk.Label(frame, textvariable=self.status, wraplength=1100).grid(row=4, column=0, sticky="w", pady=5)
        ttk.Label(frame, text="依赖：S0 → 氧化/还原优化、S0 单点、TD；带电态优化 → 对应单点。未选父阶段须有成功输出和检查点。\n"
                  "简表保留主批次有效结果，只对失败/缺失阶段读取已回收的有效 fallback；不会采用 xTB 子批次。",
                  wraplength=1100).grid(row=5, column=0, sticky="w")

    def button(self, frame, text, command):
        button = ttk.Button(frame, text=text, command=command)
        self.buttons.append(button)
        return button

    def set_busy(self, busy):
        for button in self.buttons:
            button.configure(state="disabled" if busy else "normal")

    def entry(self, frame, group, key, label, row, col, default=""):
        variable = self.vars.setdefault((group, key), StringVar(value=default))
        ttk.Label(frame, text=label).grid(row=row, column=col*2, sticky="w", padx=4, pady=3)
        ttk.Entry(frame, textvariable=variable, width=22).grid(row=row, column=col*2+1, sticky="ew", padx=4, pady=3)
        frame.columnconfigure(col*2+1, weight=1)
        return variable

    def _settings(self, notebook):
        methods = ttk.Frame(notebook, padding=5)
        notebook.add(methods, text="优化 / 单点 / TD 方法")
        ttk.Label(methods, text="参数").grid(row=0,column=0)
        for col, stage in enumerate(("optimization", "single_point", "td"),1):
            ttk.Label(methods,text={"optimization":"三态优化与频率","single_point":"三态单点","td":"激发态"}[stage]).grid(row=0,column=col)
            methods.columnconfigure(col,weight=1)
            for row, (key,label) in enumerate((("method","泛函"),("basis","基组"),("solvent_model","溶剂模型（空=不设）"),("solvent","溶剂"),("dispersion","色散（空=不设）")),1):
                if col == 1:
                    ttk.Label(methods,text=label).grid(row=row,column=0,sticky="w",padx=4)
                variable=self.vars.setdefault(("quantum_chemistry",f"{stage}_{key}"),StringVar())
                ttk.Entry(methods,textvariable=variable,width=22).grid(row=row,column=col,sticky="ew",padx=4,pady=2)
        controls = ttk.Frame(notebook,padding=5)
        notebook.add(controls,text="优化与激发态选项")
        fields=[("optimization_force_constants","CalcFC / CalcAll"),("optimization_recalc","Recalc（可空）"),
                ("td_nstates","每通道态数 N"),("td_spin_mode","singlet / triplet / 50-50"),
                ("td_iop_9_40","IOp(9/40=x)"),("integration_grid","积分网格（可空）"),("cphf_grid","CPHF 网格（可空）")]
        for i,(key,label) in enumerate(fields):
            self.entry(controls,"quantum_chemistry",key,label,i//3,i%3)
        self.cartesian=BooleanVar()
        self.no_calcfc=BooleanVar()
        self.tda=BooleanVar()
        for col,(label,variable) in enumerate((("Cartesian 优化",self.cartesian),("氧还态不使用 CalcFC",self.no_calcfc),("使用 TDA",self.tda))):
            ttk.Checkbutton(controls,text=label,variable=variable).grid(row=3,column=col*2,columnspan=2,sticky="w",padx=4)
        resources=ttk.Frame(notebook,padding=5)
        notebook.add(resources,text="资源与集群环境")
        fields=[("resources","cores","核心数"),("resources","memory","Gaussian 内存"),("cluster","queue","队列"),
                ("resources","span","span 资源"),("resources","walltime","最长运行时间"),("resources","lsf_directives","额外 #BSUB（分号分隔）"),
                ("cluster","gaussian_command","Gaussian 命令"),("cluster","formchk_command","formchk 命令"),("cluster","scratch_root","Scratch 目录"),
                ("cluster","gaussian_root","Gaussian 安装目录"),("cluster","gaussian_exedir","GAUSS_EXEDIR"),("cluster","gaussian_profile","环境脚本"),
                ("cluster","modules","modules（逗号分隔）")]
        for i,(group,key,label) in enumerate(fields):
            self.entry(resources,group,key,label,i//3,i%3)

    def refresh_batches(self):
        root=self.host._work_root()/"batches"
        values=sorted((path.parent.name for path in root.glob("*/.pipeline_state.json")),reverse=True)
        self.batch_combo.configure(values=values)
        if self.batch.get() not in values:
            self.batch.set(values[0] if values else "")
        self.load_batch()

    def load_batch(self):
        if self.editor and self.editor.winfo_exists():
            # An open editor remains explicitly bound to its original run.
            self.status.set("编辑器仍绑定原重算目录；切换批次不会转移文件。")
        self.molecules.delete(0,END)
        if not self.batch.get():
            return
        root=p.batch_directory({"_work_root":self.host._work_root()},self.batch.get())
        state=p.read_state(root/".pipeline_state.json")
        for molecule in sorted(state.get("molecules",{})):
            self.molecules.insert(END,molecule)
        values=[path.name for path in f.run_folders(root)]
        self.run_combo.configure(values=values)
        self.run_id.set(values[0] if values else "")
        self.load_run()

    def copy_settings(self):
        config=self.host._config_for_action()
        if config is None:
            return
        self.load_settings(config)
        self.status.set("已复制主页面设置；后续修改仅作用于新建重算，不影响主流程。")

    def load_settings(self,config):
        for (group,key),variable in self.vars.items():
            value=config.get(group,{}).get(key,"")
            if isinstance(value,list):
                value=(";" if key=="lsf_directives" else ",").join(value)
            variable.set("" if value is None else str(value))
        qc=config.get("quantum_chemistry",{})
        self.cartesian.set(bool(qc.get("optimization_cartesian",True)))
        self.no_calcfc.set(bool(qc.get("redox_optimization_no_calcfc",False)))
        self.tda.set(qc.get("td_approximation")=="TDA")

    def config(self,auth=False):
        config=self.host._config_for_action(require_auth=auth)
        if config is None:
            raise p.PipelineError("请先完善主配置及集群连接。")
        config=copy.deepcopy(config)
        for (group,key),variable in self.vars.items():
            value=variable.get().strip()
            if key in {"modules","lsf_directives"}:
                value=[v.strip() for v in value.split(";" if key=="lsf_directives" else ",") if v.strip()]
            elif key in {"cores","td_nstates","td_iop_9_40"}:
                value=int(value)
                if value<1:
                    raise ValueError(f"{key} 必须为正整数。")
            else:
                value=value or None
            config.setdefault(group,{})[key]=value
        qc=config["quantum_chemistry"]
        qc.update(optimization_cartesian=self.cartesian.get(),redox_optimization_no_calcfc=self.no_calcfc.get(),
                  td_approximation="TDA" if self.tda.get() else None)
        p.optimization_recalc_steps(config)
        config["_work_root"]=self.host._work_root()
        return config

    def prepare(self):
        try:
            if self.host.busy:
                return
            config=self.config()
            ids=[self.molecules.get(i) for i in self.molecules.curselection()]
            stages=[s for s,v in self.stages.items() if v.get()]
            folder=f.prepare(config,self.batch.get(),ids,stages,self.descendants.get())
            self.run_combo.configure(values=[folder.name,*self.run_combo.cget("values")])
            self.run_id.set(folder.name)
            self.load_run()
            self.status.set(f"已生成 {folder}；双击阶段可编辑 GJF。设置变化后请生成新重算，已有输入不会自动改写。")
        except Exception as exc:
            messagebox.showerror("生成重算",str(exc))

    def current(self):
        if not self.batch.get() or not self.run_id.get():
            raise p.PipelineError("请先选择或生成一份重算记录。")
        return f.read_run(p.batch_directory({"_work_root":self.host._work_root()},self.batch.get()),self.run_id.get())

    def load_run(self):
        self.tree.delete(*self.tree.get_children())
        if not self.run_id.get():
            return
        folder,state=self.current()
        self.load_settings(state["settings"])
        for molecule in state["molecules"]:
            for stage in state["stages"]:
                dep=state["dependencies"][molecule].get(stage)
                parent=(f.PARENTS[stage]+" ← "+{"selected":"本次所选父阶段","main":"主批次已完成结果","fallback":"已有重算结果"}[dep["source"]]) if dep else "起始结构（本批次 initial.xyz）"
                job=state.get("jobs",{}).get(molecule,{}).get(stage,{})
                status=job.get("last_status","未提交")
                if (folder/molecule/f"{stage}.out").is_file():
                    status+=" / 本地有效" if f.valid_output(folder/molecule/f"{stage}.out",stage) else " / 未完成或失败"
                self.tree.insert("","end",iid=molecule+":"+stage,values=(molecule,LABELS[stage],parent,job.get("job_id",""),status))
        self.status.set(str(folder)+"；已载入该记录设置。修改表单后需生成新重算，已有 GJF 不会自动改写。")

    def open_editor(self):
        try:
            folder,state=self.current()
            if self.editor and self.editor.winfo_exists():
                self.editor.lift()
                return
            window=self.editor=Toplevel(self.host.root)
            window.title("GJF 编辑器 · "+folder.name)
            window.geometry("1050x700")
            window.columnconfigure(1,weight=1);window.rowconfigure(0,weight=1)
            listing=Listbox(window,exportselection=False,width=26)
            listing.grid(row=0,column=0,sticky="ns",padx=5,pady=5)
            text=Text(window,undo=True,wrap="none",font=("Consolas",11))
            text.grid(row=0,column=1,sticky="nsew",padx=5,pady=5)
            scroll=ttk.Scrollbar(window,orient="vertical",command=text.yview)
            scroll.grid(row=0,column=2,sticky="ns");text.configure(yscrollcommand=scroll.set)
            horizontal=ttk.Scrollbar(window,orient="horizontal",command=text.xview)
            horizontal.grid(row=1,column=1,sticky="ew");text.configure(xscrollcommand=horizontal.set)
            self.editor_text=text;self.editor_folder=folder;self.editor_key=None
            keys=[(m,s) for m in state["molecules"] for s in state["stages"]]
            for m,s in keys:
                listing.insert(END,m+" / "+s)
            self.editor_editable=not state.get("input_signatures")
            def save(show=False):
                if self.editor_key and self.editor_editable:
                    m,s=self.editor_key
                    value=text.get("1.0","end-1c")
                    try:
                        current=p.read_state(folder/".pipeline_state.json")
                        if current.get("input_signatures"):
                            raise p.PipelineError("该记录已开始提交，编辑器不能再保存；请新建重算。")
                        f.validate_input(value,s)
                        (folder/m/f"{s}.gjf").write_text(value.rstrip()+"\n\n",encoding="utf-8",newline="\n")
                    except Exception as exc:
                        messagebox.showerror("保存 GJF",str(exc),parent=window)
                        return False
                if show:
                    self.status.set("GJF 已保存到 "+str(folder))
                return True
            def select(event=None):
                if not listing.curselection():return
                if not save():
                    if self.editor_key:
                        listing.selection_clear(0,END)
                        listing.selection_set(keys.index(self.editor_key))
                    return
                self.editor_key=keys[listing.curselection()[0]]
                m,s=self.editor_key
                window.title(f"GJF 编辑器 · {folder.name} · {m}/{s}.gjf")
                text.configure(state="normal");text.delete("1.0",END)
                text.insert("1.0",(folder/m/f"{s}.gjf").read_text(encoding="utf-8"));text.edit_reset()
                if not self.editor_editable:text.configure(state="disabled")
            def close():
                if save():
                    window.destroy();self.editor=None;self.editor_key=None
            listing.bind("<<ListboxSelect>>",select)
            window.protocol("WM_DELETE_WINDOW",close)
            bar=ttk.Frame(window)
            bar.grid(row=2,column=1,sticky="w",padx=8,pady=5)
            ttk.Button(bar,text="保存当前 GJF",command=lambda:save(True)).pack(side="left",padx=3)
            def undo():
                try:text.edit_undo()
                except Exception:pass
            def redo():
                try:text.edit_redo()
                except Exception:pass
            ttk.Button(bar,text="撤销",command=undo).pack(side="left",padx=3)
            ttk.Button(bar,text="重做",command=redo).pack(side="left",padx=3)
            def discard():
                window.destroy();self.editor=None;self.editor_key=None
            ttk.Button(bar,text="放弃未保存修改并关闭",command=discard).pack(side="left",padx=3)
            ttk.Label(window,text="切换文件或关闭窗口时自动保存。保留 %chk/%oldchk 和单阶段布局；可修改 route、坐标及附加输入。"
                      if self.editor_editable else "此记录已开始提交，为保护已提交输入，当前只读。",wraplength=900).grid(row=3,column=0,columnspan=3,sticky="w",padx=8,pady=4)
            window.bind("<Control-s>",lambda e:save(True))
            self.editor_save=save
            selected=self.tree.selection()
            index=next((i for i,(m,s) in enumerate(keys) if selected and m+":"+s==selected[0]),0)
            listing.selection_set(index);select()
        except Exception as exc:
            messagebox.showerror("GJF 编辑器",str(exc))

    def action(self,label,operation):
        if self.host.busy:return
        try:
            config=self.config(auth=True)
            folder,state=self.current()
            batch,run=self.batch.get(),folder.name
            if self.editor and self.editor.winfo_exists():
                if self.editor_folder != folder:
                    raise p.PipelineError("请先关闭另一重算记录的编辑器。")
                if not self.editor_save():return
                self.editor.destroy();self.editor=None
        except Exception as exc:
            messagebox.showerror(label,str(exc));return
        def emit(line):self.host.messages.put(("fallback_progress",line))
        def worker():
            try:
                with cluster_access.connection_scope(config):
                    result=operation(config,batch,run,emit)
                return 0,str(result)
            except Exception as exc:
                emit("失败："+str(exc))
                raise
        def done(code,output):
            if batch==self.batch.get() and run==self.run_id.get():self.load_run()
            self.status.set(label+"完成："+output)
        self.host._start_task(label,worker,done)

    def submit(self):
        self.action("提交 fallback 重算",lambda c,b,r,e:f.submit(c,b,r,e))

    def refresh_status(self):
        self.action("刷新 fallback 状态",lambda c,b,r,e:json.dumps(f.refresh(c,b,r),ensure_ascii=False))

    def collect(self):
        checkpoints=self.checkpoints.get()
        self.action("回收 fallback 结果",lambda c,b,r,e:f.collect_runs(c,b,[r],checkpoints,e))

    def open_folder(self):
        try:os.startfile(self.current()[0])
        except Exception as exc:messagebox.showerror("重算目录",str(exc))
