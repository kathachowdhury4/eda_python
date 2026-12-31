"""Tkinter single-user workbench, shares catalogue and run service. No front-end JavaScript."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import json,threading,io,logging
from .observability import instrument,contextual_target,configure_logging,emit
from .errors import ValidationError,public_error
import tkinter as tk
from tkinter import ttk,messagebox,filedialog
from .service import Service
from .models import MODELS
from .visuals import render
@instrument("desktop_launch")
def launch(db_path: '_EDAAny'=None) -> None:
    configure_logging()
    s=Service(db_path);root=tk.Tk();root.title("EDA Studio — Python Workbench");root.geometry("1150x780")
    root.columnconfigure(1,weight=1);root.rowconfigure(1,weight=1)
    ttk.Label(root,text="EDA Studio  |  Reference fixtures (not qualified)",font=("TkDefaultFont",16,"bold")).grid(row=0,column=0,columnspan=2,padx=16,pady=12,sticky="w")
    left=ttk.Frame(root,padding=12);left.grid(row=1,column=0,sticky="ns");right=ttk.Frame(root,padding=12);right.grid(row=1,column=1,sticky="nsew");right.columnconfigure(0,weight=1);right.rowconfigure(3,weight=1)
    labels=[];ids=[]
    for fid,m in sorted(MODELS.items()):ids.append(s.catalog.fixture_id(fid));labels.append(fid+"  "+m.label)
    ttk.Label(left,text="Model reference fixtures").pack(anchor="w");box=tk.Listbox(left,height=30,width=43,exportselection=False);scroll=ttk.Scrollbar(left,orient="vertical",command=box.yview);box.configure(yscrollcommand=scroll.set);scroll.pack(side="right",fill="y");box.pack(side="left",fill="both")
    for label in labels:box.insert("end",label)
    title=ttk.Label(right,text="Choose a model",font=("TkDefaultFont",13,"bold"),wraplength=620);title.grid(row=0,column=0,sticky="w")
    params=tk.Text(right,height=12,wrap="none");params.grid(row=1,column=0,sticky="ew",pady=8)
    status=tk.StringVar(value="Ready");ttk.Label(right,textvariable=status).grid(row=4,column=0,sticky="w")
    result_text=tk.Text(right,wrap="word");result_text.grid(row=3,column=0,sticky="nsew")
    current={"id":None}
    def select(_: '_EDAAny'=None) -> None:
        if not box.curselection():return
        i=box.curselection()[0];id=ids[i];r=s.catalog.get(id);current["id"]=id;title.configure(text=r["family_name"]+" — "+id);params.delete("1.0","end");params.insert("1.0",json.dumps(r["runtime"]["parameters"],indent=2))
    def show(r: '_EDAAny') -> None:
        run_button.state(["!disabled"]);status.set(r["status"]+" · "+r["id"]);result_text.delete("1.0","end");result_text.insert("1.0",json.dumps(r["result"]["metrics"] if r["result"] else r["error"],indent=2))
        if r["result"]:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
            from matplotlib.image import imread
            fig=Figure(figsize=(7,5));ax=fig.add_subplot(111);ax.imshow(imread(io.BytesIO(render(r["result"]))));ax.axis("off")
            window=tk.Toplevel(root);window.title("Computed result");canvas=FigureCanvasTkAgg(fig,master=window);canvas.draw();canvas.get_tk_widget().pack(fill="both",expand=True)
    def run() -> None:
        try:
            p=json.loads(params.get("1.0","end"));id=current["id"]
            if not id:raise ValidationError("No model selected")
        except (json.JSONDecodeError,ValidationError) as exc:
            emit(logging.WARNING,"desktop_input_rejected",error_code=public_error(exc)["code"]);messagebox.showerror("Invalid input","Choose a model and enter valid JSON.");return
        run_button.state(["disabled"]);status.set("Executing bounded solver...")
        def worker() -> None:
            try:r=s.run(id,p);root.after(0,lambda:show(r))
            except Exception as e:
                msg=_eda_handled_error(e)
                def error() -> None:run_button.state(["!disabled"]);status.set("Rejected");messagebox.showerror("Run rejected",msg)
                root.after(0,error)
        threading.Thread(target=contextual_target(worker),daemon=True).start()
    def project_run() -> None:
        src=filedialog.askopenfilename(filetypes=[("JSON project","*.json")])
        if not src:return
        parent=filedialog.askdirectory()
        if not parent:return
        from pathlib import Path
        import uuid
        from .project_clients031 import desktop_submit
        try:spec=json.loads(Path(src).read_text())
        except Exception as e:messagebox.showerror("Invalid project",_eda_handled_error(e));return
        dest=Path(parent)/("eda-project-"+uuid.uuid4().hex[:12])
        def worker() -> None:
            try:
                r=desktop_submit(spec,dest)
                def display() -> None:
                    status.set("Verified project: "+str(dest));result_text.delete("1.0","end");result_text.insert("1.0",json.dumps(r,indent=2))
                root.after(0,display)
            except Exception as e:
                msg=_eda_handled_error(e);root.after(0,lambda:messagebox.showerror("Project rejected",msg))
        threading.Thread(target=contextual_target(worker),daemon=True).start()
    def compile_dialog() -> None:
        from .upgrade066.compiler import DEFAULT_SOURCE,compile_project,export_project
        dlg=tk.Toplevel(root);dlg.title("EDA hardware compiler");dlg.geometry("850x650");dlg.columnconfigure(0,weight=1);dlg.rowconfigure(2,weight=1);dlg.rowconfigure(4,weight=1)
        lang=tk.StringVar(value="python")
        ttk.Combobox(dlg,textvariable=lang,values=("python","cpp"),state="readonly").grid(row=0,column=0,sticky="ew")
        ttk.Label(dlg,text="Source (Python hardware DSL or restricted C++)").grid(row=1,column=0,sticky="w")
        editor=tk.Text(dlg,height=9);editor.grid(row=2,column=0,sticky="nsew");editor.insert("1.0",DEFAULT_SOURCE)
        controls=ttk.Frame(dlg);controls.grid(row=3,column=0,sticky="ew")
        evidence=tk.Text(dlg,height=14,wrap="word");evidence.grid(row=4,column=0,sticky="nsew")
        def execute(save: 'bool'=False) -> None:
            import uuid
            from pathlib import Path
            source=editor.get("1.0","end-1c");language=lang.get()
            location=filedialog.askdirectory(parent=dlg) if save else None
            if save and not location:return
            try:
                r=export_project(source,Path(location)/("compiler-"+uuid.uuid4().hex[:10]),language=language) if save else compile_project(source,language=language)
                evidence.delete("1.0","end");evidence.insert("1.0",r["rtl"]+"\n"+json.dumps({k:v for k,v in r["gate_proof"].items() if k in ("status","checked","failed","reason","scope")},indent=2))
            except Exception as ex:messagebox.showerror("Compile rejected",_eda_handled_error(ex),parent=dlg)
        ttk.Button(controls,text="Compile and verify",command=execute).pack(side="left")
        ttk.Button(controls,text="Export project",command=lambda:execute(True)).pack(side="left")
    ttk.Button(right,text="Hardware compiler",command=compile_dialog).grid(row=2,column=0)
    ttk.Button(right,text="Run project JSON",command=project_run).grid(row=2,column=0,sticky="e")
    run_button=ttk.Button(right,text="Run solver",command=run);run_button.grid(row=2,column=0,sticky="w");box.bind("<<ListboxSelect>>",select);box.selection_set(0);select();root.mainloop()
