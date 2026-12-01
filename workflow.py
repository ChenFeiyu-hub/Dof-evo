"""Recompute the two Chlamydomonas time courses from paired-fragment counts."""
import argparse
from contextlib import contextmanager
from pathlib import Path
import json
import os
import subprocess
import sys

REPO=Path(__file__).resolve().parent
sys.path.insert(0,str(REPO/"analysis"))
from inputs import VARIANTS, config_file, prepare
import derive

DEPS={
    "prepare": (), "bgi": ("prepare",), "reference": ("prepare",),
    "clusters": ("bgi","reference"), "fate": ("clusters",),
    "joint": ("clusters","bgi"), "go": ("clusters",),
    "model-inputs": ("bgi",), "mash-single": ("model-inputs",),
    "mash-window": ("model-inputs",), "network": ("joint",),
    "sampling-sensitivity": ("prepare",), "cluster-stability": ("clusters",),
    "mash-validation": ("model-inputs",),
    "ddtw-diagnostics": ("fate",),
    "membership-sensitivity": ("fate","mash-single"),
    "single-windows": ("mash-single","clusters"),
    "tables": ("fate","go","joint","mash-single","mash-window","network"),
    "supplement-tables": ("tables","sampling-sensitivity","cluster-stability","mash-validation","ddtw-diagnostics","membership-sensitivity","single-windows"),
    "all": ("supplement-tables",),
}

@contextmanager
def writer(run):
    lock=run/".writer"
    try:
        handle=lock.open("x",encoding="utf-8")
    except FileExistsError:
        raise ValueError(f"Output directory already has a writer. Check its PID in {lock}.") from None
    try:
        with handle: handle.write(str(os.getpid()))
        yield
    finally:
        lock.unlink(missing_ok=True)

def state_file(path, data):
    temp=path.with_suffix(".tmp")
    temp.write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")
    temp.replace(path)

def input_contract(config):
    cfg=json.loads(config.read_text(encoding="utf-8-sig"))
    files=[config,config_file(config,cfg["samples"])]
    files.extend(config_file(config,v) for v in cfg["counts"].values())
    default_sites=REPO/"data/figures/figure3/inputs/promoter_exact_sites.tsv"
    files.append(config_file(config,cfg["promoter_sites"]) if cfg.get("promoter_sites") else default_sites)
    files.append(REPO/"data/figures/supp/data/control_context/library_QC.tsv")
    for key in ("annotations","agrigo"):
        files.extend(sorted(p for p in config_file(config,cfg[key]).rglob("*") if p.is_file()))
    files.extend(p for root in ("config","analysis") for p in (REPO/root).rglob("*") if p.is_file() and p.suffix in (".R",".py",".json"))
    files.append(Path(__file__))
    return [[str(p.resolve()),p.stat().st_size,p.stat().st_mtime_ns] for p in files]

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage",choices=DEPS)
    ap.add_argument("--config",type=Path,default=REPO/"config/study.json")
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--workers",type=int,default=1)
    ap.add_argument("--rscript",default="Rscript")
    args=ap.parse_args()
    if args.workers<1:ap.error("Use at least one worker")
    cfg=args.config.expanduser().resolve(strict=True)
    run=args.out.expanduser().resolve()
    if run == REPO or run in REPO.parents or any(run.is_relative_to(REPO/k) for k in ("data","config","analysis","figures","motifs","evolution","tests","docs")):
        ap.error("Choose a separate directory for computed results")
    run.mkdir(parents=True,exist_ok=True)
    cfg_data=json.loads(cfg.read_text(encoding="utf-8-sig"))
    workenv={**os.environ,"DOF_RUN":str(run),"DOF_WORKERS":str(args.workers),"PYTHONIOENCODING":"utf-8","PYTHONDONTWRITEBYTECODE":"1"}
    def r(name,*arguments):
        subprocess.run([args.rscript,"--vanilla",str(REPO/"analysis/r"/(name+".R")),*map(str,arguments)],env=workenv,check=True)
    def py(name,*arguments):
        subprocess.run([sys.executable,str(REPO/"analysis"/(name+".py")),*map(str,arguments)],env=workenv,check=True)
    def execute(stage):
        if stage=="prepare":prepare(cfg,run,args.workers)
        elif stage in ("bgi","sampling-sensitivity"):
            variants=VARIANTS.values() if stage=="bgi" else ("psr1_unadjusted","psr1_E_only")
            for v in variants:r("fit","--results",run,"--variant",v)
        elif stage=="reference":r("reference",run)
        elif stage=="clusters":
            from gene_ontology import foregrounds
            derive.cluster_input(run)
            r("clusters",run,"--workers",args.workers)
            foregrounds(run)
        elif stage=="fate":r("fate",run)
        elif stage=="cluster-stability":r("culture_stability",run,args.workers)
        elif stage=="ddtw-diagnostics":py("ddtw_diagnostics",run)
        elif stage=="membership-sensitivity":
            for mode in ("stability","fate","curves"):r("membership",mode,run,args.workers)
            py("membership_summary",run)
        elif stage=="single-windows":py("single_windows",run)
        elif stage=="joint":
            derive.prepare_joint(run)
            py("joint");py("joint_panels")
            derive.signed_network(run)
        elif stage=="go":
            from gene_ontology import summarize
            summarize(run,config_file(cfg,cfg_data["agrigo"]))
        elif stage=="model-inputs":derive.model_inputs(run)
        elif stage=="mash-single":
            r("mash_single",run);py("single_posteriors",run)
        elif stage=="mash-window":
            r("mash_window",run);py("window_posteriors")
        elif stage=="mash-validation":r("mash_validation",run)
        elif stage=="network":
            py("compute_network");py("select_network")
        elif stage=="tables":
            from panel_data import export
            sites=config_file(cfg,cfg_data["promoter_sites"]) if cfg_data.get("promoter_sites") else None
            export(run,sites)
        elif stage=="supplement-tables":
            from supplement_panels import export
            export(run)
    with writer(run):
        status=run/"status";status.mkdir(exist_ok=True)
        identity=status/"inputs.json"
        contract=input_contract(cfg)
        if identity.exists() and json.loads(identity.read_text(encoding="utf-8"))!=contract:
            ap.error("The configured files or workflow changed. Use a fresh output directory.")
        state_file(identity,contract)
        def visit(stage):
            for dep in DEPS[stage]:visit(dep)
            ok=status/(stage+".json")
            if ok.exists():return
            print("START",stage,flush=True)
            execute(stage)
            state_file(ok,{"stage":stage,"complete":True})
            print("DONE",stage,flush=True)
        visit(args.stage)

if __name__=="__main__":
    main()

