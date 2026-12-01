"""Render the manuscript panels from source tables into a separate directory."""
import argparse
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent
MAIN = {f"F{i}": (f"figure{i}", "draw" if i == 3 else "plot_main") for i in range(1, 4)}
SUPP = {}
for start, end, folder, script in (
    (1, 4, "supp", "draw_figures"), (5, 8, "supp", "plot_continuation"),
    (9, 10, "supp", "draw_s9_s10"), (11, 12, "supp", "draw_s11_s12"),
    (13, 13, "supp", "draw_s13"), (14, 15, "s14_s15", "draw"),
    (16, 16, "s16", "draw"), (17, 17, "s17", "draw"),
):
    for number in range(start, end + 1):
        SUPP[f"S{number}"] = (folder, script)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("selection", choices=["main", "supplement", "all", *MAIN, *SUPP])
    parser.add_argument("--data", type=Path, default=REPO / "data" / "figures")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--font", help="Font family, e.g. Arial; automatically uses an installed Arial or DejaVu Sans")
    parser.add_argument("--font-dir", type=Path, help="Optional directory of TrueType fonts")
    args = parser.parse_args()
    jobs = {**MAIN, **SUPP}
    selection = {"main": MAIN, "supplement": SUPP, "all": jobs}.get(args.selection, [args.selection])
    out = args.out.resolve()
    data = args.data.expanduser().resolve(strict=True)
    if out == data or data in out.parents or out in data.parents:
        parser.error("Use a separate output directory outside the figure inputs")
    for sub in ("output/pdf", "metadata", "metadata/model", "metadata/go", "metadata/tf"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    for key in selection:
        folder, script = jobs[key]
        env = dict(os.environ, DOF_FIGURE_DATA=str(data / folder), DOF_FIGURE_OUT=str(out),
                   PYTHONPATH=os.pathsep.join(filter(None,[str(REPO/"figures"),os.environ.get("PYTHONPATH")])),
                   PYTHONIOENCODING="utf-8", PYTHONDONTWRITEBYTECODE="1")
        if args.font:
            env["DOF_FONT"] = args.font
        if args.font_dir:
            env["DOF_FONT_DIR"] = str(args.font_dir.expanduser().resolve(strict=True))
        extra = ["--figure",key] if key in SUPP and (int(key[1:]) <= 12 or key in ("S14","S15")) else []
        subprocess.run([sys.executable, str(REPO/"figures"/folder/(script+".py")), *extra], env=env, check=True)
    print(out / "output" / "pdf")

if __name__ == "__main__":
    main()

