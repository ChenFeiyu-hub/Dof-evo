"""Materialize only the specified data files from the contributor's handoff ZIP."""
import argparse
import json
from pathlib import Path
import shutil
import tempfile
from zipfile import ZipFile

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    dest=args.out.expanduser().resolve()
    if dest.exists():parser.error("Provide a new output directory")
    allowed=json.loads(Path(__file__).with_name("author_inputs.json").read_text())
    dest.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(args.archive) as archive, tempfile.TemporaryDirectory(dir=dest.parent) as temporary:
        tree=Path(temporary)/"inputs";tree.mkdir()
        for rel in allowed:
            matches=[i for i in archive.infolist() if i.filename.endswith("/inputs/"+rel) or i.filename=="inputs/"+rel]
            if len(matches)!=1:raise ValueError(f"Expected one copy of {rel}, found {len(matches)}")
            target=tree/rel
            target.parent.mkdir(parents=True,exist_ok=True)
            with archive.open(matches[0]) as src, target.open("xb") as output:shutil.copyfileobj(src,output)
        tree.rename(dest)
    print(f"{len(allowed)} contributor input files in {dest}")

if __name__=="__main__":main()

