"""Portable I/O; standard library only. No network or checksum step."""
import csv
import gzip
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASES = "ACGT"


def op(path, mode="rt"):
    return (gzip.open if str(path).endswith(".gz") else open)(path, mode, encoding="utf-8", newline="")


def read_tsv(path):
    with op(path) as f:
        return list(csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"))


def write_tsv(path, rows, fields=None):
    rows = list(rows)
    fields = fields or list(dict.fromkeys(k for r in rows for k in r))
    if not fields:
        raise ValueError("Empty output needs explicit column names")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with op(path, "wt") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="raise", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def save_json(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    temp.replace(path)


def load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def truth(x):
    return str(x).lower() in ("true", "1", "yes")


def gene_id(x):
    m = re.search(r"Cre\d+\.g\d+", x)
    return m.group() if m else x.split("_4532")[0].split(".v6")[0]


def fasta(path):
    data, name, chunks = {}, None, []
    with op(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    data[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                if name in data:
                    raise ValueError("Duplicate FASTA name: " + name)
                chunks = []
            elif line.strip():
                if name is None:
                    raise ValueError("FASTA has sequence before header")
                chunks.append(line.strip())
    if name is not None:
        data[name] = "".join(chunks).upper()
    return data


def write_fasta(path, records):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with op(path, "wt") as f:
        for name, seq in records:
            f.write(">" + name + "\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
