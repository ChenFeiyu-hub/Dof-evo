"""Dependency-free Newick IO and edge-based rerooting; no phylogenetic inference.

The parser/IO design reuses the project's figure_common.py approach, extended to
Decimal lengths and explicit undirected edge support so rerooting cannot move
support values to a different unrooted bipartition.
"""
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

OUTGROUP = ['Chloh_KAI7841424.1', 'Chlre_Cre12.g521150_4532.1.p', 'Gonpe_KXZ52853.1', 'Volca_Vocar.0037s0106.1.p']
TARGET = 'Arath_AT4G21030.1'
GRAY = '#B9BDC5'
GROUPS = [
    ('Angiosperms', '#A89AD7', 'Acoam Ambtr Aquco Arath Bradi Glyma Lacsa Medtr Orysa Poptr Setvi Solly Sorbi Spipo Vitvi Zeama Zosma', 485),
    ('Gymnosperms', '#C99BC7', 'Ginbi Metgl Thupl Torgr', 62),
    ('Ferns', '#83BDA0', 'Azofi Salcu', 21),
    ('Bryophytes', '#9A9BD1', 'Antag Antpu Marpo Phypa Pohnu Sphfa', 57),
    ('Streptophyte algae', '#89BBDD', 'Chabr Kleni Mesvi', 3),
    ('Chlorophyta', '#A0D5B3', 'Chloh Chlre Gonpe Volca', 4),
]
MAPPING = {s: (g, color) for g, color, species, _ in GROUPS for s in species.split()}


def write_tsv(path, rows, fields=None):
    rows = list(rows)
    with Path(path).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def checks(path, values):
    write_tsv(path, [dict(metric=k, value=v) for k, v in values.items()])


def read_tree(path):
    tokens = re.findall(r"'(?:[^']|'')*'|\[[^\]]*\]|[^\s(),:;]+|[(),:;]", Path(path).read_text(encoding='utf-8-sig'))
    assert not any(t.startswith('[') for t in tokens), 'Comments need explicit preservation'
    pos = 0
    nodes = {}
    def parse():
        nonlocal pos
        children = []
        if tokens[pos] == '(':
            pos += 1
            children.append(parse())
            while tokens[pos] == ',':
                pos += 1
                children.append(parse())
            assert tokens[pos] == ')'
            pos += 1
        label = ''
        if tokens[pos] not in ',):;':
            label = tokens[pos]
            if label.startswith("'"):
                label = label[1:-1].replace("''", "'")
            pos += 1
        length = Decimal(0)
        if tokens[pos] == ':':
            pos += 1
            length = Decimal(tokens[pos])
            pos += 1
        assert length.is_finite() and length >= 0
        ident = f'N{len(nodes)+1:04d}'
        nodes[ident] = dict(id=ident, children=children, label=label, length=length)
        return ident
    root = parse()
    assert tokens[pos:] == [';']
    return root, nodes


def descendants(nodes, root):
    result = {}
    def walk(i):
        n = nodes[i]
        result[i] = frozenset([n['label']]) if not n['children'] else frozenset().union(*(walk(c) for c in n['children']))
        return result[i]
    walk(root)
    return result


def graph_from_tree(nodes):
    graph = {i: {} for i in nodes}
    for i, n in nodes.items():
        for child in n['children']:
            c = nodes[child]
            e = dict(length=c['length'], support=c['label'] if c['children'] else '', source_child=child)
            graph[i][child] = e
            graph[child][i] = e
    return graph


def canonical(side, all_tips):
    a, b = tuple(sorted(side)), tuple(sorted(all_tips - side))
    return min((a, b), key=lambda x: (len(x), x))


def split_records(root, nodes):
    desc = descendants(nodes, root)
    all_tips = desc[root]
    result = defaultdict(list)
    for i, n in nodes.items():
        if i == root:
            continue
        key = canonical(desc[i], all_tips)
        result[key].append((n['length'], n['label'] if n['children'] else ''))
    return result


def split_sha(side):
    return hashlib.sha256('\n'.join(side).encode()).hexdigest()


def root_on_edge(root, nodes):
    desc = descendants(nodes, root)
    target = frozenset(OUTGROUP)
    assert len(desc[root]) == 632
    matches = [i for i in nodes if desc[i] == target]
    assert len(matches) == 1, 'Four Chlorophyta must form exactly one clade'
    out = matches[0]
    parent = next(i for i, n in nodes.items() if out in n['children'])
    graph = graph_from_tree(nodes)
    edge = graph[parent].pop(out)
    graph[out].pop(parent)
    newroot = 'R0000'
    graph[newroot] = {}
    for endpoint in (out, parent):
        half = dict(edge, length=edge['length']/2)
        graph[newroot][endpoint] = half
        graph[endpoint][newroot] = half
    newnodes = {}
    def orient(i, prev=None):
        old = nodes.get(i)
        incoming = graph[i][prev] if prev is not None else None
        children = [j for j in graph[i] if j != prev]
        label = old['label'] if old and not old['children'] else (incoming['support'] if incoming else '')
        newnodes[i] = dict(id=i, children=children, label=label, length=incoming['length'] if incoming else Decimal(0))
        for j in children:
            orient(j, i)
    orient(newroot)
    return newroot, newnodes, dict(original_parent=parent, original_outgroup_node=out, original_length=str(edge['length']), support=edge['support'], root_fraction='0.5')


def write_newick(path, root, nodes):
    def quote(s):
        return "'" + s.replace("'", "''") + "'" if re.search(r"[\s():,;'\[\]]", s) else s
    def rec(i):
        n = nodes[i]
        value = '(' + ','.join(rec(c) for c in n['children']) + ')' if n['children'] else ''
        value += quote(n['label'])
        if i != root:
            value += ':' + str(n['length'])
        return value
    Path(path).write_text(rec(root) + ';\n', encoding='utf-8')


def pair_distances(root, nodes):
    graph = graph_from_tree(nodes)
    tips = {n['label']: i for i, n in nodes.items() if not n['children']}
    names = sorted(tips)
    for index, name in enumerate(names[:-1]):
        distances = {}
        stack = [(tips[name], None, Decimal(0))]
        while stack:
            i, prev, distance = stack.pop()
            if not nodes[i]['children']:
                distances[nodes[i]['label']] = distance
            for j, e in graph[i].items():
                if j != prev:
                    stack.append((j, i, distance+e['length']))
        for other in names[index+1:]:
            yield (name, other), distances[other]


