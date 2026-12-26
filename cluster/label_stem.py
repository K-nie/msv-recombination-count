#!/usr/bin/env python3
"""Label the branch leading to the MSV-A clade as {Foreground} in a Newick tree.

HyPhy reads branch labels written as ){Foreground} after an internal node. The
clade is found as the smallest node whose tip set contains every MSV-A tip; the
script reports how many non-MSV-A tips that node also contains, so a tree in
which MSV-A is not monophyletic is visible rather than silently mislabelled.

Usage: python3 label_stem.py <tree.treefile> <A-accession-list> <out.nwk>
"""
import sys, re

def parse(nwk):
    s = nwk.strip().rstrip(";")
    pos = [0]
    def node():
        if s[pos[0]] == "(":
            pos[0] += 1
            ch = [node()]
            while s[pos[0]] == ",":
                pos[0] += 1
                ch.append(node())
            assert s[pos[0]] == ")"
            close = pos[0]
            pos[0] += 1
            m = re.match(r"[^,\)\(;]*", s[pos[0]:])
            pos[0] += m.end()
            return {"children": ch, "close": close}
        m = re.match(r"[^,\)\(;:]*", s[pos[0]:])
        name = m.group(0)
        pos[0] += m.end()
        m2 = re.match(r":[^,\)\(;]*", s[pos[0]:])
        if m2:
            pos[0] += m2.end()
        return {"children": [], "name": name}
    return node(), s

def tips(n):
    return [n["name"]] if not n["children"] else [t for c in n["children"] for t in tips(c)]

def main(tree_path, acc_path, out_path):
    nwk = open(tree_path).read()
    root, s = parse(nwk)
    want = {l.strip() for l in open(acc_path) if l.strip()}
    all_tips = tips(root)
    a_tips = {t for t in all_tips if t.split("_")[0] in want}
    print(f"tips {len(all_tips)}, MSV-A tips {len(a_tips)}")
    # The tree is unrooted, so the MSV-A stem is a bipartition, not a clade: the
    # branch is the same whether the MSV-A tips sit below a node or are its
    # complement. Both cases are accepted, the second reported as such.
    allset = set(all_tips)
    best, mode = None, None
    def walk(n):
        nonlocal best, mode
        ts = set(tips(n))
        if n["children"]:
            if ts == a_tips and best is None:
                best, mode = n, "clade"
            elif allset - ts == a_tips and best is None:
                best, mode = n, "complement"
        for c in n["children"]:
            walk(c)
    walk(root)
    if best is None:
        # no exact bipartition: fall back to the smallest node containing them all
        def walk2(n):
            nonlocal best, mode
            ts = set(tips(n))
            if n["children"] and a_tips <= ts:
                if best is None or len(ts) < len(set(tips(best))):
                    best, mode = n, "paraphyletic"
            for c in n["children"]:
                walk2(c)
        walk2(root)
    if best is None or not best["children"]:
        sys.exit("no internal node contains the MSV-A tips")
    ts = set(tips(best))
    extra = sorted((allset - ts) if mode == "complement" else (ts - a_tips))
    print(f"match: {mode}; labelled branch separates {len(ts) if mode!='complement' else len(allset-ts)} tips; "
          f"non-MSV-A tips on the MSV-A side: {len(extra) if mode!='complement' else len(extra - a_tips) if isinstance(extra,set) else len([e for e in extra if e not in a_tips])} "
          f"{[e for e in extra if e not in a_tips][:6]}")
    k = best["close"] + 1
    out = s[:k] + "{Foreground}" + s[k:] + ";"
    open(out_path, "w").write(out)
    print("wrote", out_path)

if __name__ == "__main__":
    main(*sys.argv[1:4])
