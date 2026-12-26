"""Pairwise identity worker for MSV strain assignment.

Identity follows Muhire et al. 2013 (Arch Virol, doi:10.1007/s00705-012-1601-7):
identity = 1 - M/N, where N counts only alignment columns in which neither
sequence carries a gap. Alignment is global Needleman-Wunsch (parasail,
affine gaps: match +2, mismatch -1, gap open 10, gap extend 1).
"""
import os, pickle, pathlib
import parasail

CACHE = pathlib.Path(os.environ["CS_WORKDIR"]) / ".cache"
_P = pickle.load(open(CACHE / "assign_input.pkl", "rb"))
REFS, QRYS = _P["refs"], _P["qrys"]
REF_SEQ = [r["rot"] for r in REFS]
MAT = parasail.matrix_create("ACGTN", 2, -1)

def pid(a, b):
    r = parasail.nw_trace_scan_16(a, b, 10, 1, MAT)
    q, t = r.traceback.query, r.traceback.ref
    m = n = 0
    for x, y in zip(q, t):
        if x == "-" or y == "-":
            continue
        n += 1
        if x == y:
            m += 1
    return m / n if n else float("nan")

def row(i):
    a = QRYS[i]["rot"]
    return i, [pid(a, b) for b in REF_SEQ]
