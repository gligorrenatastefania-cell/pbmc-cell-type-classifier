"""Compare two metrics.json files; exit 1 if any number differs by more than --tol.

Used by CI to check that a from-scratch run reproduces the committed results.
CellTypist's majority voting re-clusters the cells internally, and scANVI trains a neural
network; both give slightly different results on different CPUs, so keys matching
--loose-key get --loose-tol.
"""
import argparse
import json
import sys


def flatten(d, prefix=""):
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            yield from flatten(v, key + ".")
        elif isinstance(v, (int, float)) and not isinstance(v, bool):
            yield key, float(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("committed")
    ap.add_argument("fresh")
    ap.add_argument("--tol", type=float, default=0.02)
    ap.add_argument("--loose-key", default="CellTypist + voting,scANVI,B_correction_lupus_per_type",
                    help="comma-separated substrings of keys that get --loose-tol")
    ap.add_argument("--loose-tol", type=float, default=0.05)
    a = ap.parse_args()
    old = dict(flatten(json.load(open(a.committed))))
    new = dict(flatten(json.load(open(a.fresh))))
    loose = [x for x in a.loose_key.split(",") if x]

    def tol(k):
        return a.loose_tol if any(x in k for x in loose) else a.tol
    bad = [(k, old[k], new.get(k)) for k in old
           if k not in new or abs(old[k] - new[k]) > tol(k) * max(1.0, abs(old[k]))]
    for k, o, n in bad:
        print(f"DIFFERENT {k}: committed {o} vs fresh {n}")
    print(f"{len(old) - len(bad)}/{len(old)} numbers reproduced within tolerance ({a.tol}; {a.loose_tol} for '{a.loose_key}')")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
