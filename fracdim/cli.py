"""Command line entry point: python -m fracdim <object>"""

from __future__ import annotations

import argparse
import json

import numpy as np

from . import box_dimension, dfa_alpha, higuchi_fd
from . import generators


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="fracdim",
        description="Fractal dimension with the scaling curve, not just the number.",
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    box = sub.add_parser("box", help="box-counting dimension of a built-in object")
    box.add_argument(
        "object",
        choices=["line", "square", "sierpinski", "koch", "brownian"],
    )
    box.add_argument("--json", action="store_true")

    ts = sub.add_parser("series", help="Higuchi and DFA of a built-in series")
    ts.add_argument("kind", choices=["white", "pink", "sine"])
    ts.add_argument("--n", type=int, default=4096)
    ts.add_argument("--json", action="store_true")

    args = ap.parse_args(argv)

    if args.cmd == "box":
        pts = getattr(generators, args.object)()
        res = box_dimension(pts)
        out = {
            "object": args.object,
            "dimension": round(res["dimension"], 4),
            "r2": round(res["r2"], 6),
            "spread": round(res["spread"], 4),
            "scaling_ok": res["ok"],
            "scales_used": int(len(res["eps"])),
        }
        print(json.dumps(out, indent=2) if args.json else _fmt_box(out))
        return 0

    rng = np.random.default_rng(0)
    if args.kind == "white":
        x = rng.normal(size=args.n)
    elif args.kind == "pink":
        w = rng.normal(size=args.n)
        f = np.fft.rfft(w)
        k = np.arange(f.size)
        k[0] = 1
        f = f / np.sqrt(k)
        x = np.fft.irfft(f, n=args.n)
    else:
        t = np.linspace(0, 200, args.n)
        x = np.sin(t)

    out = {
        "series": args.kind,
        "higuchi": round(higuchi_fd(x), 4),
        "dfa_alpha": round(dfa_alpha(x), 4),
    }
    print(json.dumps(out, indent=2) if args.json else _fmt_series(out))
    return 0


def _fmt_box(o):
    verdict = "straight enough to trust" if o["scaling_ok"] else "curve bends, treat with care"
    return (
        f"{o['object']}\n"
        f"  dimension    {o['dimension']:.4f}\n"
        f"  fit R2       {o['r2']:.6f}  ({verdict})\n"
        f"  local spread {o['spread']:.4f}\n"
        f"  scales used  {o['scales_used']}"
    )


def _fmt_series(o):
    return (
        f"{o['series']}\n"
        f"  Higuchi  {o['higuchi']:.4f}\n"
        f"  DFA a    {o['dfa_alpha']:.4f}"
    )


if __name__ == "__main__":
    raise SystemExit(main())
