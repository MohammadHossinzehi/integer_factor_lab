"""Command line interface: python -m factorlab N [N ...]"""

import argparse
import ast
import json
import operator
import sys
import time

from .factor import METHODS, factor_with_trace
from .primality import is_prime


_OPS = {
    ast.Add: operator.add,
    ast.Sub: operator.sub,
    ast.Mult: operator.mul,
    ast.Pow: operator.pow,
    ast.FloorDiv: operator.floordiv,
}


def _eval_node(node):
    if isinstance(node, ast.Constant) and isinstance(node.value, int):
        return node.value
    if isinstance(node, ast.BinOp) and type(node.op) in _OPS:
        return _OPS[type(node.op)](_eval_node(node.left), _eval_node(node.right))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_eval_node(node.operand)
    raise ValueError("unsupported expression")


def _parse_int(text):
    """Parse an integer or a small arithmetic expression such as 2**64+1.

    Only integer literals and + - * // ** are accepted; nothing is eval'd.
    """
    cleaned = text.replace("_", "").replace(",", "").replace("^", "**")
    try:
        return _eval_node(ast.parse(cleaned, mode="eval").body)
    except (SyntaxError, ValueError) as exc:
        raise argparse.ArgumentTypeError(f"not an integer: {text!r}") from exc


def _format(factors):
    parts = []
    for p, e in sorted(factors.items()):
        parts.append(f"{p}^{e}" if e > 1 else str(p))
    return " * ".join(parts) if parts else "1"


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="factorlab",
        description="Factor integers with rho, p minus 1, ECM and MPQS.",
    )
    ap.add_argument("numbers", nargs="+", type=_parse_int,
                    help="integers or arithmetic like 2**64+1")
    ap.add_argument("--method", choices=["auto", *METHODS], default="auto",
                    help="force a single splitting method (default: auto)")
    ap.add_argument("--trace", action="store_true",
                    help="show which method produced every split")
    ap.add_argument("--json", action="store_true", help="machine readable output")
    ap.add_argument("--isprime", action="store_true",
                    help="only run the primality test")
    args = ap.parse_args(argv)

    out = []
    for n in args.numbers:
        if args.isprime:
            res = is_prime(n)
            out.append({"n": str(n), "prime": res})
            if not args.json:
                print(f"{n}: {'prime' if res else 'composite'}")
            continue
        t0 = time.perf_counter()
        factors, trace = factor_with_trace(n, args.method)
        dt = time.perf_counter() - t0
        out.append({
            "n": str(n),
            "factors": {str(p): e for p, e in sorted(factors.items())},
            "seconds": round(dt, 4),
            "trace": [{"n": str(s.n), "factor": str(s.factor), "method": s.method}
                      for s in trace],
        })
        if not args.json:
            print(f"{n} = {_format(factors)}    ({dt:.3f}s)")
            if args.trace:
                for s in trace:
                    print(f"    {s.method:>13}: {s.n} -> {s.factor} * {s.n // s.factor}")
    if args.json:
        json.dump(out, sys.stdout, indent=2)
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
