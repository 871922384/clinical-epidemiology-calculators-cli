"""Command line interface: ``clinical-epi``.

Subcommands
-----------
mantel-haenszel      stratified pooled OR / RR, CMH and Breslow-Day tests
age-standardize      direct ASR or indirect SMR
person-time          incidence density, IRR and IRD
paf                  Levin / Miettinen PAF and AF among the exposed
mcnemar              1:1 paired McNemar analysis
reproduction-number  Wallinga-Lipsitch growth-rate conversion
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from typing import Any, Sequence

from . import __version__
from .mantel_haenszel import mantel_haenszel
from .mcnemar import mcnemar
from .paf import attributable_fraction
from .person_time import person_time
from .reproduction import reproduction_number
from .report import markdown_report, r_snippet
from .standardize import direct_standardize, indirect_standardize

ENGINES = (
    "mantel-haenszel",
    "age-standardize",
    "person-time",
    "paf",
    "mcnemar",
    "reproduction-number",
)


def _sanitize(value: Any) -> Any:
    if isinstance(value, float):
        return None if math.isnan(value) or math.isinf(value) else value
    if isinstance(value, dict):
        return {key: _sanitize(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_sanitize(item) for item in value]
    return value


def _emit(payload: dict[str, Any], args: argparse.Namespace) -> None:
    payload["r_code"] = r_snippet(payload)
    if args.json:
        print(json.dumps(_sanitize(payload), indent=2, sort_keys=True, ensure_ascii=False))
    elif args.r_code:
        print(payload["r_code"])
    else:
        print(markdown_report(payload))


def _alpha(value: str) -> float:
    alpha = float(value)
    if not 0.0 < alpha < 1.0:
        raise argparse.ArgumentTypeError("alpha must be between 0 and 1")
    return alpha


def _table(text: str) -> list[int]:
    parts = [part.strip() for part in text.replace(";", ",").split(",") if part.strip()]
    if len(parts) != 4:
        raise argparse.ArgumentTypeError("a table needs four comma-separated counts: a,b,c,d")
    try:
        values = [int(part) for part in parts]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("table counts must be integers") from exc
    if any(value < 0 for value in values):
        raise argparse.ArgumentTypeError("table counts must be non-negative")
    return values


def _row(text: str) -> list[float]:
    parts = [part.strip() for part in text.split(",") if part.strip()]
    if len(parts) < 2:
        raise argparse.ArgumentTypeError("a row needs at least two comma-separated numbers")
    try:
        return [float(part) for part in parts]
    except ValueError as exc:
        raise argparse.ArgumentTypeError("row values must be numeric") from exc


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="clinical-epi",
        description="Zero-dependency clinical epidemiology calculators (teaching and research use).",
    )
    parser.add_argument("--version", action="version", version=f"clinical-epi {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    def add_output_options(target: argparse.ArgumentParser) -> None:
        target.add_argument("--json", action="store_true", help="print a structured JSON payload")
        target.add_argument("--markdown", action="store_true", help="print a Markdown report (default)")
        target.add_argument("--r-code", action="store_true", help="print a runnable R reproduction snippet")
        target.add_argument("--alpha", type=_alpha, default=0.05, help="two-sided alpha (default 0.05)")

    mh = sub.add_parser("mantel-haenszel", help="stratified pooled OR / RR with CMH and Breslow-Day")
    mh.add_argument("--table", dest="tables", type=_table, action="append", required=True, metavar="A,B,C,D")
    mh.add_argument("--no-correct", action="store_true", help="drop the CMH continuity correction")
    add_output_options(mh)

    std = sub.add_parser("age-standardize", help="direct ASR or indirect SMR")
    std.add_argument("--mode", choices=["direct", "indirect"], default="direct")
    std.add_argument(
        "--row",
        dest="rows",
        type=_row,
        action="append",
        required=True,
        metavar="CASES,POP,WEIGHT_OR_REFERENCE",
        help="direct: cases,population,weight ; indirect: cases,population,reference_rate",
    )
    add_output_options(std)

    pt = sub.add_parser("person-time", help="incidence density, IRR and IRD")
    pt.add_argument("--events1", type=int, required=True)
    pt.add_argument("--time1", type=float, required=True)
    pt.add_argument("--events2", type=int, required=True)
    pt.add_argument("--time2", type=float, required=True)
    add_output_options(pt)

    paf = sub.add_parser("paf", help="Levin / Miettinen population attributable fraction")
    paf.add_argument("--a", type=int, required=True, help="exposed cases")
    paf.add_argument("--b", type=int, required=True, help="exposed non-cases")
    paf.add_argument("--c", type=int, required=True, help="unexposed cases")
    paf.add_argument("--d", type=int, required=True, help="unexposed non-cases")
    add_output_options(paf)

    mc = sub.add_parser("mcnemar", help="1:1 paired McNemar analysis")
    mc.add_argument("--b", type=int, required=True, help="discordant count b")
    mc.add_argument("--c", type=int, required=True, help="discordant count c")
    add_output_options(mc)

    rn = sub.add_parser("reproduction-number", help="Wallinga-Lipsitch growth-rate conversion")
    group = rn.add_mutually_exclusive_group(required=True)
    group.add_argument("--r", type=float, help="exponential growth rate per unit time")
    group.add_argument("--r0", type=float, help="basic reproduction number")
    rn.add_argument("--mean-interval", type=float, required=True, help="mean generation interval")
    rn.add_argument("--sd-interval", type=float, default=0.0, help="generation interval SD")
    rn.add_argument(
        "--method",
        choices=["gamma", "exponential", "fixed-generation"],
        default="gamma",
    )
    rn.add_argument("--r-ci-lower", type=float, default=None)
    rn.add_argument("--r-ci-upper", type=float, default=None)
    add_output_options(rn)

    engines = sub.add_parser("engines", help="list available engines")
    engines.add_argument("--json", action="store_true")

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        if args.command == "engines":
            if args.json:
                print(json.dumps({"engines": list(ENGINES), "version": __version__}, indent=2))
            else:
                for name in ENGINES:
                    print(name)
            return 0

        if args.command == "mantel-haenszel":
            payload = mantel_haenszel(args.tables, alpha=args.alpha, correct=not args.no_correct)
            _emit(payload, args)
        elif args.command == "age-standardize":
            if args.mode == "direct":
                rows = [
                    {"cases": row[0], "population": row[1], "weight": row[2]}
                    for row in args.rows
                    if len(row) >= 3
                ]
                if len(rows) != len(args.rows):
                    raise ValueError("direct mode rows need cases,population,weight")
                payload = direct_standardize(rows, alpha=args.alpha)
            else:
                rows = [
                    {"cases": row[0], "population": row[1], "reference_rate": row[2]}
                    for row in args.rows
                    if len(row) >= 3
                ]
                if len(rows) != len(args.rows):
                    raise ValueError("indirect mode rows need cases,population,reference_rate")
                payload = indirect_standardize(rows, alpha=args.alpha)
            _emit(payload, args)
        elif args.command == "person-time":
            payload = person_time(args.events1, args.time1, args.events2, args.time2, alpha=args.alpha)
            _emit(payload, args)
        elif args.command == "paf":
            payload = attributable_fraction(args.a, args.b, args.c, args.d, alpha=args.alpha)
            _emit(payload, args)
        elif args.command == "mcnemar":
            payload = mcnemar(args.b, args.c, alpha=args.alpha)
            _emit(payload, args)
        elif args.command == "reproduction-number":
            payload = reproduction_number(
                mean_interval=args.mean_interval,
                sd_interval=args.sd_interval,
                r=args.r,
                r0=args.r0,
                method=args.method,
                r_ci_lower=args.r_ci_lower,
                r_ci_upper=args.r_ci_upper,
            )
            _emit(payload, args)
        else:  # pragma: no cover - argparse enforces the choices
            parser.error("unknown command")
    except ValueError as exc:
        print(f"clinical-epi: error: {exc}", file=sys.stderr)
        return 2

    return 0
