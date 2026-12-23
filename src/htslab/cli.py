"""Command-line interface for the screening analytics pipeline."""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np

from . import __version__
from .doseresponse import quality_flag
from .hits import HitCriteria
from .pipeline import (
    ScreenResult,
    cherry_pick_from_screen,
    load_dose_response,
    run_screen,
    write_report_json,
)
from .qc import QCThresholds
from .simulate import DoseResponseConfig, SimulationConfig, write_dataset
from .worklist import build_serial_dilution

DISCLAIMER = (
    "Research and educational use only. Synthetic data only. "
    "Not validated for clinical, laboratory-operational or regulatory use."
)


def _fmt(value: float, digits: int = 3) -> str:
    if value is None or (isinstance(value, float) and not np.isfinite(value)):
        return "n/a"
    return f"{value:.{digits}f}"


def _rule(char: str = "-", width: int = 78) -> str:
    return char * width


def render_report(screen: ScreenResult, dose_truth: dict[str, float] | None = None) -> str:
    lines: list[str] = []
    lines.append(_rule("="))
    lines.append("HTS LAB ROBOTICS INTERFACE - SCREENING ANALYSIS REPORT")
    lines.append(f"package version {__version__}")
    lines.append(DISCLAIMER)
    lines.append(_rule("="))

    lines.append("")
    lines.append("PLATE QUALITY CONTROL")
    header = (
        f"{'plate_id':<24}{'Z-prime':>9}{'SW':>8}{'S/B':>8}"
        f"{'CV+':>8}{'CV-':>8}{'gate':>8}"
    )
    lines.append(header)
    lines.append(_rule())
    for result in screen.plates:
        qc = result.qc
        lines.append(
            f"{qc.plate_id:<24}{_fmt(qc.z_prime):>9}{_fmt(qc.signal_window, 2):>8}"
            f"{_fmt(qc.signal_to_background, 2):>8}{_fmt(qc.cv_positive, 1):>8}"
            f"{_fmt(qc.cv_negative, 1):>8}{('PASS' if qc.passed else 'FAIL'):>8}"
        )
    for result in screen.plates:
        if result.qc.failures:
            lines.append(f"  {result.qc.plate_id} failed: {'; '.join(result.qc.failures)}")

    lines.append("")
    lines.append("POSITIONAL ARTEFACTS (median polish + edge test)")
    lines.append(
        f"{'plate_id':<24}{'row_eff':>10}{'col_eff':>10}"
        f"{'edge_p_raw':>13}{'edge_p_corr':>13}"
    )
    lines.append(_rule())
    for result in screen.plates:
        lines.append(
            f"{result.plate_id:<24}{_fmt(result.polish.max_abs_row_effect, 1):>10}"
            f"{_fmt(result.polish.max_abs_col_effect, 1):>10}"
            f"{_fmt(result.edge_before.p_value, 5):>13}"
            f"{_fmt(result.edge_after.p_value, 5):>13}"
        )

    lines.append("")
    lines.append("HIT CALLING (robust z-score on percent inhibition)")
    lines.append(f"{'plate_id':<24}{'n_samples':>11}{'n_hits':>8}{'hit_rate_%':>12}")
    lines.append(_rule())
    for result in screen.plates:
        n_samples = len(result.hits)
        rate = 100.0 * result.n_hits / n_samples if n_samples else float("nan")
        lines.append(
            f"{result.plate_id:<24}{n_samples:>11}{result.n_hits:>8}{_fmt(rate, 2):>12}"
        )

    if screen.concordance:
        lines.append("")
        lines.append("REPLICATE CONCORDANCE")
        lines.append(
            f"{'plate_series':<24}{'n_cmpd':>8}{'hits_r1':>9}{'hits_r2':>9}"
            f"{'both':>7}{'jaccard':>9}{'pearson':>9}"
        )
        lines.append(_rule())
        for base, conc in screen.concordance.items():
            lines.append(
                f"{base:<24}{conc.n_compounds:>8}{conc.n_hits_a:>9}{conc.n_hits_b:>9}"
                f"{conc.n_hits_both:>7}{_fmt(conc.jaccard):>9}{_fmt(conc.pearson_r):>9}"
            )
        for base, compounds in screen.confirmed.items():
            preview = ", ".join(compounds[:8])
            more = f" (+{len(compounds) - 8} more)" if len(compounds) > 8 else ""
            lines.append(f"  {base}: {len(compounds)} confirmed -> {preview}{more}")

    if screen.curves:
        lines.append("")
        lines.append("CONCENTRATION-RESPONSE (4-parameter Hill fit)")
        head = (
            f"{'compound_id':<16}{'IC50_uM':>10}{'95% CI':>22}"
            f"{'hill':>8}{'R2':>8}{'quality':>16}"
        )
        if dose_truth:
            head += f"{'true_IC50':>12}"
        lines.append(head)
        lines.append(_rule())
        for compound, fit in sorted(screen.curves.items()):
            ci = f"[{_fmt(fit.ec50_ci[0], 3)}, {_fmt(fit.ec50_ci[1], 3)}]"
            row = (
                f"{compound:<16}{_fmt(fit.ec50, 3):>10}{ci:>22}"
                f"{_fmt(fit.hill, 2):>8}{_fmt(fit.r_squared, 4):>8}"
                f"{quality_flag(fit):>16}"
            )
            if dose_truth:
                row += f"{_fmt(dose_truth.get(compound, float('nan')), 3):>12}"
            lines.append(row)

    lines.append("")
    lines.append(_rule("="))
    return "\n".join(lines)


def _cmd_simulate(args: argparse.Namespace) -> int:
    paths = write_dataset(
        args.out,
        screen_config=SimulationConfig(
            seed=args.seed, row_gradient=0.18, edge_shift=0.12
        ),
        drc_config=DoseResponseConfig(seed=args.seed + 1),
    )
    for key, path in paths.items():
        print(f"wrote {key}: {path}")
    return 0


def _cmd_analyse(args: argparse.Namespace) -> int:
    thresholds = QCThresholds(min_z_prime=args.min_z_prime)
    criteria = HitCriteria(z_threshold=args.z_threshold, direction=args.direction)
    screen = run_screen(
        args.readings,
        args.plate_map,
        dose_response_csv=args.dose_response,
        thresholds=thresholds,
        criteria=criteria,
        correct_positional=not args.no_positional_correction,
    )
    truth: dict[str, float] = {}
    if args.dose_response:
        for compound, data in load_dose_response(args.dose_response).items():
            values = data.get("true_ic50_um")
            if values is not None and values.size:
                truth[compound] = float(values[0])
    print(render_report(screen, truth or None))

    if args.out:
        out_dir = Path(args.out)
        report = write_report_json(screen, out_dir / "screen_report.json")
        worklist = cherry_pick_from_screen(screen)
        picklist = worklist.write_picklist_csv(out_dir / "cherry_pick.csv")
        protocol = worklist.write_json(out_dir / "cherry_pick_protocol.json")
        print(f"\nwrote {report}")
        print(f"wrote {picklist} ({len(worklist.transfers)} transfers)")
        print(f"wrote {protocol}")
    return 0


def _cmd_worklist(args: argparse.Namespace) -> int:
    worklist = build_serial_dilution(
        args.name,
        plate_format=args.plate_format,
        start_wells=tuple(args.start_wells),
        n_steps=args.steps,
        transfer_volume_ul=args.transfer_volume,
        diluent_volume_ul=args.diluent_volume,
    )
    out_dir = Path(args.out)
    picklist = worklist.write_picklist_csv(out_dir / f"{args.name}.csv")
    protocol = worklist.write_json(out_dir / f"{args.name}.json")
    summary = worklist.summary()
    print(f"worklist '{worklist.name}'")
    print(f"  transfers      : {summary['n_transfers']}")
    print(f"  total volume uL: {summary['total_volume_ul']:.1f}")
    print(f"  estimated tips : {summary['estimated_tips']}")
    print(f"  problems       : {summary['problems'] or 'none'}")
    print(f"wrote {picklist}")
    print(f"wrote {protocol}")
    return 0


def _cmd_demo(args: argparse.Namespace) -> int:
    data_dir = Path(args.data_dir)
    if not (data_dir / "plate_readings.csv").exists():
        write_dataset(
            data_dir,
            screen_config=SimulationConfig(row_gradient=0.18, edge_shift=0.12),
        )
    ns = argparse.Namespace(
        readings=data_dir / "plate_readings.csv",
        plate_map=data_dir / "plate_map.csv",
        dose_response=data_dir / "dose_response.csv",
        min_z_prime=0.5,
        z_threshold=3.0,
        direction="up",
        no_positional_correction=False,
        out=args.out,
    )
    return _cmd_analyse(ns)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="hts-lab",
        description=(
            "High-throughput screening analytics and vendor-neutral worklist "
            "generation. " + DISCLAIMER
        ),
    )
    parser.add_argument("--version", action="version", version=__version__)
    sub = parser.add_subparsers(dest="command", required=True)

    sim = sub.add_parser("simulate", help="regenerate the synthetic dataset")
    sim.add_argument("--out", default=os.environ.get("HTS_PLATE_DATA_DIR", "data"))
    sim.add_argument("--seed", type=int, default=20260101)
    sim.set_defaults(func=_cmd_simulate)

    ana = sub.add_parser("analyse", aliases=["analyze"], help="run the full pipeline")
    ana.add_argument("readings", help="plate readings CSV")
    ana.add_argument("--plate-map", default=None, help="plate map CSV")
    ana.add_argument("--dose-response", default=None, help="dose-response CSV")
    ana.add_argument("--min-z-prime", type=float, default=0.5)
    ana.add_argument("--z-threshold", type=float, default=3.0)
    ana.add_argument("--direction", choices=["up", "down", "both"], default="up")
    ana.add_argument("--no-positional-correction", action="store_true")
    ana.add_argument("--out", default=os.environ.get("HTS_OUTPUT_DIR", "out"))
    ana.set_defaults(func=_cmd_analyse)

    wl = sub.add_parser("worklist", help="generate a serial-dilution worklist")
    wl.add_argument("--name", default="serial-dilution")
    wl.add_argument("--plate-format", type=int, default=96)
    wl.add_argument("--start-wells", nargs="+", default=["A01", "A02", "A03"])
    wl.add_argument("--steps", type=int, default=8)
    wl.add_argument("--transfer-volume", type=float, default=20.0)
    wl.add_argument("--diluent-volume", type=float, default=180.0)
    wl.add_argument("--out", default=os.environ.get("HTS_OUTPUT_DIR", "out"))
    wl.set_defaults(func=_cmd_worklist)

    demo = sub.add_parser("demo", help="simulate if needed, then analyse")
    demo.add_argument("--data-dir", default=os.environ.get("HTS_PLATE_DATA_DIR", "data"))
    demo.add_argument("--out", default=os.environ.get("HTS_OUTPUT_DIR", "out"))
    demo.set_defaults(func=_cmd_demo)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
