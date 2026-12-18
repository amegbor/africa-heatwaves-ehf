#!/usr/bin/env python3
"""Read-only audit of saved Africa EHF manuscript inputs. Python 3; no packages."""
import argparse
import csv
import math
from pathlib import Path

DEFAULT = Path("/scratch/pma311/Heatwave_SSA/Analysis_Africa_v3")
EARLY = {1960: 2.3, 1963: 1.7, 1964: 4.6, 1965: 19.7, 1966: 19.7,
         1967: 2.4, 2010: 1.9, 2024: 3.8}


def table(path, columns):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        absent = set(columns) - set(reader.fieldnames or [])
        if absent:
            raise ValueError(f"{path}: missing columns {sorted(absent)}")
        rows = list(reader)
        if not rows:
            raise ValueError(f"{path}: no data rows")
        return rows


def number(row, key):
    value = float(row[key])
    if not math.isfinite(value):
        raise ValueError(f"{key} is not finite")
    return value


def early(root):
    p = root / "qc_artefact_scan/flagged_area_by_year.csv"
    rows = table(p, ("year", "flagged_area_pct"))
    values = {int(r["year"]): number(r, "flagged_area_pct") for r in rows}
    if len(rows) != 65 or set(values) != set(range(1960, 2025)):
        raise ValueError("Expected one row per year from 1960 through 2024")
    flagged = {y: round(v, 1) for y, v in values.items() if v > 1}
    print(f"Source: {p}")
    print("Years with >1% flagged:", flagged)
    print("Draft list:", "MATCH" if flagged == EARLY else "MISMATCH")
    year = max(range(1971, 2001), key=values.get)
    print(f"Maximum flagged area within baseline: {values[year]:.4f}% ({year})")
    print("No baseline year above 1%:", values[year] <= 1)
    print("This screen does not diagnose the cause or rule out other anomalies.")


def decomposition(root):
    folder = root / "exposure_decomposition"
    p = folder / "Table_exposure_decomposition.csv"
    keys = ("set", "group_type", "E0", "E1", "hazard", "population", "interaction")
    rows = table(p, keys)
    failures = []
    max_ratio = 0.0
    for r in rows:
        e0, e1, h, n, interaction = (number(r, k) for k in keys[2:])
        residual = (e1 - e0) - (h + n + interaction)
        ratio = abs(residual) / max(1, abs(e0))
        max_ratio = max(max_ratio, ratio)
        if ratio > 1e-6:
            failures.append((r["set"], r.get("group_name", r["group_type"]), ratio))
    print(f"Source: {p}")
    print(f"Identity: {'FAIL' if failures else 'PASS'}; {len(rows)} rows; "
          f"maximum |residual|/max(1, |E0|) = {max_ratio:.9g}")
    for f in failures:
        print("  Failed:", f)
    primary = [r for r in rows if r["set"] == "primary" and r["group_type"] == "Africa"]
    if len(primary) != 1:
        raise ValueError("Expected one primary Africa row")
    print("Primary windows:", primary[0].get("window0"), primary[0].get("window1"))
    print("Primary product:", primary[0].get("product"))
    print("Primary components (billion person-days):",
          {k: round(number(primary[0], k) / 1e9, 5) for k in keys[2:]})
    p = folder / "Decomposition_audit.csv"
    pairs = [(f"E{i}_window_means", f"E{i}_mean_annual_table") for i in (0, 1)]
    audit = [r for r in table(p, ["set"] + [k for pair in pairs for k in pair])
             if r["set"] == "primary"]
    if len(audit) != 1:
        raise ValueError("Expected one primary audit row")
    print(f"Source: {p}")
    gaps = []
    for i, (a, b) in enumerate(pairs):
        x, y = number(audit[0], a), number(audit[0], b)
        if y <= 0:
            raise ValueError("Mean annual person-days denominator must be positive")
        pct = 100 * abs(x - y) / y
        gaps.append(pct)
        if not math.isclose(x, number(primary[0], f"E{i}"), rel_tol=1e-9, abs_tol=1e-6):
            raise ValueError(f"Audit window {i} does not match primary decomposition table")
        print(f"Window {i}: window means={x:.8g}; annual mean={y:.8g}; absolute difference={pct:.6f}%")
    print("Less than 1% in both windows:", all(x < 1 for x in gaps))
    excluded = audit[0].get("excluded_cells")
    print("Excluded cells:", excluded if excluded is not None else "not recorded")
    print("Percentage denominator: mean annual person-days. Interpret the difference as")
    print("covariance alone only if the annual comparison uses the same spatial support.")


def evidence(path, limit=15):
    if not path.is_file():
        print(f"MISSING: {path}")
        return
    print(f"Source: {path}")
    with path.open(encoding="utf-8-sig", errors="replace") as stream:
        for i, line in enumerate(stream):
            if i == limit:
                print("[Preview only; consult full source.]")
                break
            print(line.rstrip())


def legend(root, fig):
    used = fig / "Urbanisation_legend_used.csv"
    config = root / "population_exposure/urbanisation_L1_legend.csv"
    evidence(used)
    evidence(config)
    print("Use the mapping in the legend actually used. If it is missing or disagrees with")
    print("the input legend, resolve against the original product legend before sign-off.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--analysis", type=Path, default=DEFAULT)
    ap.add_argument("--journal", default="nature_climate_change")
    a = ap.parse_args()
    root = a.analysis.resolve()
    if not root.is_dir():
        ap.error(f"Analysis folder missing: {root}")
    fig = root / "manuscript_figures" / a.journal
    print("Analysis folder:", root)
    for name, fn in [("EARLY-PERIOD SCREEN", lambda: early(root)),
                     ("DECOMPOSITION", lambda: decomposition(root)),
                     ("URBANISATION LEGEND", lambda: legend(root, fig))]:
        print(f"\n=== {name} ===")
        try:
            fn()
        except (OSError, ValueError, KeyError) as exc:
            print(f"NOT VERIFIED: {exc}")
    print("\n=== STATION AND EARLY-PERIOD EVIDENCE FOR MANUAL SIGN-OFF ===")
    v2 = root.parent / "Analysis_Africa_corrected_v2"
    for p in [root / "validation_ghcn/VALIDATION_SUMMARY.txt",
              root / "validation_ghcn/station_summary.csv",
              fig / "Table_S14_validation_stations.csv",
              fig / "FigS7_notes.txt",
              v2 / "manuscript_checks/early_period/EARLY_PERIOD_SUMMARY.txt",
              v2 / "manuscript_checks/early_period/C_trends_by_start_year.csv"]:
        evidence(p, 60 if p.suffix == ".txt" else 5)
    print("Check station counts, completeness denominator, interpolation, paired days,")
    print("paired station trends and early-period anomalies against the final script and full tables.")
    print("Missing evidence or a limited preview is not a pass. No analyses were rerun.")


if __name__ == "__main__":
    main()
