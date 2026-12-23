"""run_analysis_workflow.py

Convenient entry point to execute the full data analysis pipeline for the NIST EPA Legionella project.

The pipeline runs each script in dependency order (see STEPS below). If any step fails, the
workflow stops and returns that step's exit code; rerun with --start-at <step> to resume.

Each script's full stdout+stderr output is saved to its own log file under
{data_root}/output/logs/<script_name>.log (overwritten on each run).
On failure, the last 30 lines of the log are printed to the terminal.

Every step runs with the Python interpreter that launched this script, so start it from
the activated project environment:

    conda activate epa_mh
    python run_analysis_workflow.py
    python run_analysis_workflow.py --start-at particle_decay_analysis
    python run_analysis_workflow.py --list
    python run_analysis_workflow.py --clean          # wipe output/ first, then rebuild

Update log:
    2026-12-16  Steps run with sys.executable instead of "conda activate epa_mh && python",
        which needed conda initialized for cmd.exe. Added the fleet (moduair_*),
        inhaled dose, HOBO, CO2 source figure, event-range boxplot, and config export
        steps (the fleet export runs twice: per sensor, then --c-room), so a full run
        reproduces every report figure and output. Removed
        --entry-stop (ignored by the default bed_bath CO2 zone). rh_temp_other_analysis
        runs with --replot so existing figures are redrawn. Added --start-at and --list.
    2026-12-23  Added --clean (wipe output/, keeping the dated *_pre_zone and
        *_pre_fit snapshots) and the bin_size_significance step.
    2026-12-23  co2_lambda_source_figure runs with --png so report Fig. 13 is written,
        and particle_parameter_timeseries_figures was added for report Fig. 14 and
        Fig. 15. The C_zone aerosol zone (report Equation 1) is the default for
        moduair_cave_ratio, particle_decay_analysis and
        particle_inhalation_dose_analysis, so no zone flags are passed here.
"""

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

# Number of log tail lines to print to terminal on failure
ERROR_TAIL_LINES = 30

EXPECTED_ENV = "epa_mh"

# (script, extra arguments). Order is the dependency order:
#   - processing scripts build the cleaned QuantAQ, CO2 log, and shower log inputs
#   - event_registry builds event_log.csv and runs the CO2 analysis internally to apply
#     the lambda R2 exclusion; co2_decay_analysis then reruns it with the event figures
#   - moduair_* read event_log.csv and the fleet chunk files
#   - rh_temp_other_analysis writes rh_temp_wind_summary.xlsx (Bedroom_Conditions), which
#     the particle figure and inhaled dose boxplot scripts read
#   - particle_decay_analysis writes particle_analysis_summary.xlsx, read by every
#     particle figure script, by particle_parameter_timeseries_figures (report
#     Fig. 14 and Fig. 15), and by the inhaled dose boxplots
# download_quantaq_data.py is not run here: the experimental campaign ended 2026-07-16
# and no further QuantAQ data will be collected. Run it manually if the local QuantAQ
# cache ever needs to be rebuilt.
STEPS: list[tuple[str, list[str]]] = [
    ("scripts/process_quantaq_data.py", []),
    ("scripts/process_co2_log.py", []),
    ("scripts/process_shower_log.py", []),
    ("scripts/event_registry.py", ["--force"]),
    ("scripts/co2_decay_analysis.py", []),
    ("scripts/co2_lambda_source_figure.py", ["--png"]),
    ("scripts/moduair_correction_factor.py", []),
    ("scripts/moduair_cave_ratio.py", []),
    ("scripts/moduair_bin2_timeseries.py", []),
    ("scripts/moduair_event_peak_times.py", []),
    ("scripts/rh_temp_other_analysis.py", ["--replot"]),
    ("scripts/hobo_onset_decay_figures.py", []),
    ("scripts/particle_decay_analysis.py", []),
    ("scripts/particle_emission_variant_figures.py", []),
    ("scripts/particle_parameter_timeseries_figures.py", []),
    ("scripts/boxplot_event_ranges.py", []),
    ("scripts/particle_inhalation_dose_analysis.py", []),
    ("scripts/particle_inhalation_dose_boxplots.py", []),
    ("scripts/bin_size_significance.py", []),
    ("scripts/export_config_timeseries.py", []),
    ("scripts/export_config_timeseries_fleet.py", []),
    ("scripts/export_config_timeseries_fleet.py", ["--c-room"]),
]


def _step_names() -> list[str]:
    """Return a unique name per step; a repeated script gets its first flag as a suffix."""
    names: list[str] = []
    for script, extra in STEPS:
        name = Path(script).stem
        if name in names and extra:
            name = f"{name}_{extra[0].lstrip('-').replace('-', '_')}"
        names.append(name)
    return names


#: Files kept by --clean: dated snapshots taken before a reprocessing run.
CLEAN_KEEP_PATTERNS = ("*_pre_zone.*", "*_pre_fit.*")


def clean_output(output_dir: Path, keep_patterns=CLEAN_KEEP_PATTERNS) -> int:
    """Delete the contents of the output directory, keeping dated snapshots.

    Parameters
    ----------
    output_dir : Path
        The output directory, normally data_root/output.
    keep_patterns : sequence of str
        Glob patterns, matched against each file name; a match is kept.

    Returns
    -------
    int
        Number of files deleted.
    """
    import fnmatch
    import shutil

    if not output_dir.exists():
        print(f"Nothing to clean: {output_dir} does not exist")
        return 0
    kept, removed = 0, 0
    for path in sorted(output_dir.rglob("*"), key=lambda p: len(p.parts), reverse=True):
        if path.is_dir():
            if not any(path.iterdir()):
                path.rmdir()
            continue
        if any(fnmatch.fnmatch(path.name, pattern) for pattern in keep_patterns):
            kept += 1
            continue
        path.unlink()
        removed += 1
    print(f"Cleaned {output_dir}: {removed} file(s) deleted, {kept} snapshot(s) kept")
    return removed


def _get_log_dir() -> Path:
    """Return the log directory, creating it if needed."""
    # Import here so the module can still be imported without src on the path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from src.data_paths import get_data_root

    log_dir = get_data_root() / "output" / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    return log_dir


def _print_log_tail(log_path: Path, n: int = ERROR_TAIL_LINES) -> None:
    """Print the last *n* lines of a log file to the terminal."""
    try:
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
        tail = lines[-n:] if len(lines) > n else lines
        print(f"\n--- Last {len(tail)} lines of {log_path.name} ---")
        for line in tail:
            print(line)
        print(f"--- End of {log_path.name} ---\n")
    except OSError:
        print(f"(Could not read log file: {log_path})")


def run_command(
    command: list[str], log_dir: Path, cwd: Path | None = None, step_name: str | None = None
) -> float:
    """Run a command, saving all output to a log file.

    The terminal shows only the "Running …" and "Finished in … seconds" lines.
    On failure the last lines of the log are printed so the error is visible.

    Parameters
    ----------
    command: list[str]
        The command and its arguments.
    log_dir: Path
        Directory where per-script log files are written.
    cwd: Path | None, optional
        Working directory for the command. Defaults to the repository root.
    step_name: str | None, optional
        Log file and --start-at name; defaults to the script's file stem.
    """
    script_arg = next((a for a in command if a.endswith(".py")), command[-1])
    script_name = step_name or Path(script_arg).stem
    log_path = log_dir / f"{script_name}.log"

    print(f"Running {script_name} ...")

    start = time.time()
    with log_path.open("w", encoding="utf-8") as log_fh:
        try:
            subprocess.run(
                command,
                cwd=str(cwd) if cwd is not None else None,
                check=True,
                stdout=log_fh,
                stderr=subprocess.STDOUT,
            )
        except subprocess.CalledProcessError as e:
            elapsed = time.time() - start
            print(
                f"Error: {script_name} failed with exit code {e.returncode} "
                f"after {elapsed:.2f} seconds"
            )
            print(f"Full log: {log_path}")
            print(f"Resume with: python run_analysis_workflow.py --start-at {script_name}")
            _print_log_tail(log_path)
            sys.exit(e.returncode)

    elapsed = time.time() - start
    print(f"Finished in {elapsed:.2f} seconds  (log: {log_path.name})")
    return elapsed


def main() -> None:
    names = _step_names()
    parser = argparse.ArgumentParser(description="Run the full EPA Legionella analysis pipeline.")
    parser.add_argument(
        "--start-at",
        choices=names,
        default=None,
        help="Skip the steps before this one (resume after a failure)",
    )
    parser.add_argument("--list", action="store_true", help="Print the steps and exit")
    parser.add_argument(
        "--clean",
        action="store_true",
        help=(
            "Delete the contents of data_root/output before running, keeping "
            "the dated *_pre_zone and *_pre_fit snapshots, so the run rebuilds "
            "every file from the raw data"
        ),
    )
    parser.add_argument(
        "--yes",
        action="store_true",
        help="Skip the confirmation prompt for --clean",
    )
    args = parser.parse_args()

    if args.list:
        for i, (name, (script, extra)) in enumerate(zip(names, STEPS), start=1):
            print(f"{i:2d}. {name:36s} {script} {' '.join(extra)}".rstrip())
        return

    env = os.getenv("CONDA_DEFAULT_ENV")
    print(f"Python: {sys.executable}")
    if env != EXPECTED_ENV:
        print(f"Warning: active conda environment is {env!r}, expected {EXPECTED_ENV!r}")

    repo_root = Path(__file__).resolve().parent

    if args.clean:
        if args.start_at:
            parser.error("--clean rebuilds everything, so it cannot be combined with --start-at")
        sys.path.insert(0, str(repo_root))
        from src.data_paths import get_data_root

        output_dir = get_data_root() / "output"
        if not args.yes:
            answer = input(f"Delete the contents of {output_dir}? [y/N] ").strip().lower()
            if answer not in ("y", "yes"):
                print("Cancelled.")
                return
        clean_output(output_dir)

    log_dir = _get_log_dir()
    first = names.index(args.start_at) if args.start_at else 0

    total = 0.0
    for name, (script, extra) in list(zip(names, STEPS))[first:]:
        total += run_command(
            [sys.executable, script, *extra], log_dir=log_dir, cwd=repo_root, step_name=name
        )

    print(f"All analysis steps completed successfully ({total / 60:.1f} min).")


if __name__ == "__main__":
    main()
