"""Run the whole record in parallel blocks, and merge the result.

Releases in year Y need velocities for Y through Y+3 and nothing else, so each
year is an independent job. Running them as separate processes keeps every
fieldset small -- one four-year window rather than the whole record -- and uses
the cores that a single sequential run leaves idle.

Separate processes rather than threads or a pool: parcels compiles a kernel per
ParticleSet and writes C to a scratch directory, and independent interpreters
cannot collide over it.

    python run_record.py --start 1993 --end 2014 --depth 47.374 --jobs 4

Memory is the limit on --jobs, not cores. Each worker holds four years of daily
velocities: roughly 1.5 GB at the current box, so four workers is about 6 GB.
"""
import argparse
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from fetch import DEFAULT_DEPTH, velocity_file
from track import STATUS, TRACK_DAYS, to_monthly, write_index

HERE = Path(__file__).parent
OUT = HERE / "output"

# A release in year Y is tracked TRACK_DAYS past the last release in December,
# so the fields have to reach into Y+3.
YEARS_AHEAD = TRACK_DAYS // 365 + 1


def block_years(year: int) -> list[int]:
    return list(range(year, year + YEARS_AHEAD))


def missing_files(years: range, depth: float) -> list[str]:
    needed = sorted({y for year in years for y in block_years(year)})
    return [velocity_file(y, depth).name
            for y in needed if not velocity_file(y, depth).exists()]


def unusable_files(years: range, depth: float) -> list[str]:
    """Files that exist but will not open, or hold the wrong year.

    Checked up front because the alternative is finding out inside a worker
    after several blocks have already spent minutes advecting.
    """
    import xarray as xr

    needed = sorted({y for year in years for y in block_years(year)})
    bad = []
    for y in needed:
        path = velocity_file(y, depth)
        if not path.exists():
            continue
        try:
            with xr.open_dataset(path) as ds:
                got = pd.to_datetime(ds["time"].values[[0, -1]]).year.tolist()
                if got[0] != y or got[1] != y:
                    bad.append(f"{path.name} (holds {got[0]}-{got[1]})")
        except Exception as err:
            bad.append(f"{path.name} ({type(err).__name__})")
    return bad


def run_block(year: int, depth: float, particles: int, every: int) -> tuple:
    """One year of releases, as its own process."""
    cmd = [sys.executable, str(HERE / "track.py"),
           "--start", f"{year}-01-01", "--end", f"{year}-12-31",
           "--particles", str(particles), "--every-days", str(every),
           "--depth", str(depth)]
    done = subprocess.run(cmd, cwd=str(HERE), capture_output=True, text=True)
    return year, done.returncode, done.stderr[-1500:] if done.returncode else ""


def block_output(year: int, depth: float, outdir: Path = OUT) -> list[Path]:
    """The per-release CSV that track.py wrote for one block of releases.

    track.py names it lcr_releases_<first YYYYMM>_<last YYYYMM>_<depth>m.csv;
    a block of year Y starts and ends in Y.
    """
    return sorted(outdir.glob(
        f"lcr_releases_{year}[0-9][0-9]_{year}[0-9][0-9]_{depth:g}m.csv"))


def finish(years: range, params: dict, outdir: Path = OUT) -> Path:
    """Merge the blocks for `years` only, and write the record and its metadata.

    Merging every lcr_releases_* file in the directory would also take in blocks
    left by earlier runs, at other settings or outside the requested span, with
    nothing in the output to show it.
    """
    depth = params.get("depth", DEFAULT_DEPTH)
    parts, missing = [], []
    for y in years:
        found = block_output(y, depth, outdir)
        if len(found) != 1:
            missing.append(y)
        parts.extend(found)
    if missing:
        raise SystemExit(
            f"expected one per-release file per year; none or several for "
            f"{missing} in {outdir}")

    per_release = pd.concat([pd.read_csv(f) for f in parts], ignore_index=True)
    per_release = per_release.drop_duplicates(["DATE"]).sort_values("DATE")
    monthly = to_monthly(per_release)

    needed = sorted({v for y in years for v in block_years(y)})
    record = dict(params) | dict(
        blocks=[f.name for f in parts],
        velocity_files=[velocity_file(v, depth).name for v in needed])
    csv = outdir / f"lcr_extended_{depth:g}m.csv"
    meta = write_index(monthly, csv, record)
    print(f"\nwrote {csv}  ({len(monthly)} months from {len(per_release)} releases)")
    print(f"      {meta.name}  (parameters and versions); status: {STATUS}")
    return csv


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--start", type=int, required=True, help="first release year")
    p.add_argument("--end", type=int, required=True, help="last release year")
    p.add_argument("--depth", type=float, default=DEFAULT_DEPTH,
                   help="GLORYS level; default 47.374, see STATUS.md")
    p.add_argument("--particles", type=int, default=100)
    p.add_argument("--every-days", type=int, default=7)
    p.add_argument("--jobs", type=int, default=4,
                   help="concurrent blocks; limited by memory, not cores")
    return p


def main() -> None:
    args = parser().parse_args()

    years = range(args.start, args.end + 1)
    gaps = missing_files(years, args.depth)
    if gaps:
        raise SystemExit(
            f"missing {len(gaps)} velocity files, first few: {gaps[:4]}.\n"
            f"Releases through {args.end} need fields to {args.end + YEARS_AHEAD - 1}. "
            f"Run fetch.py --depth {args.depth:g}")

    print("checking velocity files ...", flush=True)
    bad = unusable_files(years, args.depth)
    if bad:
        raise SystemExit(
            f"{len(bad)} velocity file(s) will not open or hold the wrong year:\n  "
            + "\n  ".join(bad)
            + f"\nDelete them and rerun fetch.py --depth {args.depth:g}")

    print(f"{len(list(years))} release years, {args.jobs} at a time")
    failed = []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(run_block, y, args.depth, args.particles,
                               args.every_days): y for y in years}
        for future in as_completed(futures):
            year, code, err = future.result()
            if code:
                failed.append(year)
                print(f"  {year}: FAILED\n{err}", file=sys.stderr)
            else:
                print(f"  {year}: done", flush=True)

    if failed:
        raise SystemExit(f"failed years: {sorted(failed)}. Rerun to redo them.")

    finish(years, vars(args))
    print(f"next: python validate.py --depth {args.depth:g}")


if __name__ == "__main__":
    main()
