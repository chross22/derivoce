"""Fetch daily GLORYS velocities on one level for the LCR reproduction.

One file per year, because the full record is ~4 GB and a single request that
size is fragile. Already-fetched years are skipped, so this is resumable. A
file is reused only if it was fetched with the same request: the box, level,
dataset and variables are part of its name (see velocity_file).
"""
import argparse
import hashlib
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

DATASET = "cmems_mod_glo_phy_my_0.083deg_P1D-m"

# Spans the release line on the Labrador Shelf and the Scotian Shelf, with room
# for particles to wander. Trimming this is the easiest way to lose trajectories.
#
# The eastern edge was at 45W and that was too close. Particles crossing it did
# so at a median of 130 days, while arrivals on the Scotian Shelf take 410, and
# 72% of those losses left at or below 48N -- slope water that could still have
# turned southwest, not North Atlantic Current export. Losing them truncated the
# Scotian term while leaving the Labrador term complete, which biases the
# difference rather than just thinning it.
BOX = dict(lon=(-70.0, -30.0), lat=(36.0, 58.0))

DATA = Path(__file__).parent / "data"

# GLORYS levels are fixed and unevenly spaced, and a window falling between two
# of them returns nothing. Ask for a narrow band around the level itself rather
# than a round number: 0.494 is the surface, 92.326 is the one nearest 100 m.
SURFACE = 0.494
DEPTH_TOLERANCE = 0.02

# The level every entry point defaults to. The surface fails silently: Ekman
# drift carries particles offshore and about 1% reach the Scotian box, a series
# of near-zero counts that looks like a real absence of transport. Below about
# 65 m the shelf is masked as land. 47.374 m is the level between the two; see
# STATUS.md, "Use 47.374 m".
DEFAULT_DEPTH = 47.374

VARIABLES = ("uo", "vo")


def request_spec(depth: float, box: dict = BOX) -> dict:
    """Everything that determines what a fetched file contains, except the year."""
    return dict(
        dataset=DATASET,
        variables=list(VARIABLES),
        lon=[float(v) for v in box["lon"]],
        lat=[float(v) for v in box["lat"]],
        min_depth=round(depth * (1 - DEPTH_TOLERANCE), 6),
        max_depth=round(depth * (1 + DEPTH_TOLERANCE), 6),
    )


def request_key(depth: float, box: dict = BOX) -> str:
    """Short digest of request_spec, stable across dict key order."""
    spec = json.dumps(request_spec(depth, box), sort_keys=True)
    return hashlib.sha1(spec.encode()).hexdigest()[:8]


def velocity_file(year: int, depth: float, box: dict = BOX) -> Path:
    """The cached file for one year of one request.

    The name carries the year, the level and a digest of the full request, so a
    change to the box, dataset or variables names a different file and forces a
    fetch. Before this, the name carried only year and depth, and a file fetched
    for an earlier box was reused silently. Files under that older name
    (glorys_YYYY_<depth>m.nc) are ignored, because their box is unknown.
    """
    return DATA / f"glorys_{year}_{depth:g}m_{request_key(depth, box)}.nc"


def fetch_year(year: int, depth: float, overwrite: bool = False,
               box: dict = BOX) -> Path:
    DATA.mkdir(exist_ok=True)
    out = velocity_file(year, depth, box)
    if out.exists() and out.stat().st_size > 0 and not overwrite:
        print(f"  {year}: already have it, skipping")
        return out

    # Download to a scratch name and rename only on success. Without this a
    # partial file sits under the final name, and every later run treats it as
    # complete -- including a concurrent one, which opens it mid-write and dies
    # on an HDF error. The rename is atomic within a directory.
    part = out.with_name(out.name + ".part")
    part.unlink(missing_ok=True)

    cmd = [
        "copernicusmarine", "subset",
        "--dataset-id", DATASET,
        *[arg for v in VARIABLES for arg in ("--variable", v)],
        "--minimum-longitude", str(box["lon"][0]),
        "--maximum-longitude", str(box["lon"][1]),
        "--minimum-latitude", str(box["lat"][0]),
        "--maximum-latitude", str(box["lat"][1]),
        "--minimum-depth", str(depth * (1 - DEPTH_TOLERANCE)),
        "--maximum-depth", str(depth * (1 + DEPTH_TOLERANCE)),
        "--start-datetime", f"{year}-01-01",
        "--end-datetime", f"{year}-12-31",
        "-o", str(DATA), "--output-filename", part.name, "--overwrite",
    ]
    print(f"  {year}: fetching ...", flush=True)
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        part.unlink(missing_ok=True)
        print(result.stderr[-2000:], file=sys.stderr)
        raise SystemExit(f"fetch failed for {year}")

    if not part.exists() or part.stat().st_size == 0:
        raise SystemExit(f"fetch for {year} reported success but wrote nothing")
    part.replace(out)
    print(f"  {year}: {out.stat().st_size / 1e6:.0f} MB")
    return out


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--start", required=True, help="YYYY-MM-DD")
    p.add_argument("--end", required=True, help="YYYY-MM-DD")
    p.add_argument("--depth", type=float, default=DEFAULT_DEPTH,
                   help="metres; must be a GLORYS level. Default 47.374; 0.494 "
                        "is the surface, 92.326 is the level nearest 100 m")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--jobs", type=int, default=4,
                   help="years to fetch at once; each is a separate request")
    return p


def main() -> None:
    args = parser().parse_args()

    years = list(range(int(args.start[:4]), int(args.end[:4]) + 1))
    print(f"fetching {len(years)} year(s) at {args.depth} m, {args.jobs} at a time")

    # The years are independent requests, so they overlap. Failures are collected
    # rather than raised, so one bad year does not discard the others' downloads.
    failed = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = {pool.submit(fetch_year, y, args.depth, args.overwrite): y
                   for y in years}
        for future in as_completed(futures):
            year = futures[future]
            try:
                future.result()
            except SystemExit as err:
                failed.append(year)
                print(f"  {year}: FAILED ({err})", file=sys.stderr)

    if failed:
        raise SystemExit(f"failed years: {sorted(failed)}. Rerun to resume.")
    print("done")


if __name__ == "__main__":
    main()
