"""Tests for the velocity cache and the default level.

A cached file is reused by name alone, so the name has to carry everything that
determines what is in the file. If it does not, changing the box leaves the old
fields on disk under the expected name, and every later run advects through a
domain that is not the configured one without any message.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import fetch


WIDE = dict(lon=(-70.0, -30.0), lat=(36.0, 58.0))
NARROW = dict(lon=(-70.0, -45.0), lat=(36.0, 58.0))


class TestVelocityFile:
    def test_a_box_change_changes_the_name(self):
        assert (fetch.velocity_file(1995, 47.374, WIDE)
                != fetch.velocity_file(1995, 47.374, NARROW))

    def test_a_depth_change_changes_the_name(self):
        assert (fetch.velocity_file(1995, 47.374, WIDE)
                != fetch.velocity_file(1995, 55.764, WIDE))

    def test_the_same_request_gives_the_same_name(self):
        """Otherwise nothing would ever be reused."""
        same = dict(lat=(36.0, 58.0), lon=(-70.0, -30.0))  # key order differs
        assert (fetch.velocity_file(1995, 47.374, WIDE)
                == fetch.velocity_file(1995, 47.374, same))

    def test_default_box_is_the_configured_one(self):
        assert (fetch.velocity_file(1995, 47.374)
                == fetch.velocity_file(1995, 47.374, fetch.BOX))


class TestFetchYear:
    @pytest.fixture
    def fake_download(self, tmp_path, monkeypatch):
        """Stand in for copernicusmarine: record the call, write a file."""
        calls = []

        def run(cmd, **kwargs):
            calls.append(cmd)
            out = (Path(cmd[cmd.index("-o") + 1])
                   / cmd[cmd.index("--output-filename") + 1])
            out.write_bytes(b"nc")

            class Done:
                returncode, stderr = 0, ""
            return Done()

        monkeypatch.setattr(fetch, "DATA", tmp_path)
        monkeypatch.setattr(fetch.subprocess, "run", run)
        return calls

    def test_a_file_fetched_for_another_box_is_not_reused(self, fake_download):
        fetch.fetch_year(1995, 47.374, box=NARROW)
        fetch.fetch_year(1995, 47.374, box=WIDE)
        assert len(fake_download) == 2
        assert str(WIDE["lon"][1]) in fake_download[1]

    def test_a_file_under_the_old_unkeyed_name_is_not_reused(self, fake_download,
                                                             tmp_path):
        """Files written before the box was part of the name hold an unknown box."""
        (tmp_path / "glorys_1995_47.374m.nc").write_bytes(b"old")
        fetch.fetch_year(1995, 47.374)
        assert len(fake_download) == 1

    def test_the_same_request_is_reused(self, fake_download):
        fetch.fetch_year(1995, 47.374)
        fetch.fetch_year(1995, 47.374)
        assert len(fake_download) == 1


class TestDefaultDepth:
    """The surface level fails silently: Ekman drift leaves about 1% reaching
    the Scotian box (STATUS.md). No entry point may default to it."""

    def test_default_is_the_working_level(self):
        assert fetch.DEFAULT_DEPTH == 47.374
        assert fetch.DEFAULT_DEPTH != fetch.SURFACE

    @pytest.mark.parametrize("module, argv", [
        ("fetch", ["--start", "1995-01-01", "--end", "1995-12-31"]),
        ("track", ["--start", "1995-01-01", "--end", "1995-12-31"]),
        ("run_record", ["--start", "1995", "--end", "1995"]),
        ("validate", []),
        ("diagnose", []),
        ("sweep_boxes", []),
        ("reliability", []),
    ])
    def test_no_entry_point_defaults_to_the_surface(self, module, argv):
        mod = __import__(module)
        assert mod.parser().parse_args(argv).depth == fetch.DEFAULT_DEPTH
