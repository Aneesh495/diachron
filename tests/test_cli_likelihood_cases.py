"""The G02 likelihood gate must check at least one case before it can pass."""

import json
import subprocess
import sys

import pytest


def run_cli(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, "-m", "diachron.cli.main", "likelihood-check", *args],
        capture_output=True,
        text=True,
    )


@pytest.mark.parametrize("cases", ["0", "-1"])
def test_nonpositive_case_counts_are_rejected(cases: str) -> None:
    result = run_cli("--cases", cases)
    assert result.returncode == 2
    assert "--cases must be a positive integer" in result.stderr
    assert result.stdout == ""


def test_positive_case_count_still_runs_the_gate() -> None:
    result = run_cli("--cases", "5")
    assert result.returncode == 0
    report = json.loads(result.stdout)
    assert report["checked"] == 5
    assert report["passed"] is True
