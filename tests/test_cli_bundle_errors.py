"""Bundle-reading commands report unreadable bundles with one line instead of a traceback."""

import pytest

from diachron.cli.main import main

COMMANDS = [
    ["diagnose", "--bundle"],
    ["ppc", "--bundle"],
    ["inspect-attestation", "--bundle"],
]


def _run(argv, capsys):
    rc = main(argv)
    captured = capsys.readouterr()
    return rc, captured.out, captured.err


@pytest.mark.parametrize("command", COMMANDS)
def test_missing_bundle_is_reported(command, tmp_path, capsys):
    missing = str(tmp_path / "missing")
    argv = command + [missing] + (["--id", "x"] if command[0] == "inspect-attestation" else [])
    rc, out, err = _run(argv, capsys)
    assert rc == 2
    assert err.strip() == f"cannot read posterior bundle {missing}: no bundle.json found"
    assert "Traceback" not in err


@pytest.mark.parametrize("command", COMMANDS)
def test_file_instead_of_bundle_directory_is_reported(command, tmp_path, capsys):
    path = tmp_path / "README.md"
    path.write_text("not a bundle")
    argv = command + [str(path)] + (["--id", "x"] if command[0] == "inspect-attestation" else [])
    rc, out, err = _run(argv, capsys)
    assert rc == 2
    assert "not a bundle directory" in err


def test_malformed_bundle_json_is_reported(tmp_path, capsys):
    bundle = tmp_path / "bad"
    bundle.mkdir()
    (bundle / "bundle.json").write_text("{bad")
    rc, out, err = _run(["diagnose", "--bundle", str(bundle)], capsys)
    assert rc == 2
    assert "bundle.json is not valid JSON" in err


def test_export_workbench_missing_bundle_is_reported(tmp_path, capsys):
    missing = str(tmp_path / "missing")
    rc, out, err = _run(
        ["export-workbench", "--bundle", f"dated={missing}", "--out", str(tmp_path / "wb.json")], capsys
    )
    assert rc == 2
    assert err.strip() == f"cannot read posterior bundle {missing}: no bundle.json found"
    assert not (tmp_path / "wb.json").exists()


def test_export_workbench_without_bundles_is_reported(tmp_path, capsys):
    rc, out, err = _run(["export-workbench", "--out", str(tmp_path / "wb.json")], capsys)
    assert rc == 2
    assert err.strip() == "workbench requires one to eight saved bundles"
