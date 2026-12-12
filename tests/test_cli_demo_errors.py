"""The demo reports an output path it cannot create with one line instead of a traceback."""

import pytest

from diachron.cli.main import main


@pytest.mark.parametrize("kind", ["parent-is-file", "target-is-file"])
def test_demo_output_path_error_is_reported(kind, tmp_path, capsys):
    blocker = tmp_path / "blocker"
    blocker.write_text("not a directory")
    out = blocker / "demo" if kind == "parent-is-file" else blocker
    rc = main(["demo", "--out", str(out)])
    err = capsys.readouterr().err
    assert rc == 2
    assert err.startswith(f"cannot write demo output to {out}:")
    assert "Traceback" not in err
    assert blocker.read_text() == "not a directory"


def test_demo_still_writes_a_bundle(tmp_path, capsys):
    out = tmp_path / "demo"
    rc = main(["demo", "--out", str(out)])
    assert rc == 0
    assert (out / "dated" / "bundle.json").exists()
