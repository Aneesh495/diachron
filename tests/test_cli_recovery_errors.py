"""Recovery reports invalid arguments and unusable output paths with one line instead of a traceback."""

import pytest

from diachron.cli.main import main


@pytest.mark.parametrize("datasets", ["0", "-3", "5001"])
def test_invalid_dataset_count_is_reported(datasets, tmp_path, capsys):
    rc = main(["recovery", "--datasets", datasets, "--out", str(tmp_path / "rec")])
    err = capsys.readouterr().err
    assert rc == 2
    assert err.strip() == "recovery study requires between 1 and 5000 datasets"
    assert "Traceback" not in err


def test_resume_on_the_default_design_is_reported(tmp_path, capsys):
    rc = main(["recovery", "--datasets", "2", "--resume", "--out", str(tmp_path / "rec")])
    err = capsys.readouterr().err
    assert rc == 2
    assert err.strip() == "dataset-level resume is available for the matched design"
    assert "Traceback" not in err


@pytest.mark.parametrize("design", ["misspecified", "matched"])
def test_output_path_under_a_file_is_reported(design, tmp_path, capsys):
    blocker = tmp_path / "blocker"
    blocker.write_text("not a directory")
    rc = main(["recovery", "--datasets", "2", "--design", design, "--out", str(blocker / "rec")])
    err = capsys.readouterr().err
    assert rc == 2
    assert "Not a directory" in err
    assert "Traceback" not in err
