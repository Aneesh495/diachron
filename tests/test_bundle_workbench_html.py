import json
from pathlib import Path
import subprocess
import sys


def test_bundle_rejects_output_overlapping_inputs(tmp_path):
    build = tmp_path / "dist"
    build.mkdir()
    entry = build / "index.html"
    entry.write_text(
        '<html><head><link rel="stylesheet" crossorigin href="/app.css"></head>'
        '<body><script type="module" crossorigin src="/app.js"></script></body></html>',
        encoding="utf-8",
    )
    (build / "app.css").write_text("body {}", encoding="utf-8")
    (build / "app.js").write_text("console.log('ok');", encoding="utf-8")
    data = tmp_path / "saved.json"
    data.write_text(json.dumps({"bundles": {"model": {}}, "matrix": [1]}), encoding="utf-8")
    command = [sys.executable, str(Path(__file__).resolve().parents[1] / "scripts/bundle_workbench_html.py"),
               "--build", str(build), "--data", str(data), "--out"]
    for target in (data, entry, build / "app.js"):
        before = target.read_bytes()
        result = subprocess.run(command + [str(target)], capture_output=True, text=True)
        assert result.returncode == 2
        assert "must not overwrite" in result.stderr
        assert target.read_bytes() == before
    output = tmp_path / "standalone.html"
    subprocess.run(command + [str(output)], check=True)
    assert 'id="workbench-data"' in output.read_text(encoding="utf-8")
