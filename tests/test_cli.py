import json

from graphene_repro.cli import main


def test_demo_exports_portable_arrays_and_summary(tmp_path):
    out = tmp_path / "demo"
    assert main(["demo", "--device", "cpu", "--output", str(out)]) == 0
    result = json.loads((out / "demo.json").read_text())
    assert result["total_atoms"] == 50700
    assert result["valid_neighbors"] == 6
    assert (out / "atoms.npz").is_file()
    assert (out / "demo.png").is_file()
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["status"] == "completed"
    assert "demo.png" in manifest["artifacts_sha256"]
    # An accidental re-run must not overwrite previous results.
    before = (out / "demo.json").read_bytes()
    assert main(["demo", "--output", str(out)]) == 1
    assert (out / "demo.json").read_bytes() == before

