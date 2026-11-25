from gaiadc import paths


def test_repo_layout():
    assert (paths.REPO_ROOT / "README.md").exists()
    assert paths.DATA_DIR.name == "data"
