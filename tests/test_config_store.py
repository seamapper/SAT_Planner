"""Safe settings-file reads and writes in sat_planner.config_store."""
import json
import os

import pytest

from sat_planner import config_store
from sat_planner.config_store import (
    ConfigReadError,
    read_json_config,
    update_json_config,
    write_json_config,
)


def test_missing_file_reads_as_empty(tmp_path):
    assert read_json_config(str(tmp_path / "missing.json")) == {}
    assert read_json_config("") == {}


def test_empty_file_reads_as_empty_and_is_left_alone(tmp_path):
    path = tmp_path / "config.json"
    path.write_text("  \n")
    assert read_json_config(str(path)) == {}
    assert path.exists()


def test_write_then_read(tmp_path):
    path = str(tmp_path / "config.json")
    write_json_config(path, {"a": 1, "b": [1, 2]})
    assert read_json_config(path) == {"a": 1, "b": [1, 2]}


def test_reads_a_file_saved_with_a_byte_order_mark(tmp_path):
    path = tmp_path / "config.json"
    path.write_bytes(b"\xef\xbb\xbf" + json.dumps({"a": 1}).encode())
    assert read_json_config(str(path)) == {"a": 1}


def test_write_leaves_no_temporary_files(tmp_path):
    path = str(tmp_path / "config.json")
    write_json_config(path, {"a": 1})
    write_json_config(path, {"a": 2})
    assert os.listdir(tmp_path) == ["config.json"]


@pytest.mark.parametrize("content", ["{not json", "[1, 2, 3]", b"\xff\xfe\x00bad"])
def test_corrupt_file_is_set_aside_and_read_as_empty(tmp_path, content):
    path = tmp_path / "config.json"
    if isinstance(content, bytes):
        path.write_bytes(content)
    else:
        path.write_text(content)
    assert read_json_config(str(path)) == {}
    assert not path.exists()
    backups = [p.name for p in tmp_path.iterdir()]
    assert len(backups) == 1 and backups[0].startswith("config.json.corrupt-")


def test_two_corrupt_files_in_the_same_second_keep_both_backups(tmp_path, monkeypatch):
    import datetime
    import types

    fixed = datetime.datetime(2026, 12, 3, 12, 0, 0)
    fake_module = types.SimpleNamespace(datetime=types.SimpleNamespace(now=lambda: fixed))
    # Replace only config_store's reference, not the real datetime module.
    monkeypatch.setattr(config_store, "datetime", fake_module)
    path = tmp_path / "config.json"
    for _ in range(2):
        path.write_text("{bad")
        read_json_config(str(path))
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "config.json.corrupt-20261203-120000",
        "config.json.corrupt-20261203-120000-2",
    ]


def test_unreadable_file_raises_instead_of_reading_as_empty(tmp_path, monkeypatch):
    path = tmp_path / "config.json"
    path.write_text('{"keep": true}')
    real_open = open

    def locked_open(file, mode="r", *args, **kwargs):
        if os.fspath(file) == str(path):
            raise PermissionError("locked")
        return real_open(file, mode, *args, **kwargs)

    monkeypatch.setattr("builtins.open", locked_open)
    with pytest.raises(ConfigReadError):
        read_json_config(str(path))
    monkeypatch.undo()
    assert json.loads(path.read_text()) == {"keep": True}


def test_update_merges_and_keeps_other_keys(tmp_path):
    path = str(tmp_path / "config.json")
    write_json_config(path, {"a": 1, "b": 2})
    assert update_json_config(path, {"b": 3, "c": 4}) == {"a": 1, "b": 3, "c": 4}
    assert read_json_config(path) == {"a": 1, "b": 3, "c": 4}


def test_failed_write_keeps_the_old_file_and_cleans_up(tmp_path):
    path = str(tmp_path / "config.json")
    write_json_config(path, {"a": 1})
    with pytest.raises(TypeError):
        write_json_config(path, {"bad": object()})
    assert read_json_config(path) == {"a": 1}
    assert os.listdir(tmp_path) == ["config.json"]


def test_write_retries_while_the_file_is_briefly_locked(tmp_path, monkeypatch):
    path = str(tmp_path / "config.json")
    real_replace = os.replace
    calls = {"n": 0}

    def flaky_replace(src, dst):
        calls["n"] += 1
        if calls["n"] < 3:
            raise PermissionError("in use")
        return real_replace(src, dst)

    monkeypatch.setattr(config_store.os, "replace", flaky_replace)
    monkeypatch.setattr(config_store.time, "sleep", lambda _s: None)
    write_json_config(path, {"a": 1})
    assert calls["n"] == 3
    assert read_json_config(path) == {"a": 1}
