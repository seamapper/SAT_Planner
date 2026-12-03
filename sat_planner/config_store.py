"""
Safe reading and writing of the JSON settings file.

Writes go to a temporary file in the same folder that then replaces the real
file, so a crash or full disk never leaves a half-written settings file.
A settings file that is not valid JSON is moved aside (kept for the user)
and treated as empty, so later saves work again instead of failing forever.

Copyright (c) 2025, UNH/CCOM-JHC. BSD 3-Clause License (see LICENSE in repo root).
"""
import datetime
import json
import os
import sys
import tempfile
import time


class ConfigReadError(OSError):
    """The settings file exists but could not be read (for example, it is locked)."""


def _set_aside_corrupt(path, reason):
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    backup = f"{path}.corrupt-{stamp}"
    count = 1
    while os.path.exists(backup):
        count += 1
        backup = f"{path}.corrupt-{stamp}-{count}"
    try:
        os.replace(path, backup)
        print(f"Settings file {path} could not be read ({reason}); "
              f"moved it to {backup} and started fresh.", file=sys.stderr)
    except OSError as exc:
        print(f"Settings file {path} could not be read ({reason}) "
              f"and could not be moved aside: {exc}", file=sys.stderr)


def read_json_config(path):
    """Return the settings in path as a dict.

    A missing file gives {}. A file that is not valid JSON, or not a JSON
    object, is moved aside and gives {}. A file that exists but cannot be
    opened raises ConfigReadError, so a caller that saves next does not
    overwrite settings it could not see.
    """
    if not path or not os.path.exists(path):
        return {}
    try:
        with open(path, "rb") as handle:
            raw = handle.read()
    except OSError as exc:
        raise ConfigReadError(f"Cannot read settings file {path}: {exc}") from exc
    if not raw.strip():
        return {}
    try:
        data = json.loads(raw.decode("utf-8-sig"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        _set_aside_corrupt(path, exc)
        return {}
    if not isinstance(data, dict):
        _set_aside_corrupt(path, "top level is not a JSON object")
        return {}
    return data


def write_json_config(path, data, indent=2):
    """Write data to path as JSON, replacing the old file only once the new one is complete."""
    folder = os.path.dirname(os.path.abspath(path)) or "."
    fd, tmp_path = tempfile.mkstemp(prefix=os.path.basename(path) + ".", suffix=".tmp", dir=folder)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(data, handle, indent=indent)
            handle.flush()
            os.fsync(handle.fileno())
        # On Windows, antivirus or sync tools can hold the target open for a moment.
        for attempt in range(5):
            try:
                os.replace(tmp_path, path)
                return
            except PermissionError:
                if attempt == 4:
                    raise
                time.sleep(0.05 * (attempt + 1))
    except BaseException:
        try:
            os.remove(tmp_path)
        except OSError:
            pass
        raise


def update_json_config(path, updates):
    """Merge updates into the settings in path and save. Raises if the file cannot be read or written."""
    config = read_json_config(path)
    config.update(updates)
    write_json_config(path, config)
    return config
