import json
import logging
import os
import subprocess
import sys
from pathlib import Path
from unittest.mock import MagicMock

import pytest

from amalgkit.logging_utils import configure_logging, get_logger


REPO_ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def isolated_logger(caplog):
    logger = get_logger()

    def installed_handlers():
        # Pytest manages its own capture handlers per phase for non-propagating loggers.
        return [h for h in logger.handlers if not isinstance(h, type(caplog.handler))]

    handlers = installed_handlers()
    level, propagate = logger.level, logger.propagate
    for handler in handlers:
        logger.removeHandler(handler)
    logger.setLevel(logging.NOTSET)
    logger.propagate = True
    try:
        yield logger
    finally:
        for handler in installed_handlers():
            logger.removeHandler(handler)
            handler.close()
        for handler in handlers:
            logger.addHandler(handler)
        logger.setLevel(level)
        logger.propagate = propagate


def _messages(text):
    return [json.loads(line)["message"] for line in text.splitlines()]


def test_structured_file_logging_includes_workflow_context(tmp_path, isolated_logger):
    log_path = tmp_path / "logs" / "amalgkit.jsonl"
    configure_logging(level="INFO", log_file=str(log_path))

    get_logger("test").info(
        "run_started",
        extra={"event": "run_started", "command": "quant", "run_id": "SRR001"},
    )

    payload = json.loads(log_path.read_text(encoding="utf-8").splitlines()[-1])
    assert payload["event"] == "run_started"
    assert payload["command"] == "quant"
    assert payload["run_id"] == "SRR001"
    assert payload["level"] == "INFO"


def test_file_logging_preserves_surrogate_path_without_diagnostics(tmp_path, capsys, isolated_logger):
    log_path = tmp_path / "events.jsonl"
    logger = configure_logging(log_file=str(log_path))
    path = os.fsdecode(b"report-\xff")

    logger.info("read %s from %s", path, "https://example.org/list?page=2")

    assert capsys.readouterr().err == ""
    (line,) = log_path.read_bytes().decode("utf-8").splitlines()
    payload = json.loads(line)
    assert payload["event"] == payload["message"] == f"read {path} from https://example.org/list"


def test_logging_keeps_multilingual_text_on_one_line(tmp_path, capsys, isolated_logger):
    log_path = tmp_path / "events.jsonl"
    logger = configure_logging(level="INFO", log_file=str(log_path))
    message = "café 東京 🌍\u0085one\u2028two\u2029three"

    logger.info(message)

    text = log_path.read_bytes().decode("utf-8")
    assert capsys.readouterr().err == text
    assert "café 東京 🌍" in text
    (line,) = text.splitlines()
    assert json.loads(line)["message"] == message


def test_logging_preserves_exception_and_nested_context(tmp_path, capsys, isolated_logger):
    log_path = tmp_path / "events.jsonl"
    logger = configure_logging(level="ERROR", log_file=str(log_path))
    path = "résumé-\ud800"
    command = ["read", {"path": path}]
    try:
        raise ValueError(path)
    except ValueError:
        logger.exception("read failed", extra={"event": "read_failed", "command": command})

    text = log_path.read_bytes().decode("utf-8")
    assert capsys.readouterr().err == text
    assert "résumé" in text
    (line,) = text.splitlines()
    payload = json.loads(line)
    assert payload["event"] == "read_failed"
    assert payload["command"] == command
    assert payload["exception"].endswith(f"ValueError: {path}")


def test_fallback_event_interpolates_message_once(capsys, isolated_logger):
    logger = configure_logging(level="INFO")
    argument = MagicMock()
    argument.__str__.return_value = "sample"

    logger.info("read %s", argument)

    argument.__str__.assert_called_once_with()
    payload = json.loads(capsys.readouterr().err)
    assert payload["event"] == payload["message"] == "read sample"


def test_failed_reconfiguration_preserves_file_until_successful_retry(tmp_path, capsys, isolated_logger):
    root = logging.getLogger()
    root_state = (root.level, root.propagate, root.handlers.copy())
    original = tmp_path / "original.jsonl"
    replacement = tmp_path / "replacement.jsonl"
    logger = configure_logging(log_file=str(original))
    (file_handler,) = logger.handlers
    stream = file_handler.stream
    child = get_logger("test")
    child.info("before")

    with pytest.raises(IsADirectoryError):
        configure_logging(level="DEBUG", log_file=str(tmp_path))

    child.debug("filtered")
    child.info("after")
    assert _messages(original.read_text(encoding="utf-8")) == ["before", "after"]
    assert capsys.readouterr().err == ""
    assert logger.handlers == [file_handler]
    assert not stream.closed
    assert logger.level == logging.INFO
    assert not logger.propagate
    assert (root.level, root.propagate, root.handlers) == root_state

    assert configure_logging(level="DEBUG", log_file=str(replacement)) is logger
    assert stream.closed
    child.debug("retry")
    configure_logging(level="DEBUG", log_file=str(replacement))
    child.info("again")
    configure_logging()
    child.critical("disabled")

    assert _messages(original.read_text(encoding="utf-8")) == ["before", "after"]
    assert _messages(replacement.read_text(encoding="utf-8")) == ["retry", "again"]
    assert _messages(capsys.readouterr().err) == ["retry", "again"]
    assert (root.level, root.propagate, root.handlers) == root_state


def test_failed_reconfiguration_preserves_stderr_and_propagation(tmp_path, capsys, isolated_logger):
    logger = configure_logging(level="WARNING")
    logger.propagate = True
    handlers = logger.handlers.copy()
    parent = tmp_path / "not-a-directory"
    parent.touch()

    with pytest.raises(FileExistsError):
        configure_logging(log_file=str(parent / "log.jsonl"))

    logger.info("filtered")
    logger.warning("still active")
    assert _messages(capsys.readouterr().err) == ["still active"]
    assert logger.handlers == handlers
    assert logger.level == logging.WARNING
    assert logger.propagate


def test_failed_handler_setup_closes_uninstalled_file(tmp_path, monkeypatch, isolated_logger):
    streams = []

    def fail_setup(handler, formatter):
        streams.append(handler.stream)
        raise RuntimeError("formatter setup failed")

    monkeypatch.setattr(logging.FileHandler, "setFormatter", fail_setup)
    with pytest.raises(RuntimeError, match="formatter setup failed"):
        configure_logging(level="INFO", log_file=str(tmp_path / "unused.jsonl"))

    assert streams[0].closed
    assert isolated_logger.handlers == []


def _run_logged_dataset(tmp_path, *arguments):
    log_path = tmp_path / "cli.jsonl"
    result = subprocess.run(
        [sys.executable, "-m", "amalgkit", "--log_file", str(log_path), "dataset", *arguments],
        cwd=REPO_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )
    return result, [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines()]


def test_cli_log_file_records_command_lifecycle_without_log_level(tmp_path):
    result, records = _run_logged_dataset(tmp_path, "--list")

    assert result.returncode == 0, result.stderr
    assert [record["event"] for record in records] == ["command_start", "command_end"]


@pytest.mark.integration
def test_cli_preserving_existing_rules_logs_success_without_footer(tmp_path):
    rules = tmp_path / "select_rules.tsv"
    rules.write_bytes(b"keep these rules\n")

    result, records = _run_logged_dataset(tmp_path, "--rule_set", "base", "--out_dir", str(tmp_path))

    assert result.returncode == 0, result.stderr
    assert result.stderr == ""
    assert result.stdout.splitlines() == [
        "amalgkit dataset: start",
        f"Output select rules already exists: {rules.resolve()}",
        '--overwrite is set to "no". Exiting.',
    ]
    assert rules.read_bytes() == b"keep these rules\n"
    assert [record["event"] for record in records] == ["command_start", "command_end"]
    assert records[-1]["level"] == "INFO"
    assert records[-1]["command"] == "dataset"
    assert records[-1]["duration_seconds"] >= 0
    assert all("exception" not in record for record in records)


@pytest.mark.integration
def test_cli_invalid_rules_destination_logs_one_failure(tmp_path):
    rules = tmp_path / "select_rules.tsv"
    rules.mkdir()

    result, records = _run_logged_dataset(tmp_path, "--rule_set", "base", "--out_dir", str(tmp_path))

    assert result.returncode == 1
    assert result.stdout == "amalgkit dataset: start\n"
    assert result.stderr == f"ERROR: Select rules output path exists but is not a file: {rules.resolve()}\n"
    assert [record["event"] for record in records] == ["command_start", "command_failed"]
    assert records[-1]["level"] == "ERROR"
    assert records[-1]["command"] == "dataset"
    assert records[-1]["duration_seconds"] >= 0
    assert "IsADirectoryError" in records[-1]["exception"]
