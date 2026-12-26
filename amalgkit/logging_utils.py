"""Structured logging configuration for CLI and workflow boundaries."""

from __future__ import annotations

import datetime
import json
import logging
import os
import re
import sys
from typing import Any

from amalgkit.redaction import redact_log_value

LOGGER_NAME = "amalgkit"
DEFAULT_LOG_LEVEL = "INFO"

# JSON already escapes ASCII controls. Also escape the remaining splitlines()
# boundaries and surrogates that strict UTF-8 streams cannot write.
_JSONL_ESCAPES = re.compile(r"[\u0085\u2028\u2029\ud800-\udfff]")


class JsonLogFormatter(logging.Formatter):
    """Render one stable JSON object per log record."""

    def format(self, record: logging.LogRecord) -> str:
        message = record.getMessage()
        payload: dict[str, Any] = {
            "timestamp": datetime.datetime.fromtimestamp(
                record.created,
                tz=datetime.UTC,
            ).isoformat(),
            "level": record.levelname,
            "logger": record.name,
            "event": getattr(record, "event", message),
            "message": message,
        }
        for key in (
            "command",
            "run_id",
            "species",
            "task_count",
            "failure_count",
            "duration_seconds",
            "returncode",
        ):
            value = getattr(record, key, None)
            if value is not None:
                payload[key] = value
        if record.exc_info:
            payload["exception"] = self.formatException(record.exc_info)
        # Redact at the final boundary: exception causes and interpolated log
        # messages can contain raw commands even when the command field is safe.
        line = json.dumps(redact_log_value(payload), ensure_ascii=False, sort_keys=True)
        return _JSONL_ESCAPES.sub(lambda match: f"\\u{ord(match[0]):04x}", line)


def get_logger(name: str | None = None) -> logging.Logger:
    """Return an AMALGKIT namespaced logger."""
    return logging.getLogger(LOGGER_NAME if name is None else f"{LOGGER_NAME}.{name}")


def _prepare_logging(level: str | None, log_file: str | None) -> tuple[int, list[logging.Handler]]:
    if level is None and not log_file:
        return logging.CRITICAL + 1, [logging.NullHandler()]

    resolved_level = getattr(logging, str(level or DEFAULT_LOG_LEVEL).upper(), logging.INFO)
    formatter = JsonLogFormatter()
    handlers: list[logging.Handler] = []
    try:
        if level is not None:
            handlers.append(logging.StreamHandler(sys.stderr))
        if log_file:
            resolved_path = os.path.realpath(os.path.expanduser(str(log_file)))
            parent = os.path.dirname(resolved_path)
            if parent:
                os.makedirs(parent, exist_ok=True)
            handlers.append(logging.FileHandler(resolved_path, encoding="utf-8"))
        for handler in handlers:
            handler.setLevel(resolved_level)
            handler.setFormatter(formatter)
    except BaseException as exc:
        for handler in handlers:
            try:
                handler.close()
            except Exception as close_error:
                exc.add_note(f"Failed to close unused log handler: {close_error}")
        raise
    return resolved_level, handlers


def configure_logging(level: str | None = None, log_file: str | None = None) -> logging.Logger:
    """Replace AMALGKIT logging only after all new handlers are ready."""
    logger = get_logger()
    resolved_level, handlers = _prepare_logging(level, log_file)
    previous = logger.handlers.copy()
    logger.setLevel(resolved_level)
    logger.propagate = False
    for handler in previous:
        logger.removeHandler(handler)
    for handler in handlers:
        logger.addHandler(handler)
    for handler in previous:
        handler.close()
    return logger
